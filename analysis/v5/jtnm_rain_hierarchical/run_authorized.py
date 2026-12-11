"""Local-only S2 pipeline. Does not find, restore, download or upload data.
Run only within an environment already authorized to read the exact S2 cohort.
Only aggregated posteriors leave memory; source records/block matrices never exported.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import rain_hierarchical as model

HERE=Path(__file__).resolve().parent
CLIMATE=['BIO12','BIO15','BIO01','BIO04','RSDS']
COLMAP={'BIO12':'chelsa_bio12','BIO15':'chelsa_bio15','BIO01':'chelsa_bio01','BIO04':'chelsa_bio04','RSDS':'chelsa_rsds_mean'}
TRAITS=['chroma','angle','outline']
COLS=['observation_id','species','range','latitude','longitude']+CLIMATE+TRAITS
TOL=1e-7

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

def require(ok,msg):
    if not ok:raise ValueError(msg)

def load_refs():
    a=pd.read_csv(HERE/'reference_native_climate.csv')
    b=pd.read_csv(HERE/'reference_raw_moments.csv')
    require(len(a)==10 and len(b)==6,'reference schema/count mismatch')
    require(not a.duplicated(['species','variable']).any() and not b.duplicated(['species','trait']).any(),'duplicate reference keys')
    return a,b

def prepare(frame,refs,*,synthetic=False):
    require(all(c in frame for c in COLS),'required canonical columns missing')
    f=frame[COLS].copy()
    require(not f.isna().any().any(),'missing values: no silent row deletion')
    require(not f.observation_id.duplicated().any(),'duplicate observation IDs')
    require(set(f.species)==set(model.COUNTS) and set(f['range'])==set(model.ARMS),'species/range roster mismatch')
    counts=f.groupby(['species','range']).size().to_dict()
    if not synthetic:require(counts=={(sp,r):n for sp,arms in model.COUNTS.items() for r,n in arms.items()},'original cohort counts differ')
    require(np.isfinite(f[['latitude','longitude']+CLIMATE+TRAITS].to_numpy(float)).all(),'nonfinite measurements')
    require(f.latitude.between(-90,90).all() and f.longitude.between(-180,180).all(),'coordinate bounds')
    require((f.BIO12>=0).all() and (f.BIO15>=0).all() and (f.chroma>=0).all() and f.angle.between(0,180).all() and (f.outline>0).all(),'physical measurement bounds')
    # Original 20-degree geographic block convention; longitude wraps +180 to -180.
    il=np.minimum(8,np.floor((f.latitude.to_numpy()+90)/20).astype(int))
    jl=np.floor(((f.longitude.to_numpy()+180)%360)/20).astype(int)
    f['_block']=il*18+jl
    inputs=[];errors=[]
    for sp,g in f.groupby('species',sort=True):
        g=g.reset_index(drop=True);native=g['range'].eq('native').to_numpy()
        x0=g[CLIMATE].to_numpy(float);y0=g[TRAITS].to_numpy(float)
        xm=x0[native].mean(0);xs=x0[native].std(0);ym=y0[native].mean(0);ys=y0[native].std(0)
        require((xs>0).all() and (ys>0).all(),'zero native variance')
        x=(x0-xm)/xs;y=(y0-ym)/ys;X=model.design(x)
        if not synthetic:
            a=refs[0].set_index(['species','variable']).loc[sp].loc[[COLMAP[c] for c in CLIMATE]]
            err=float(max(np.max(abs(xm-a.native_mean)/np.maximum(1,abs(a.native_mean))),np.max(abs(xs-a.native_sd)/np.maximum(1,abs(a.native_sd)))))
            require(err<TOL,'archived native climate scale mismatch');errors.append(err)
        supports=[]
        for r in model.RAIN_Q[sp]:
            for s in model.SEASON_Q[sp]:
                rec={'r':r,'s':s};rain=np.abs(x[:,0]-r)<=.25
                for arm in model.ARMS:
                    a=g['range'].eq(arm).to_numpy();rec[arm]={}
                    for key,ss in [('lower',(x[:,1]>=s-.25)&(x[:,1]<s)),('upper',(x[:,1]>=s)&(x[:,1]<=s+.25))]:
                        mask=a&rain&ss;rec[arm][key]={'n':int(mask.sum()),'blocks':int(g.loc[mask,'_block'].nunique())}
                supports.append(rec)
        for j,t in enumerate(TRAITS):
            if not synthetic:
                a=refs[1].set_index(['species','trait']).loc[(sp,t)]
                for prefix,mask in [('reference',native),('target',~native)]:
                    xx=x[mask,1];yy=y[mask,j];cov=float(np.mean((xx-xx.mean())*(yy-yy.mean())));slope=cov/xx.var()
                    actual=[yy.mean(),xx.mean(),cov,slope];ref=[a[prefix+'_'+name] for name in ['mean','bio15_mean','covariance','slope']]
                    err=float(np.max(np.abs(np.array(actual)-ref)));require(err<TOL,'archived continuous BIO15 moment replay failed');errors.append(err)
            blocks=[]
            for (arm,block),idx in g.groupby(['range','_block'],sort=True).indices.items():
                a=X[idx];b=y[idx,j];i,k=divmod(int(block),18)
                blocks.append(dict(range=arm,block_id=str(int(block)),lat=-80+20*i,lon=-170+20*k,n=len(idx),xtx=(a.T@a).tolist(),xty=(a.T@b).tolist(),yty=float(b@b)))
            # Check source-free assembly against direct design. No block matrices written.
            M=np.hstack([X,(~native)[:,None]*X]);Q,h,yy,*_=model.assemble(blocks)
            np.testing.assert_allclose(Q,M.T@M,atol=1e-7,rtol=1e-10)
            np.testing.assert_allclose(h,M.T@y[:,j],atol=1e-7,rtol=1e-10)
            np.testing.assert_allclose(yy,y[:,j]@y[:,j],atol=1e-7,rtol=1e-10)
            inputs.append(dict(schema='jtnm-rain-block-v1',cohort='S2_161089',weight='record',scale='native_record_mean_sd',species=sp,trait=t,blocks=blocks,support=supports))
    require(len(inputs)==6,'all species/trait endpoints required')
    return inputs,max(errors,default=0.)

def self_test():
    rng=np.random.default_rng(20261211);frames=[]
    for sp in model.COUNTS:
        for j,arm in enumerate(model.ARMS):
            n=480;z=rng.normal(size=(n,5));r,s=z[:,:2].T
            a=pd.DataFrame(dict(observation_id=[f'{sp}:{arm}:{i}' for i in range(n)],species=sp,range=arm,latitude=np.tile([-50,-30,-10,10,30,50],80)+rng.uniform(-1,1,n),longitude=np.tile([-130,-90,-50,10,50,90],80)+rng.uniform(-1,1,n),BIO12=800+100*r,BIO15=40+8*s,BIO01=10+3*z[:,2],BIO04=800+80*z[:,3],RSDS=15+z[:,4],chroma=30+.8*s-(1+j)*r*s+rng.normal(size=n),angle=70+2*z[:,2]+rng.normal(size=n),outline=1.2+.1*z[:,4]+rng.normal(0,.03,n)))
            frames.append(a)
    f=pd.concat(frames,ignore_index=True);inputs,_=prepare(f,None,synthetic=True)
    # One full posterior fit checks the wrapper/solver interface. Remaining endpoints validated above.
    fit=model.run(inputs[3],synthetic=True)
    require(fit['status']=='SYNTHETIC_ONLY' and len(fit['results'])==5,'synthetic solver failure')
    for bad in [f.iloc[:-1].assign(observation_id='duplicate'),f.assign(BIO15=np.nan)]:
        try:prepare(bad,None,synthetic=True)
        except ValueError:pass
        else:raise AssertionError('bad source passed validation')
    return dict(status='PASS_SYNTHETIC_ONLY',empirical_fit=False,synthetic_records=len(f),endpoint_sufficient_statistics=len(inputs),full_posterior_specs_tested=5,invalid_source_rejected=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true');p.add_argument('--input',type=Path);p.add_argument('--expected-input-sha256');p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    require(not a.output.exists(),'output already exists; refusing overwrite')
    if a.self_test:
        require(a.input is None and a.expected_input_sha256 is None,'self-test cannot use source data');result=self_test()
    else:
        require(a.input is not None and a.expected_input_sha256 is not None,'authorized local input and pinned input SHA-256 required')
        require(sha(a.input)==a.expected_input_sha256.lower(),'input digest mismatch')
        require(a.input.suffix in ['.csv','.parquet'],'only local CSV/Parquet supported')
        f=pd.read_parquet(a.input,columns=COLS) if a.input.suffix=='.parquet' else pd.read_csv(a.input,usecols=COLS,dtype={'observation_id':str})
        inputs,err=prepare(f,load_refs());del f
        result=dict(status='COMPLETE_MODEL_CONDITIONAL',input_sha256=a.expected_input_sha256.lower(),source_identity='counts and archived aggregate replay only; requires authenticated upstream cohort',max_archived_moment_replay_error=err,results=[model.run(x) for x in inputs])
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result['status'])
if __name__=='__main__':main()
