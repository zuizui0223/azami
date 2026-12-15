"""Observed environment-response gradients on the frozen PR323 cohort.

No new fitted response model, no observer-level analysis or private output.
Primary estimand: common-context standardized descriptive curves.
"""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_rf_driver_screen as D

OUT=D.ROOT/"part2_direct_environment_response"
FOCAL=(0,1,2,3,4,7,8,9)
MODES=("marginal","background_PC2")
MIN_N=30
MIN_BLOCKS=3
PRIOR={"arvense":("rf-ca-record.zip","4cff058b3a2ef3d7854eb0dedeb14f68a2e233b7dec4a2c6f89503c0be382703",(28456,16465)),
       "vulgare":("rf-cv-record.zip","ef4a153105fb69167c46eca043f355ccf96703794ea090f8fb5e17478f800ded",(21456,16500))}
RANGES=("native","introduced")
BANDS=("low","middle","high")

def close(a,b):
    np.testing.assert_allclose(a,b,atol=1e-9,rtol=0)

def tertiles(x,reference):
    cut=np.quantile(reference,[1/3,2/3])
    if not np.isfinite(cut).all() or cut[0]>=cut[1]:
        return None,cut
    return np.searchsorted(cut,x,side="right"),cut

def background(x,ref,j):
    """Outcome-blind PCA of other 13 features; fit only on native complete data."""
    cols=np.arange(x.shape[1])!=j
    _,_,vt=np.linalg.svd(ref[:,cols],full_matrices=False)
    v=vt[:2].T.copy()
    for k in range(2):
        v[:,k]*=1 if v[np.argmax(abs(v[:,k])),k]>=0 else -1
    a=x[:,cols]@v;b=ref[:,cols]@v
    p,c1=tertiles(a[:,0],b[:,0]);q,c2=tertiles(a[:,1],b[:,1])
    if p is None or q is None:return None
    return p*3+q

def curves(payload,x,native,band,context,blocks,iv,draws):
    """All six range×band groups use identical context masses, not own mixtures."""
    group=np.where(native,0,3)+band
    keys=np.unique(context);ng=np.bincount(group,minlength=6)
    counts=np.zeros((6,len(keys)),int);nb=counts.copy();indices={}
    for g in range(6):
        for j,c in enumerate(keys):
            ix=np.flatnonzero((group==g)&(context==c));indices[g,j]=ix
            counts[g,j]=len(ix);nb[g,j]=len(np.unique(blocks[ix]))
    out=dict(status="no_common_support",contexts=0,common_mass=0.,
             band_records=ng.tolist(),retained_records=[0]*6,bootstrap_draws=0)
    if np.any(ng==0):return out,None
    keep=((counts>=MIN_N)&(nb>=MIN_BLOCKS)).all(0)
    if not keep.any():return out,None
    kk=np.flatnonzero(keep);cm=(counts[:,kk]/ng[:,None]).min(0)
    mass=cm.sum();w=cm/mass
    ret=counts[:,kk].sum(1)
    valid=np.ones(len(draws),bool)
    data=np.column_stack((payload,x))
    by=[]
    for g in range(6):
        pp=[]
        for j in kk:
            ix=indices[g,j]
            m=np.bincount(iv[ix],minlength=draws.shape[1])
            s=np.zeros((len(m),data.shape[1]));np.add.at(s,iv[ix],data[ix])
            den=draws@m;valid&=den>0
            pp.append((draws@s)/np.maximum(den[:,None],1))
        by.append(np.stack(pp,axis=1))
    # Keep point estimate if any bootstrap cell is empty; do not rescue support.
    can_boot=(len(draws)==400 and valid.all() and
              all(len(np.unique(blocks[np.concatenate([indices[g,j] for j in kk])]))>=8 for g in range(6)))
    a=np.stack(by,axis=1)
    if not can_boot:a=a[:1]
    mean=np.einsum("dgkf,k->dgf",a,w)
    cond_square=np.einsum("dgkt,k->dgt",a[:,:,:,27:30]**2,w)
    mom=np.stack([D.moments(mean[:,g,:33],cond_square[:,g]) for g in range(6)],axis=1)
    close(mean[:,:,:27].sum(2),1)
    out.update(status="descriptive",contexts=len(kk),common_mass=float(mass),
               retained_records=ret.tolist(),bootstrap_draws=len(a)-1)
    return out,dict(mom=mom,states=mean[:,:,:27],env=mean[:,:,33:])

def emit(meta,gate,result,tables):
    tables["support"].append(dict(**meta,**{k:v for k,v in gate.items() if not isinstance(v,list)},
        **{f"n_{r}_{b}":gate["band_records"][i] for i,(r,b) in enumerate((r,b) for r in RANGES for b in BANDS)},
        **{f"retained_{r}_{b}":gate["retained_records"][i] for i,(r,b) in enumerate((r,b) for r in RANGES for b in BANDS)}))
    if result is None:return
    mom,states,env=[result[k] for k in ("mom","states","env")]
    for g in range(6):
        base=dict(**meta,range=RANGES[g//3],band=BANDS[g%3],bootstrap_draws=len(mom)-1)
        for j,ep in enumerate(D.ENDPOINTS):
            r=dict(**base,endpoint=ep);D.put(r,"value",mom[:,g,j]);tables["curves"].append(r)
        for j in range(27):
            r=dict(**base,state=j);D.put(r,"probability",states[:,g,j]);tables["states"].append(r)
        for j,name in enumerate(D.FEATURES):
            tables["environment"].append(dict(**base,environment_feature=name,standardized_mean=float(env[0,g,j])))
    for a,b in ((0,1),(1,2),(0,2)):
        n=mom[:,b]-mom[:,a];i=mom[:,3+b]-mom[:,3+a]
        for j,ep in enumerate(D.ENDPOINTS):
            r=dict(**meta,step=BANDS[a]+"_to_"+BANDS[b],endpoint=ep,bootstrap_draws=len(mom)-1)
            for name,v in (("native_change",n[:,j]),("introduced_change",i[:,j]),("interaction",i[:,j]-n[:,j])):
                D.put(r,name,v)
            tables["contrasts"].append(r)
        nn=states[:,b]-states[:,a];ii=states[:,3+b]-states[:,3+a]
        r=dict(**meta,step=BANDS[a]+"_to_"+BANDS[b],bootstrap_draws=len(mom)-1)
        D.put(r,"joint_interaction_TV",.5*np.abs(ii-nn).sum(1));tables["joint"].append(r)

def run(species,prior,joint_prior=None):
    from analysis.v5 import part2_distribution_forest_transfer as F
    from analysis.v5 import part2_forest_tail_ablation as A
    from analysis.v5 import part2_forest_reciprocal as R
    from analysis.v5 import part2_forest_public_environment as P
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as C
    grids,receipt=P.verify();assert receipt["grid_sha256"]==D.GRID_SHA
    assert tuple(B.CLIMATE)==("chelsa_bio01","chelsa_bio04","chelsa_bio12","chelsa_bio15","chelsa_rsds_mean")
    sn,si=B.load("Cirsium "+species);assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    annual=f[B.CLIMATE].to_numpy(float);mcl,month,eligible,_=C.build_climate(f);assert eligible.all()
    phase=(month+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    orig=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),mcl[np.arange(len(mcl)),month])
    assert tuple(orig)==A.PANELS
    x=np.column_stack([orig[A.FULL],P.assign(f.latitude.to_numpy(),f.longitude.to_numpy(),grids)])
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.eq("native").to_numpy();users=f.user_id.astype(str).to_numpy();blocks=B.R.block(f)
    complete=np.isfinite(x).all(1);assert (int((complete&native).sum()),int((complete&~native).sum()))==D.COMPLETE[species]
    payload=D.payload(y,*np.quantile(y[native],[.2,.8],axis=0))
    _,_,common,counts=D.prepare_folds(x,orig,complete,native,blocks,users,F,R,species)
    assert counts["new_common"]==PRIOR[species][2]
    assert hashlib.sha256(Path(prior).read_bytes()).hexdigest()==PRIOR[species][1]
    with zipfile.ZipFile(prior) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("contrasts.csv"));old=old[old.model=="full14"].set_index("endpoint")
        assert set(old.index)==set(D.ENDPOINTS[:12])
    # Replay observed overall contrast exactly on the original RF target support.
    def observed(k):
        q=payload[k];m=q.mean(0,keepdims=True)
        return D.moments(m,m[:,27:30]**2)[0,:12]
    close(observed(common&~native)-observed(common&native),old.loc[list(D.ENDPOINTS[:12]),"observed_gap"])
    ref=x[native&complete];center=ref.mean(0);scale=ref.std(0);assert (scale>1e-10).all()
    x0=x[common];xs=(x0-center)/scale;rs=(ref-center)/scale
    n=native[common];b=blocks[common];p=payload[common]
    iv,draws=D.draws_for(n,b,F.stable_seed((species,"record","direct_environment_response")))
    tables={k:[] for k in ("support","curves","contrasts","states","environment","joint")}
    for j in FOCAL:
        band,cut=tertiles(x0[:,j],ref[:,j]);ctx=background(xs,rs,j)
        for mode in MODES:
            meta=dict(species=species,feature=D.FEATURES[j],mode=mode,cut_low=float(cut[0]),cut_high=float(cut[1]))
            if band is None or (mode=="background_PC2" and ctx is None):
                gate=dict(status="no_distinct_cutpoints",contexts=0,common_mass=0.,band_records=[0]*6,retained_records=[0]*6,bootstrap_draws=0);result=None
            else:
                gate,result=curves(p,xs,n,band,np.zeros(len(n),int) if mode=="marginal" else ctx,b,iv,draws)
            emit(meta,gate,result,tables)
    OUT.mkdir(parents=True,exist_ok=True)
    for key,rows in tables.items():pd.DataFrame(rows).to_csv(OUT/(key+".csv"),index=False)
    assert len(tables["support"])==16
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE_DIRECT_ENVIRONMENT_RESPONSE",species=species,weight="record",
        original_records=len(f),counts=counts,prior_observed_gap_replay=True,aggregate_only=True,common_head_outcome=False,
        features=[D.FEATURES[j] for j in FOCAL],modes=MODES,rows={k:len(v) for k,v in tables.items()}),indent=2)+"\n")
    if joint_prior is not None:
        from analysis.v5 import part2_thermal_water_response as J
        from analysis.v5 import part2_regional_thermal_hv as H
        H.run(species,f,common,x0,xs,ref,rs,n,b,p)
        J.run_joint(species,x0,xs,ref,rs,p,n,iv,draws,joint_prior,OUT)

def self_test():
    rng=np.random.default_rng(325);g=np.repeat(np.arange(6),160);c=np.tile(np.repeat([0,1],80),6)
    band=g%3;native=g<3;blocks=np.tile(np.arange(16),60);iv=blocks.copy();draws=np.ones((1,16),int)
    x=rng.normal(size=(len(g),14));y=np.column_stack((band,band*(1+(~native)),c)).astype(float)
    p=D.payload(y,np.array([.5,.5,.5]),np.array([1.5,1.5,1.5]))
    gate,r=curves(p,x,native,band,c,blocks,iv,draws)
    assert gate["contexts"]==2 and gate["common_mass"]==1
    close(r["mom"][0,5,1]-r["mom"][0,3,1]-r["mom"][0,2,1]+r["mom"][0,0,1],2)
    close(r["mom"][0,:,3:6],r["mom"][0,:,12:15]+r["mom"][0,:,15:18])
    keep=~((g==5)&(c==1))
    gate,r=curves(p[keep],x[keep],native[keep],band[keep],c[keep],blocks[keep],iv[keep],draws)
    assert gate["contexts"]==1;close(gate["common_mass"],.5)
    tables={k:[] for k in ("support","curves","contrasts","states","environment","joint")}
    # Use the exact production metadata including the focal feature field.
    # Distinguish focal feature from the 14 covariates being diagnosed.
    for j in FOCAL:
        for mode in MODES:
            meta=dict(species="synthetic",feature=D.FEATURES[j],mode=mode,cut_low=-1.,cut_high=1.)
            tables={k:[] for k in ("support","curves","contrasts","states","environment","joint")}
            emit(meta,gate,r,tables)
            assert {k:len(v) for k,v in tables.items()}==dict(support=1,curves=108,contrasts=54,states=162,environment=84,joint=3)
            df=pd.DataFrame(tables["environment"])
            assert df.feature.eq(meta["feature"]).all() and df["mode"].eq(mode).all()
            assert set(df.environment_feature)==set(D.FEATURES)
            assert not df.duplicated(["feature","mode","range","band","environment_feature"]).any()
            assert len(df[["range","band"]].drop_duplicates())==6
    # Exercise the full resampling path before restoration.
    bd=np.vstack((np.ones((1,16),int),rng.multinomial(16,np.ones(16)/16,size=399)))
    bt,br=curves(p,x,native,band,c,blocks,iv,bd)
    assert bt["bootstrap_draws"]==399
    close(br["mom"][0,:,3:6],br["mom"][0,:,12:15]+br["mom"][0,:,15:18])
    keep=g!=5;gate,r=curves(p[keep],x[keep],native[keep],band[keep],c[keep],blocks[keep],iv[keep],draws)
    assert gate["status"]=="no_common_support" and r is None
    print("PASS direct gradient interactions, exact shared-context weights, missing support, variance identity, 16 production-metadata emit fixtures and 399 resamples")

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--self-test",action="store_true");a.add_argument("--species",choices=tuple(PRIOR));a.add_argument("--prior");a.add_argument("--joint-prior");p=a.parse_args()
    if p.self_test:self_test()
    elif p.species and p.prior:run(p.species,p.prior,p.joint_prior)
    else:a.error("species and prior archive required")
