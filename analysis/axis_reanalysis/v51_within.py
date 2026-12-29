"""v51 fixed support. Primary alternative is all-cell within-taxon regression.
Coordinates reuse the same measurement rows and v51 cell standard deviations.
The additional keyed replay pools projections, not independent observations."""
import sys,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm,t as student
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v143_v18_regional_covariance as M
from analysis.v4 import s1_climate_trait_hypervolume as H
from axis_join import pair,read_axis
SEEDS=(20261109,20261110,20261111)
PREFIX=(24,100,500,1000)
N=max(PREFIX)
KEYS=["accepted_key","_latcell","_loncell"]

def setup(d):
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    z,_=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z);keys=[];cell_keys=[]
    for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(k);keys.append(k)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
        cell_keys.append([(str(k),int(a),int(b)) for a,b in g[["_latcell","_loncell"]].to_numpy()])
    return c,taxa,keys,cell_keys

def priority(seed,key):
    # Independent stream per stable cell key; no Python process hash or
    # iteration-order dependence. Same key has exactly same N uniforms.
    msg=json.dumps(["azami-r2-cell-priority-v1",seed,*key],separators=(",",":")).encode()
    s=int.from_bytes(hashlib.sha256(msg).digest()[:16],"big")
    return np.random.default_rng(s).random(N)

def keyed_draws(seed,cell_keys):
    out=[]
    for cells in cell_keys:
        u=np.stack([priority(seed,k) for k in cells],axis=1)
        ix=np.argpartition(u,7,axis=1)[:,:8]
        out.append(np.sort(ix,axis=1))
    return np.stack(out,axis=1)  # draw x taxon x 8

def sequential_draws(taxa):
    rng=np.random.default_rng(20261109)
    return np.asarray([[rng.choice(len(t["x"]),8,replace=False) for t in taxa] for _ in range(24)])

def cross_pairs(taxa):
    sector=np.array([t["sector"] for t in taxa])
    i,j=np.triu_indices(len(taxa),1)
    mask=sector[i]!=sector[j]
    i,j=i[mask],j[mask]
    types=np.minimum(sector[i],sector[j])*3+np.maximum(sector[i],sector[j])
    return sector,i,j,types

def pairs_fast(x,i,j,types):
    # Same l2 norm and all three historical support tests, batched across pairs.
    # Verified against M.climate_pair_indices on each legacy draw and selected
    # keyed draws from each panel/schedule.
    matched=np.linalg.norm(x[i,:,None,:]-x[j,None,:,:],axis=3)<=M.THRESH
    ok=((matched.sum((1,2))>=M.h.MIN_ANALOG_CELL_PAIRS)&
        (matched.any(axis=2).sum(1)>=M.h.MIN_DISTINCT_CELLS_PER_SIDE)&
        (matched.any(axis=1).sum(1)>=M.h.MIN_DISTINCT_CELLS_PER_SIDE))
    count=int(ok.sum())
    status=("no_analogous_pair_support" if count==0 else
            "qualified" if count>=M.h.MIN_ELIGIBLE_TAXON_PAIRS and
            np.unique(types[ok]).size>=M.h.MIN_SECTOR_PAIR_TYPES else "insufficient_analogue_pairs")
    return i[ok],j[ok],status

def snapshots(taxa,draws,prefix,check_all=False):
    sector,pi,pj,types=cross_pairs(taxa)
    L=[np.zeros((5,len(t["x"]))) for t in taxa]
    success=0;pair_sum=0;represented=set();out={}
    for r,ix in enumerate(draws,1):
        x=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        i,j,status=pairs_fast(x,pi,pj,types)
        if check_all or r in (1,24,100,500,1000):
            a,b,s=M.climate_pair_indices(x,sector)
            np.testing.assert_array_equal(i,a);np.testing.assert_array_equal(j,b)
            assert status==s
        if status=="qualified":
            count=len(i);degree=np.bincount(np.r_[i,j],minlength=len(taxa))
            success+=1;pair_sum+=count;represented.update(np.flatnonzero(degree).tolist())
            for k,p in enumerate(ix):
                L[k][:,p]+=(x[k]-x[k].mean(0)).T*(degree[k]/(8*count))
        if r in prefix:
            out[r]=( [s.copy() for s in L],success,pair_sum,set(represented) )
    return out

def finalise(taxa,acc):
    L,success,pair_sum,represented=acc
    assert success>=M.h.MIN_SUCCESSFUL_DRAWS
    A=sum(s@t["x"] for s,t in zip(L,taxa,strict=True))/success
    A=(A+A.T)/2
    assert np.linalg.cond(A)<1e8
    L=[np.linalg.solve(A,s/success) for s in L]
    np.testing.assert_allclose(sum(s@t["x"] for s,t in zip(L,taxa,strict=True)),np.eye(5),atol=1e-10)
    for s in L:np.testing.assert_allclose(s.sum(1),0,atol=1e-10)
    b=sum(s@t["y"] for s,t in zip(L,taxa,strict=True))
    return b,L,dict(qualified_draws=success,mean_pairs_per_draw=pair_sum/success,represented_taxa=len(represented))

def combine(accs):
    return ([sum(q[0][i] for q in accs) for i in range(len(accs[0][0]))],
            sum(q[1] for q in accs),sum(q[2] for q in accs),set.union(*(q[3] for q in accs)))


def main(k):
    root=Path('work/bio18_geo/private')
    src=root/'decoded/observations.csv.gz'
    d,_=M.load_source(src,src.parent/'measurement_receipt.json',M.EXTRA)
    raw=pd.read_csv(src,dtype={'obs_id':str},usecols=['obs_id','accepted_key','taxon_name'],low_memory=False)
    _,d,_=pair(d,raw.loc[d.index,'obs_id'],read_axis(root/'axis'))
    assert (len(d),d.accepted_key.nunique())==(157493,241)
    c,taxa,keys,ck=setup(d)
    d=d[d.accepted_key.isin(keys)].copy()
    assert (len(d),len(keys),len(c),int(c.n_photos.sum()))==(153527,63,7112,153527)
    c2,_=M.geo_aggregate(d,1,M.EXTRA)
    pd.testing.assert_frame_equal(c,c2,check_exact=True,check_like=False) if c.index.equals(c2.index) else pd.testing.assert_frame_equal(c.reset_index(drop=True),c2.reset_index(drop=True))
    mp=pd.read_csv(M.S.MAP)
    lab=M.resolve(raw,keys,dict(zip(mp.species,mp.scheme+":"+mp.section)))
    trait=M.TRAITS[k]
    orig,L,sup=M.projection(taxa)
    test=finalise(taxa,snapshots(taxa,sequential_draws(taxa),(24,),True)[24])
    np.testing.assert_allclose(orig,test[0],atol=1e-10)
    pooled,Lp,sp=finalise(taxa,combine([snapshots(taxa,keyed_draws(seed,ck),(N,))[N] for seed in SEEDS]))
    _,sc=M.standardise_cells(c,M.EXTRA)
    cols=list(H.CLIMATE+M.EXTRA)+[H.PHENOTYPE[k]]
    for col in cols:d[col]=(d[col]-sc['global_mean'][col])/sc['global_sd'][col]
    obs=[]
    for key,(name,g) in zip(keys,d.groupby('accepted_key',sort=True),strict=True):
        assert key==name
        obs.append(dict(z=g[cols].to_numpy(),geo=g[['latitude','longitude']].to_numpy()))
    cells=[dict(z=np.column_stack([v['x'],v['y'][:,k]]),geo=v['geo']) for v in taxa]
    V=M.H
    seed=20261208+10000*k
    rows=[];diagnostics=[]
    def emit(spec,b,se,critical,sf,model_se,n):
        for j,axis in enumerate(M.B.AXES):
            u=se[j];v=b[j]
            rows.append(dict(spec=spec,trait=trait,axis=axis,beta=v,se=u,lo=v-critical*u,hi=v+critical*u,p=2*sf(abs(v/u)),model_se=model_se[j],model_p=2*sf(abs(v/model_se[j])),contributing_taxa=n))
    for spec,data,m in [('all_cells',cells,V.M),('coordinates',obs,6)]:
        if spec=='coordinates':V.RANGE_BOUNDS=(np.log(.1),np.log(5000.))
        T=V.prepare(data,lab,seed,m)
        theta,r,dg,variances,scale=V.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all()
        diagnostics.append(dict(spec=spec,trait=trait,range_km=scale,clusters=r['clusters'],mapped=int((lab!='unmapped').sum()),bounds=dg['boundaries'],gap=dg['start_objective_gap'],both=dg['both_starts_converged'],neighbors=m))
        if spec=='all_cells':
            for name,b,A,support in [('v51',orig,L,sup),('keyed3000',pooled,Lp,sp)]:
                cv,_=M.projection_cov(T,A,theta,r['nugget'],seed)
                u=np.sqrt(np.diag(cv))
                emit(name,b[:,k],u,norm.ppf(.975),norm.sf,u,support['represented_taxa'])
        df=r['clusters']-1
        emit(spec,r['beta'][6:11],np.sqrt(np.diag(r['cov_cluster'])[6:11]),student.ppf(.975,df),lambda z:student.sf(z,df),np.sqrt(np.diag(r['cov_model'])[6:11]),len(T))
        print('MODEL',diagnostics[-1],flush=True)
    a=pd.DataFrame(rows)
    ref=pd.read_csv('../current/manuscripts/integrated_v4_20261218/GEB_v42/aggregate/r2_axis_only_pointwise_1deg.csv').query("cohort=='axis_only_matched' and trait==@trait")
    cols=['beta','se','lo','hi','p']
    np.testing.assert_allclose(a[a.spec=='v51'].sort_values('axis')[cols],ref.sort_values('axis')[cols],rtol=1e-5,atol=1e-6)
    assert len(a)==20 and np.isfinite(a.select_dtypes('number')).all().all()
    out=Path('work/summary');out.mkdir(parents=True)
    a.to_csv(out/'results.csv',index=False)
    pd.DataFrame(diagnostics).to_csv(out/'diagnostics.csv',index=False)
    print('TRAIT_RESULTS',a.to_csv(index=False),flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
