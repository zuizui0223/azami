"""Paired main v43 and GrabCut, fixed 1 degree / historical 24 draws.
Main reproduction, then intersection under the unchanged eligibility gates.
Only aggregate output. No substitution for missing measurements."""
from statsmodels.stats.multitest import multipletests
from final_bridge import read_final,FIELDS,S1
import json,sys
from pathlib import Path
import gc
import numpy as np
import pandas as pd
from scipy.stats import norm
from axis_join import pair,read_axis
from analysis.v5 import part1_v143_v18_regional_covariance as P

def calculate(d,raw,mp,deg,mode):
    c,_=P.geo_aggregate(d,deg,P.EXTRA)
    z,_=P.standardise_cells(c,P.EXTRA)
    taxa=P.h.eligible_taxa(z);keys=[]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key);keys.append(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    if mode=="historical_full":
        assert (len(taxa),len(z),int(c.n_photos.sum()))==P.EXPECTED[deg]
    beta,L,support=P.projection(taxa)
    if mode=="historical_full":
        ref=pd.read_csv(P.REF)
        ref=ref[(ref["sample"]=="all_cells")&(ref["scale"]=="within_pair")&(ref.degrees==deg)]
        for j,axis in enumerate(P.B.AXES):
            for k,trait in enumerate(P.TRAITS):
                expected=ref[(ref.axis==axis)&(ref.trait==trait)].beta
                assert len(expected)==1
                np.testing.assert_allclose(beta[j,k],expected.iloc[0],atol=1e-10,rtol=1e-9)
    lab=P.resolve(raw,keys,mp)
    cols=c[["accepted_key","_latcell","_loncell","n_photos"]].reset_index(drop=True)
    return beta,L,taxa,lab,cols

def main():
    root=Path("work/bio18_geo/private")
    source=root/"decoded/observations.csv.gz"
    d,_=P.load_source(source,source.parent/"measurement_receipt.json",P.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,dtype={"obs_id":str},usecols=["obs_id","accepted_key","taxon_name"],low_memory=False)
    old,new,coverage=pair(d,raw.loc[d.index,"obs_id"],read_axis(root/"axis"))
    assert (len(old),len(new))==(157493,157493)
    m=pd.read_csv(P.S.MAP)
    assert len(m)==174 and m.species.is_unique
    mp=dict(zip(m.species,m.scheme+":"+m.section))
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    ids=raw.loc[new.index,"obs_id"]
    assert ids.is_unique
    v=read_final(Path('work/final/observations-three-traits.aesgcm')).set_index('obs_id').reindex(ids.to_numpy()).set_index(new.index)
    usable=np.isfinite(v[list(FIELDS)]).all(axis=1)
    a=new.loc[usable].copy()
    b=a.copy()
    np.testing.assert_allclose(a[S1[0]],v.loc[usable,FIELDS[0]],atol=1e-10,rtol=0)
    for field,f in zip(S1[1:],FIELDS[1:]):
        b[field]=v.loc[usable,f]
    pd.testing.assert_frame_equal(a.drop(columns=list(S1[1:])),b.drop(columns=list(S1[1:])),check_exact=True)
    panels={key:calculate(frame,raw,mp,1,key) for key,frame in [('main_full',new),('main_common',a),('grabcut_common',b)]}
    base=panels['main_full'][-1]
    assert (base.accepted_key.nunique(),len(base),int(base.n_photos.sum()))==(63,7112,153527)
    ba,La,ta,lab,ca=panels['main_common']
    bb,Lb,tb,lb,cb=panels['grabcut_common']
    assert ca.equals(cb) and np.array_equal(lab,lb)
    assert set(ca.accepted_key)<=set(base.accepted_key)
    mainpanel=new.accepted_key.isin(base.accepted_key)
    coverage.update(main_r2=int(mainpanel.sum()),common_pre_gates=len(a),
        common_in_main_r2=int((mainpanel&usable).sum()),retained=int(ca.n_photos.sum()),
        retained_taxa=len(ta),retained_cells=len(ca),unmapped=int((lab=='unmapped').sum()))
    print("COVERAGE",json.dumps(coverage),flush=True)
    np.testing.assert_array_equal(ba[:,0],bb[:,0])
    for left,right in zip(ta,tb,strict=True):
        for key in ['x','geo']:np.testing.assert_array_equal(left[key],right[key])
        np.testing.assert_array_equal(left['y'][:,0],right['y'][:,0])
    for left,right in zip(La,Lb,strict=True):np.testing.assert_array_equal(left,right)
    rows=[]
    for mode,(beta,L,taxa,sections,cells) in panels.items():
        for k,trait in enumerate(P.TRAITS):
            seed=20261208+10000*k
            T=P.H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa],sections,seed,P.H.M)
            theta,det,diag,variances,scale=P.H.estimate(T,True)
            good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
            assert good,(mode,trait,diag)
            cv,_=P.projection_cov(T,L,theta,det["nugget"],seed)
            se=np.sqrt(np.maximum(np.diag(cv),0))
            for j,axis in enumerate(P.B.AXES):
                bb=float(beta[j,k]);ss=float(se[j]);delta=norm.ppf(.975)*ss
                rows.append(dict(cohort=mode,trait=trait,axis=axis,beta=bb,se=ss,lo=bb-delta,hi=bb+delta,
                  p=2*norm.sf(abs(bb/ss)) if ss>0 else np.nan,pointwise_excludes_zero=bool(abs(bb)>delta),
                  taxa=len(taxa),cells=len(cells),records=int(cells.n_photos.sum())))
            del T
            gc.collect()
    tab=pd.DataFrame(rows)
    assert len(tab)==45
    ref=pd.read_csv('main-lock/manuscripts/integrated_v4_20261218/GEB_v42/aggregate/r2_axis_only_pointwise_1deg.csv').query("cohort=='axis_only_matched'")
    def numeric(frame):
        return frame.set_index(['trait','axis']).sort_index()[['beta','se','lo','hi','p']].to_numpy()
    observed=numeric(tab.query("cohort=='main_full'"))
    expected=numeric(ref)
    print('REFERENCE_MAX_ABS',np.max(abs(observed-expected),axis=0),flush=True)
    np.testing.assert_allclose(observed,expected,atol=1e-6,rtol=1e-5)
    np.testing.assert_allclose(numeric(tab.query("cohort=='main_common' and trait=='angle'")),numeric(tab.query("cohort=='grabcut_common' and trait=='angle'")),atol=1e-10)
    tab['holm15']=tab.groupby('cohort').p.transform(lambda p:multipletests(p,method='holm')[1])
    assert tab.p.notna().all()
    tab.to_csv(out/'paired.csv',index=False)
    (out/'coverage.json').write_text(json.dumps(coverage)+'\\n')
    print('PAIRED_TABLE',tab.to_csv(index=False),flush=True)
if __name__=='__main__':main()
