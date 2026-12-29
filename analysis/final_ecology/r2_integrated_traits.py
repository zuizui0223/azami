"""Exploratory v43 cohort update. Preassign each endpoint to its measurement
source before estimation. Run paired and historical controls in the same job."""
from r2_paired_main import calculate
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


SOURCES={'angle':'main_full','chroma':'grabcut_common','outline':'grabcut_common'}
FOCAL={('angle','annual_rain'):1,('angle','radiation'):-1,('chroma','precipitation_seasonality'):1}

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
    assert set(P.TRAITS)==set(SOURCES)
    assert (len(ta),len(ca),int(ca.n_photos.sum()))==(62,7028,145233)
    plan=[(SOURCES[t],k,t) for k,t in enumerate(P.TRAITS)]
    plan.extend((arm,k,t) for arm in panels for k,t in enumerate(P.TRAITS) if SOURCES[t]!=arm)
    rows=[]
    diagnostics=[]
    for mode,k,trait in plan:
            beta,L,taxa,sections,cells=panels[mode]
            primary=SOURCES[trait]==mode
            seed=20261208+10000*k
            T=P.H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa],sections,seed,P.H.M)
            theta,det,diag,variances,scale=P.H.estimate(T,True)
            good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
            assert good,(mode,trait,diag)
            cv,_=P.projection_cov(T,L,theta,det["nugget"],seed)
            se=np.sqrt(np.maximum(np.diag(cv),0))
            for j,axis in enumerate(P.B.AXES):
                bb=float(beta[j,k]);ss=float(se[j]);delta=norm.ppf(.975)*ss
                rows.append(dict(primary=primary,cohort=mode,trait=trait,axis=axis,beta=bb,se=ss,lo=bb-delta,hi=bb+delta,
                  p=2*norm.sf(abs(bb/ss)) if ss>0 else np.nan,pointwise_excludes_zero=bool(abs(bb)>delta),
                  taxa=len(taxa),cells=len(cells),records=int(cells.n_photos.sum())))
            diagnostics.append(dict(cohort=mode,trait=trait,primary=primary,range_km=float(scale),converged=good,unmapped=int((sections=='unmapped').sum()),boundaries=int(diag['boundaries']),start_gap=float(diag['start_objective_gap'])))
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
    assert np.isfinite(tab.p).all()
    result=tab[tab.primary].copy()
    assert len(result)==15 and not result.duplicated(['trait','axis']).any()
    result['holm15']=multipletests(result.p,method='holm')[1]
    result['focal']=[(t,a) in FOCAL for t,a in zip(result.trait,result.axis)]
    result['expected_direction']=[FOCAL.get((t,a),0) for t,a in zip(result.trait,result.axis)]
    result['supported']=result.focal & result.pointwise_excludes_zero & (np.sign(result.beta)==result.expected_direction)
    assert result.focal.sum()==3
    result.to_csv(out/'integrated.csv',index=False)
    tab['holm15_panel']=tab.groupby('cohort').p.transform(lambda p:multipletests(p,method='holm')[1])
    tab.to_csv(out/'controls.csv',index=False)
    pd.DataFrame(diagnostics).to_csv(out/'diagnostics.csv',index=False)
    (out/'coverage.json').write_text(json.dumps(coverage)+'\n')
    print('INTEGRATED',result.to_csv(index=False),flush=True)
    print('DIAGNOSTICS',pd.DataFrame(diagnostics).to_csv(index=False),flush=True)
    header='|Trait|Panel|Axis|N|Beta|95% CI|P|Holm15|'
    lines=['# Exploratory R2 with endpoint-specific coverage','',header,'|---|---|---|---:|---:|---|---:|---:|']
    for r in result.itertuples():
        lines.append(f'|{r.trait}|{r.cohort}|{r.axis}|{r.records}|{r.beta:.5f}|[{r.lo:.5f}, {r.hi:.5f}]|{r.p:.6g}|{r.holm15:.6g}|')
    lines.extend(['','The historical orientation panel and paired GrabCut panel differ. See controls.csv for matched comparisons. This design followed prior inspection of outcomes.'])
    import os
    Path(os.environ['GITHUB_STEP_SUMMARY']).write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
