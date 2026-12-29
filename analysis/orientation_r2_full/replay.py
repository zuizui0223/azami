"""Exact historical v51 R2 estimator (1-degree, 24 rarefactions, section + spatial covariance).
Matched original and new observation cohorts separately per frozen quality arm.
Always include denominator changes and fixed-support comparison; never optimize gate by P.
"""
import argparse,gc,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,ANGLE
from analysis.v5 import part1_v143_v18_regional_covariance as M
def design(d):
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    z,scales=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z);keys=[]
    for t,(k,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        assert t['taxon']==str(k);keys.append(k)
        t['x']=np.column_stack([t['x'],g[['_z6','_z7']].to_numpy()])
        t['geo']=g[['latitude','longitude']].to_numpy()
    lab=d.drop_duplicates('accepted_key').set_index('accepted_key').loc[keys,'section'].to_numpy(str)
    beta,L,sup=M.projection(taxa)
    return dict(c=c,z=z,taxa=taxa,beta=beta,L=L,sup=sup,lab=lab,scales=scales,keys=keys,
      n_obs=int(c.n_photos.sum()),n_cells=len(z),n_taxa=len(taxa),mapped=int((lab!='unmapped').sum()))
def fit(des,k):
    seed=20261208+10000*k
    T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in des['taxa']],des['lab'],seed,M.H.M)
    theta,det,dg,var,scale=M.H.estimate(T,True)
    good=bool(dg['converged'] and np.isfinite(theta).all() and np.isfinite(det['nugget']))
    se=np.full(5,np.nan)
    if good:
        cv,parts=M.projection_cov(T,des['L'],theta,det['nugget'],seed)
        se=np.sqrt(np.maximum(np.diag(cv),0))
    diag=dict(trait=M.TRAITS[k],converged=good,range_km=float(scale),boundaries=int(dg['boundaries']),start_gap=float(dg['start_objective_gap']),nugget=float(det['nugget']))
    del T;gc.collect()
    return se,diag
def rowset(des,cohort,fitmap):
    rows=[]
    for k,trait in enumerate(M.TRAITS):
        se,diag=fitmap[k]
        for j,axis in enumerate(M.B.AXES):
            b=float(des['beta'][j,k]);s=float(se[j])
            rows.append(dict(cohort=cohort,trait=trait,axis=axis,beta=b,se=s,lo=b-norm.ppf(.975)*s,hi=b+norm.ppf(.975)*s,p=float(2*norm.sf(abs(b/s))) if s>0 else np.nan,converged=diag['converged'],observations=des['n_obs'],cells=des['n_cells'],taxa=des['n_taxa']))
    df=pd.DataFrame(rows)
    df['holm15']=np.nan
    # Full family: if a fit fails, report unavailable rather than silently reduce family.
    if df.p.notna().all():df['holm15']=multipletests(df.p,method='holm')[1]
    return df
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--method',choices=['validity_only','tta_pose','flowering_only'],required=True);a=ap.parse_args()
    d=unseal(a.input/'r2-orientation-observations.aesgcm','orientation-r2-observation-comparison-v1',{'obs_id':str})
    assert len(d)==153527 and d.obs_id.is_unique
    baseline=design(d)
    assert (baseline['n_obs'],baseline['n_cells'],baseline['n_taxa'])==(153527,7112,63)
    assert baseline['sup']['qualified_draws']==24 and baseline['sup']['represented_taxa']==56
    np.testing.assert_allclose([baseline['beta'][0,0],baseline['beta'][2,0],baseline['beta'][4,1]],[.11625,-.18392,.20128],atol=6e-6)
    q=d[d[a.method].notna()].copy()
    old=design(q);newq=q.copy();newq[ANGLE]=newq[a.method];new=design(newq)
    for k in ('n_obs','n_cells','n_taxa','keys','sup'):assert old[k]==new[k]
    assert old['z'][['_latcell','_loncell','accepted_key','latitude','longitude']].equals(new['z'][['_latcell','_loncell','accepted_key','latitude','longitude']])
    for t,u,l,m in zip(old['taxa'],new['taxa'],old['L'],new['L'],strict=True):
        np.testing.assert_allclose(t['x'],u['x'],atol=1e-12,rtol=0)
        np.testing.assert_allclose(t['y'][:,1:],u['y'][:,1:],atol=1e-12,rtol=0)
        np.testing.assert_allclose(l,m,atol=1e-12,rtol=0)
    np.testing.assert_allclose(old['beta'][:,1:],new['beta'][:,1:],atol=1e-12,rtol=0)
    print('LOCKED_BASELINE',json.dumps({'beta':baseline['beta'].tolist(),'support':baseline['sup']}),flush=True)
    print('MATCHED',json.dumps({'method':a.method,'obs_with_result':len(q),'eligible_obs':old['n_obs'],'cells':old['n_cells'],'taxa':old['n_taxa'],'support':old['sup'],'old_beta':old['beta'].tolist(),'new_beta':new['beta'].tolist()}),flush=True)
    # Shared unchanged chroma/outline covariance fits are reused exactly.
    fit0={};fit1={}
    for k in range(3):
        fit0[k]=fit(old,k);print('FIT_OLD',fit0[k][1],flush=True)
        if k==0:
            fit1[k]=fit(new,k);print('FIT_NEW',fit1[k][1],flush=True)
        else:fit1[k]=fit0[k]
    table=pd.concat([rowset(old,'matched_archived_angle',fit0),rowset(new,'matched_new_angle',fit1)],ignore_index=True)
    a.out.mkdir(parents=True,exist_ok=True);table.to_csv(a.out/'r2-paired.csv',index=False)
    def support(s):return {k:s[k] for k in ('n_obs','n_taxa','n_cells','mapped','sup','scales')}
    receipt=dict(method=a.method,baseline=support(baseline),matched=support(old),obs_with_result=len(q),
        baseline_beta=baseline['beta'].tolist(),old_beta=old['beta'].tolist(),new_beta=new['beta'].tolist(),
        covariance_old=[fit0[k][1] for k in range(3)],covariance_new=[fit1[k][1] for k in range(3)],
        adopted_estimator='exact historical 1-degree 24 rarefactions, Matérn spatial, taxon and section covariance; paired common observations and re-applied historical eligibility',model_not_selected_by_significance=True,physical_attitude_corrected=False)
    (a.out/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False))
    print('PAIRED_R2_BEGIN\n'+table.to_csv(index=False)+'PAIRED_R2_END',flush=True)
if __name__=='__main__':main()
