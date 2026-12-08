"""Paired compatibility diagnostic for the fixed V15.5 joint estimand.
No new estimator, scale, sample selection, weights, or inference search.
All original endpoints and full V15.5 point/interval replay required.
"""
import argparse,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import v155_joint_regional as J
from analysis.v5 import v146_regional_support_bridge as V

def quadratic_loss(G,delta):
    return np.einsum('bkt,bkl,blt->bt',delta,G,delta)

def self_test():
    J.self_test()
    rng=np.random.default_rng(156)
    x=rng.normal(size=(4,17,5))
    g=np.einsum('bnk,bnl->bkl',x,x)
    b=rng.normal(size=(4,5,3))
    np.testing.assert_allclose(quadratic_loss(g,b),((x@b)**2).sum(1),atol=1e-10)
    assert (quadratic_loss(g,b)>=0).all()
    np.testing.assert_array_equal(quadratic_loss(g,np.zeros_like(b)),np.zeros((4,3)))
    print('PASS support-compatibility quadratic identity',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ('source','receipt','reference','observer-roster','out'):p.add_argument('--'+k,type=Path)
    a=p.parse_args();self_test()
    if a.self_test:return
    d,prov=V.load_source(a.source,a.receipt,V.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=pd.read_csv(a.source,usecols=['obs_id'],dtype={'obs_id':str})
    obs=pd.read_csv(a.observer_roster,dtype=str)
    assert len(roster)==313350 and roster.obs_id.is_unique and len(obs)==665115 and obs.obs_id.is_unique
    linked=roster.obs_id.map(obs.set_index('obs_id').user_id)
    assert linked.loc[d.index].notna().all()
    d['_observer']=pd.factorize(linked.loc[d.index],sort=False)[0]
    assert (d._observer>=0).all()
    designs=[J.source(d,deg) for deg in (1,5)]
    assert len(np.intersect1d(designs[0]['keys'],designs[1]['keys']))==31
    shared=J.joint_weights(designs)
    ref=pd.read_csv(a.reference/'estimates.csv').fillna('')
    old=pd.read_csv(a.reference/'v143_signed.csv')
    fits={m:[] for m in ('shared_taxon','shared_taxon_geo_observer')};rows=[]
    for q in designs:
        vals,w,tw,err=J.refit(q,shared)
        for method in fits:
            f=J.evaluate(q,vals,w,tw,designs[0]['sd'],method=='shared_taxon_geo_observer')
            fits[method].append(f)
            if method=='shared_taxon':J.validate(q,f,ref,old)
            rows+=J.summarize('historical_'+str(q['deg'])+'_own_units',method,f['raw'],np.linalg.solve(f['G'],f['C']))
            rows+=J.summarize('historical_'+str(q['deg'])+'_common_units',method,f['common'],np.linalg.solve(f['G_common'],f['C_common']))
    delta=[];loss=[]
    for method,(a1,a5) in fits.items():
        S=(a1['common']+a5['common'])/2
        G=(a1['G_common']+a5['G_common'])/2;C=(a1['C_common']+a5['C_common'])/2
        beta=np.linalg.solve(G,C)
        b1=np.linalg.solve(a1['G_common'],a1['C_common'])
        b5=np.linalg.solve(a5['G_common'],a5['C_common'])
        rows+=J.summarize('joint_equal_support_mass',method,S,beta)
        delta+=J.summarize('coarse_minus_fine_common_units',method,a5['common']-a1['common'],b5-b1)
        # Nonnegative in-sample loss increment relative to separate slopes.
        # Descriptive model-compatibility diagnostic, not prediction or new test.
        cost=(quadratic_loss(a1['G_common'],beta-b1)+quadratic_loss(a5['G_common'],beta-b5))/2
        assert (cost>=-1e-12).all()
        for t,name in enumerate(V.TRAITS):
            z=cost[:,t]
            loss.append(dict(inference=method,trait=name,extra_mean_squared_loss=z[0],lo=np.quantile(z[1:],.025),hi=np.quantile(z[1:],.975),draws=J.B))
    replay=pd.DataFrame(rows);assert len(replay)==230
    with zipfile.ZipFile(a.reference/'v155.zip') as z:
        assert z.testzip() is None and set(z.namelist())=={'estimates.csv','receipt.json'}
        previous=pd.read_csv(io.BytesIO(z.read('estimates.csv'))).fillna('')
    pd.testing.assert_frame_equal(replay,previous,check_dtype=False,rtol=0,atol=1e-10)
    print('PASS all 230 V15.5 estimates and conditional intervals',flush=True)
    tab=pd.DataFrame(delta);assert len(tab)==46 and np.isfinite(tab[['estimate','lo','hi']]).all().all()
    a.out.mkdir(parents=True,exist_ok=True)
    tab.to_csv(a.out/'paired_support_differences.csv',index=False)
    pd.DataFrame(loss).to_csv(a.out/'common_slope_loss.csv',index=False)
    replay.to_csv(a.out/'v155_replay.csv',index=False)
    (a.out/'receipt.json').write_text(json.dumps(dict(status='FIXED_SUPPORT_COMPATIBILITY_COMPLETE',source=prov,v155_replayed_rows=230,paired_difference_rows=46,loss_rows=6,shared_resamples=J.B,same_source_and_masks=True,common_units='original 1-degree scales',differences_include_taxon_membership_and_pair_support=True,not_equivalence_test=True,not_calibrated_spatial_null=True,not_outcome_selected=True,no_raw_exports=True),indent=2)+'\n')
    print(tab.to_csv(index=False),flush=True)
    print(pd.DataFrame(loss).to_csv(index=False),flush=True)
if __name__=='__main__':main()
