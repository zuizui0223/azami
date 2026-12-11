"""Directional common-support decomposition for observed trait-climate distributions.
No fitting or categorical trait conversion. Exact for supplied joint probability
arrays; existing continuous KDE summaries identify the directional budget and
bounds on the exact joint overlap, not the joint overlap itself.
"""
from pathlib import Path
from zipfile import ZipFile
import argparse, hashlib, json
import numpy as np
import pandas as pd

TOL=1e-8
SINGLE_SHA='f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910'
MULTI_SHA='ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488'
KEY=['species','background','adjustment','weight','projection','climate_domain']

def tv(a,b):return float(np.abs(a-b).sum()/2)

def directional_budget(j0,j1):
    """Rows: conditioning coordinates; columns: response coordinates.
    For continuous KDE use quadrature probability masses, not density heights.
    Return a signed budget and a genuine common joint submeasure.
    Transpose both arrays for the reverse conditioning direction.
    """
    a,b=np.asarray(j0,float),np.asarray(j1,float)
    assert a.ndim==2 and a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    assert (a>=0).all() and (b>=0).all()
    np.testing.assert_allclose([a.sum(),b.sum()],1.,atol=TOL,rtol=0)
    p,q=a.sum(1),b.sum(1);f,g=a.sum(0),b.sum(0);m=np.minimum(p,q)
    alpha=float(m.sum());beta=float(np.minimum(f,g).sum())
    h=np.divide(a,p[:,None],out=np.zeros_like(a),where=p[:,None]>0)
    k=np.divide(b,q[:,None],out=np.zeros_like(b),where=q[:,None]>0)
    delta=m[:,None]*(k-h);s=delta.sum(0);event=g>f
    C=float(np.abs(delta).sum()/2);S=float(np.abs(s).sum()/2)
    G=float(s[event].sum());D=tv(f,g);X=float((g-f-s)[event].sum())
    common=m[:,None]*np.minimum(h,k);J=float(np.minimum(a,b).sum())
    assert np.all(common<=np.minimum(a,b)+TOL)
    np.testing.assert_allclose(common.sum(),alpha-C,atol=TOL,rtol=0)
    np.testing.assert_allclose(D,C-(C-S)-(S-G)+X,atol=TOL,rtol=0)
    assert alpha-C<=J+TOL and J<=min(alpha,beta)+TOL
    assert C>=S-TOL and S>=abs(G)-TOL
    return dict(condition_overlap=alpha,response_overlap=beta,
        conditional_difference_mass=C,pooled_shared_difference_mass=S,
        aligned_shared_mass=G,excess_signed_mass=X,conditional_cancellation=C-S,
        direction_misalignment=S-G,response_TV=D,joint_overlap=J,
        joint_overlap_lower=alpha-C,joint_overlap_upper=min(alpha,beta),
        joint_TV=1-J),common

def verify():
    # Same marginals, entirely opposite pairings. Neither marginal displacement
    # nor total response variance detects this example.
    a=np.diag([.5,.5]);b=np.fliplr(a)
    r,_=directional_budget(a,b)
    np.testing.assert_allclose([r[k] for k in ['response_TV','condition_overlap','conditional_difference_mass','conditional_cancellation','joint_overlap']],[0,1,1,1,0])
    # Condition distribution changes while conditional response distributions do not.
    h=np.array([[.9,.1],[.1,.9]])
    a=np.array([.7,.3])[:,None]*h;b=np.array([.2,.8])[:,None]*h
    r,_=directional_budget(a,b)
    np.testing.assert_allclose([r['conditional_difference_mass'],r['response_TV'],r['excess_signed_mass'],r['joint_TV']],[0,.4,.4,.5],atol=TOL)
    # Shared climate unchanged, same signed response shift at all climates.
    p=np.array([.4,.6]);a=p[:,None]*np.array([.6,.4]);b=p[:,None]*np.array([.4,.6])
    r,_=directional_budget(a,b)
    np.testing.assert_allclose([r['conditional_difference_mass'],r['pooled_shared_difference_mass'],r['aligned_shared_mass'],r['excess_signed_mass']],[.2,.2,.2,0],atol=TOL)
    # Disjoint conditioning support; shared measures exactly zero.
    a=np.array([[1.,0],[0,0]]);b=np.array([[0.,0],[0,1.]])
    r,_=directional_budget(a,b)
    np.testing.assert_allclose([r['condition_overlap'],r['conditional_difference_mass'],r['joint_overlap'],r['excess_signed_mass']],[0,0,0,1],atol=TOL)
    rng=np.random.default_rng(20261211);errors=[]
    for it in range(1000):
        a,b=rng.gamma(.4,1,(2,7,9));a[rng.random(a.shape)<.25]=0;b[rng.random(b.shape)<.25]=0
        a/=a.sum();b/=b.sum()
        r,c=directional_budget(a,b);rev,d=directional_budget(a.T,b.T)
        J=r['joint_overlap'];bound=max(r['joint_overlap_lower'],rev['joint_overlap_lower'])
        assert bound<=J+TOL and J<=min(r['joint_overlap_upper'],rev['joint_overlap_upper'])+TOL
        errors.extend([abs(J-rev['joint_overlap']),abs(c.sum()-r['joint_overlap_lower']),abs(d.sum()-rev['joint_overlap_lower']),abs(r['response_TV']-r['conditional_difference_mass']+r['conditional_cancellation']+r['direction_misalignment']-r['excess_signed_mass'])])
    return dict(synthetic_random_cases=1000,synthetic_direction_evaluations=2004,max_synthetic_error=float(max(errors)))

def load(path,sha,n):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        r=json.loads(z.read('receipt.json'));assert r['status']=='COMPLETE' and r['source']==161089
        s=pd.read_csv(z.open('summary.csv'));assert len(s)==n
        return s

def main(single,multi,out):
    rec=verify()
    a=load(single,SINGLE_SHA,90).rename(columns={'climate_axis':'climate_domain'});a['domain_kind']='single_axis'
    b=load(multi,MULTI_SHA,198);assert b.status.eq('COMPLETE').all()
    b['domain_kind']=np.where(b.climate_domain.eq('annual_PC3'),'annual_PC3','physical_pair')
    cols=KEY+['domain_kind','trait_common_mass','climate_common_mass','trait_TV','common_climate_trait_TV','common_mean_conditional_trait_TV','shared_gain_signed','excess_gain_signed']
    z=pd.concat([a[cols],b[cols]],ignore_index=True);assert len(z)==288 and not z.duplicated(KEY).any()
    assert np.isfinite(z.select_dtypes(include=np.number)).all().all()
    alpha=z.climate_common_mass;D=z.trait_TV
    C=alpha*z.common_mean_conditional_trait_TV;S=alpha*z.common_climate_trait_TV;G=z.shared_gain_signed;X=z.excess_gain_signed
    assert (alpha>0).all() and (alpha<=1+TOL).all() and (C<=alpha+TOL).all()
    assert (C>=S-TOL).all() and (S>=abs(G)-TOL).all()
    errors={}
    def check(k,x,y):
        e=float(np.max(np.abs(np.asarray(x)-np.asarray(y))));assert e<TOL,(k,e);errors[k]=e
    check('trait_overlap',z.trait_common_mass+D,1)
    check('original_signed_marginal',G+X,D)
    z['conditional_difference_mass']=C;z['pooled_shared_difference_mass']=S
    z['conditional_cancellation']=C-S;z['direction_misalignment']=S-G
    z['aligned_shared_mass']=G;z['excess_signed_mass']=X
    # Fractions are of integrated conditional discrepancy, not individual plants,
    # not fractions of marginal TV explained, and may be signed for alignment.
    z['cancellation_fraction']=np.where(C>TOL,(C-S)/C,np.nan)
    z['misalignment_fraction']=np.where(C>TOL,(S-G)/C,np.nan)
    z['aligned_fraction']=np.where(C>TOL,G/C,np.nan)
    z['joint_overlap_lower']=alpha-C
    z['joint_overlap_upper']=np.minimum(alpha,z.trait_common_mass)
    z['joint_TV_lower']=1-z.joint_overlap_upper
    z['joint_TV_upper']=1-z.joint_overlap_lower
    z['joint_extra_TV_lower']=z.joint_TV_lower-(1-alpha)
    z['joint_extra_TV_upper']=C
    assert (z.joint_overlap_lower<=z.joint_overlap_upper+TOL).all()
    assert (z.joint_overlap_lower>=-TOL).all()
    check('directional_budget',C-z.conditional_cancellation-z.direction_misalignment+X,D)
    check('fraction_budget',z.cancellation_fraction+z.misalignment_fraction+z.aligned_fraction,1)
    # All fixed domains retained, 16 domains per species/background/trait.
    summary=[]
    for k,g in z.groupby(['species','background','projection'],sort=True):
        assert len(g)==16
        row=dict(zip(['species','background','projection'],k))|{'domains':len(g)}
        for c in ['common_mean_conditional_trait_TV','conditional_difference_mass','cancellation_fraction','misalignment_fraction','aligned_fraction','joint_extra_TV_upper']:
            row[c+'_min']=float(g[c].min());row[c+'_max']=float(g[c].max())
        summary.append(row)
    s=pd.DataFrame(summary);assert len(s)==18
    # Compare traits using exact same climate domain and weights (no inference).
    t=z.pivot(index=['species','background','climate_domain'],columns='projection',values='aligned_fraction')
    assert len(t)==96
    ordering=t.assign(chroma_gt_both=t.chroma>t[['angle','outline']].max(axis=1),angle_gt_both=t.angle>t[['chroma','outline']].max(axis=1)).reset_index()
    out.mkdir(parents=True,exist_ok=True)
    z.to_csv(out/'directional_budget.csv',index=False)
    z[z.climate_domain.eq('annual_PC3')].to_csv(out/'annual_PC3_budget.csv',index=False)
    s.to_csv(out/'directional_summary.csv',index=False)
    ordering.to_csv(out/'cross_trait_ordering.csv',index=False)
    rec.update(status='COMPLETE',source=161089,source_sha256=[SINGLE_SHA,MULTI_SHA],summary_rows=len(z),group_rows=len(s),ordering_rows=len(ordering),max_numeric_error=max(errors.values()),errors=errors,record_only=True,annual_only=True,continuous_scalar_traits=True,no_new_fit=True,exact_empirical_joint_overlap=False,no_causal_inference=True)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec,indent=2))
    print(z[z.climate_domain.eq('annual_PC3')][['species','background','projection','common_mean_conditional_trait_TV','common_climate_trait_TV','conditional_cancellation','direction_misalignment','aligned_fraction','cancellation_fraction','joint_overlap_lower','joint_overlap_upper']].to_string(index=False))
    print(s[['species','background','projection','aligned_fraction_min','aligned_fraction_max','cancellation_fraction_min','cancellation_fraction_max']].to_string(index=False))
    print(ordering.groupby(['species','background'])[['chroma_gt_both','angle_gt_both']].sum().to_string())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--single',type=Path);p.add_argument('--multi',type=Path);p.add_argument('--out',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:print(json.dumps(verify(),indent=2))
    else:main(a.single,a.multi,a.out)
