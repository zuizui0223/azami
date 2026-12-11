"""Part II: nested log-linear reweighting of previously verified climate-transport tables."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
from itertools import product, combinations
import numpy as np
import pandas as pd

BUNDLE='e9645bb0116616fcd47b9c63f7e158b2c4db6ee49c4fc17fca92d66d4cd4de5d'
SOURCE='d0ab6fc740760cad55b0b826bd965eeb6d6b78e0fd06842572e61e6de199db2a'
KEY=['species','comparison','scale','region','continent','background','weight','resolution','measure','representation','floor','functional']
STATES=['joint:'+':'.join(z) for z in product(('low','middle','high'),repeat=3)]
TOL=1e-9

def tv(a,b):return float(.5*np.abs(a-b).sum())
def kl(a,b):return float(np.sum(a*np.log(a/b)))
def close(a,b):np.testing.assert_allclose(a,b,atol=TOL,rtol=0)
def margin(x,keep):return x.sum(axis=tuple(j for j in range(x.ndim) if j not in keep),keepdims=True)

def ipf(q,p,keeps):
    r=q.copy(); goals=[margin(p,k) for k in keeps]
    for n in range(1,10001):
        for k,m in zip(keeps,goals):r*=m/margin(r,k)
        err=max(float(np.max(np.abs(margin(r,k)-m))) for k,m in zip(keeps,goals))
        if err<1e-13:break
    else:raise RuntimeError('IPF convergence failure')
    assert r.min()>0;close(r.sum(),1.)
    # The fitted log ratio must lie in the span of the specified marginal terms.
    lr=np.log(r/q);res=lr.copy()
    for j in range(r.ndim):res-=res.mean(axis=j,keepdims=True)
    err_log=float(np.max(np.abs(res)));assert err_log<TOL
    ident=abs(kl(p,q)-kl(r,q)-kl(p,r));assert ident<TOL
    return r,n,err,err_log,ident

def partition(p,q,r1):
    r2,n,e,l,i=ipf(q,p,list(combinations(range(3),2)))
    total=kl(p,q);a,b,c=kl(r1,q),kl(r2,r1),kl(p,r2)
    err=abs(total-a-b-c);assert err<TOL
    close(kl(p,r1),b+c);close(kl(r2,q),a+b)
    assert min(a,b,c)>-TOL
    ratio=p/q
    return dict(KL_total=total,KL_oneway=a,KL_pairwise_increment=b,KL_threeway_residual=c,
        pairwise_fraction_of_association=b/(b+c) if b+c>TOL else np.nan,
        threeway_fraction_of_association=c/(b+c) if b+c>TOL else np.nan,
        threeway_fraction_total=c/total if total>TOL else np.nan,
        TV_original=tv(p,q),TV_oneway=tv(p,r1),TV_pairwise=tv(p,r2),
        ratio_min=float(ratio.min()),ratio_max=float(ratio.max()),ratio_spread=float(ratio.max()/ratio.min()),
        maximal_thinning_retention=float(1/ratio.max()),pair_iterations=n,
        max_margin_error=e,max_interaction_error=l,max_identity_error=max(i,err)),r2

def common_sort(P,Q):
    # rows shared/excess; original component masses identical
    close(P.sum(1),Q.sum(1));mass=P.sum(1)
    R,n,e,l,i=ipf(Q,P,[(0,),(1,)])
    a,b=kl(R,Q),kl(P,R);total=kl(P,Q);close(a+b,total)
    lr=np.log(P/Q);d=lr[1]-lr[0]
    return dict(KL_context_joint=total,KL_common_sort=a,KL_context_residual=b,
        context_residual_fraction=b/total if total>TOL else np.nan,
        TV_context_joint=tv(P,Q),TV_common_sort_residual=tv(P,R),
        shared_conditional_TV_after_common_sort=tv(P[0]/mass[0],R[0]/mass[0]),
        excess_conditional_TV_after_common_sort=tv(P[1]/mass[1],R[1]/mass[1]),
        context_log_ratio_range=float(np.ptp(d)),context_ratio_spread=float(np.exp(np.ptp(d))),
        shared_mass=mass[0],excess_mass=mass[1],iterations=n,margin_error=e,interaction_error=l,identity_error=i)

def tests():
    rng=np.random.default_rng(40);q=rng.uniform(.1,1,(3,3,3));q/=q.sum()
    p=q*np.array([.5,1.,2.])[:,None,None];p/=p.sum();r1=ipf(q,p,[(0,),(1,),(2,)])[0];a,_=partition(p,q,r1);assert a['KL_pairwise_increment']<TOL and a['KL_threeway_residual']<TOL
    p=q*np.exp(np.array([[0,1,0],[1,0,0],[0,0,1]]))[:,:,None];p/=p.sum();r1=ipf(q,p,[(0,),(1,),(2,)])[0];a,_=partition(p,q,r1);assert a['KL_pairwise_increment']>1e-4 and a['KL_threeway_residual']<TOL
    q=np.ones((3,3,3))/27;v=np.array([1,-1,0]);p=q+.01*v[:,None,None]*v[None,:,None]*v[None,None,:];a,_=partition(p,q,q);assert a['KL_threeway_residual']>1e-4 and a['KL_pairwise_increment']<TOL
    Q=np.array([[.15,.20,.15],[.20,.10,.20]]);P=Q*np.array([.6,1.2,2.]);P*=Q.sum(1)[:,None]/P.sum(1)[:,None];assert common_sort(P,Q)['KL_context_residual']<TOL
    P=np.array([[.05,.20,.25],[.25,.20,.05]]);assert common_sort(P,Q)['KL_context_residual']>1e-4
    print('PASS marginal, pairwise, three-way and context-specific synthetic cases')

def run(bundle,source,out):
    tests();assert hashlib.sha256(bundle.read_bytes()).hexdigest()==BUNDLE and hashlib.sha256(source.read_bytes()).hexdigest()==SOURCE
    with ZipFile(bundle) as z:
        assert z.testzip() is None;rec=json.load(z.open('receipt.json'));d=pd.read_csv(z.open('metrics.csv'));s=pd.read_csv(z.open('states.csv'))
    with ZipFile(source) as z:
        assert z.testzip() is None;u=json.load(z.open('receipt.json'));t=pd.read_csv(z.open('transport.csv'))
    assert rec['source']==u['source']==161089 and len(d)==2880 and len(s)==45792 and len(t)==138240
    assert not d.duplicated(KEY).any() and not s.duplicated(KEY+['endpoint']).any() and not t.duplicated(KEY+['endpoint']).any()
    # Exact original joint mass replay, prior fitted margin table and metrics replay.
    s=s.merge(d[KEY+['component_mass','KL_original','KL_all_margins','KL_after_all_margins','TV_original','TV_after_all_margins']],on=KEY,validate='many_to_one')
    j=s.merge(t[KEY+['endpoint','actual','predicted_lower']],on=KEY+['endpoint'],suffixes=('','_src'),validate='one_to_one');assert len(j)==len(s)
    close(j.actual*j.component_mass,j.actual_src);close(j.transported_native*j.component_mass,j.predicted_lower)
    table={};rows=[];states=[]
    for key,g in s.groupby(KEY,sort=True):
        g=g.set_index('endpoint').loc[STATES];assert len(g)==27
        p,q,r1=[g[c].to_numpy().reshape(3,3,3) for c in ('actual','transported_native','all_margin_adjusted')]
        for x in (p,q,r1):assert x.min()>0;close(x.sum(),1.)
        for k in range(3):close(margin(p,(k,)),margin(r1,(k,)))
        close([kl(p,q),kl(r1,q),kl(p,r1),tv(p,q),tv(p,r1)],g[['KL_original','KL_all_margins','KL_after_all_margins','TV_original','TV_after_all_margins']].iloc[0])
        a,r2=partition(p,q,r1);mass=float(g.component_mass.iloc[0]);meta=dict(zip(KEY,key));rows.append(dict(**meta,**a));table[key]=(p.ravel(),q.ravel(),mass)
        for l,x,y,z,w in zip(STATES,p.ravel(),q.ravel(),r1.ravel(),r2.ravel()):states.append(dict(**meta,endpoint=l,actual=x,transported_native=y,oneway_adjusted=z,pairwise_adjusted=w,relative_weight=x/y))
    a=pd.DataFrame(rows);assert len(a)==1696;out1=d[KEY+['status','component_mass','missing_fraction']].merge(a,on=KEY,how='left',validate='one_to_one');assert len(out1)==2880
    assert out1.KL_total.notna().equals(out1.status.eq('complete'))
    cr=[]
    for key,g in d.groupby(KEY[:-1],sort=True):
        assert len(g)==3;meta=dict(zip(KEY[:-1],key));status=dict(zip(g.functional,g.status));row=dict(**meta,status='complete' if all(v=='complete' for v in status.values()) else 'incomplete_components')
        if row['status']=='complete':
            f=table[key+('full',)];sh=table[key+('shared',)];ex=table[key+('excess',)];P=np.stack([sh[0]*sh[2],ex[0]*ex[2]]);Q=np.stack([sh[1]*sh[2],ex[1]*ex[2]])
            close(P.sum(0),f[0]);close(Q.sum(0),f[1]);close(P.sum(),1.);close(Q.sum(),1.);row.update(common_sort(P,Q))
        cr.append(row)
    b=pd.DataFrame(cr);assert len(b)==960
    st=pd.DataFrame(states);assert len(st)==45792
    out.mkdir(parents=True,exist_ok=True)
    for name,x in [('partition',out1),('states',st),('context_sort',b)]:x.to_csv(out/(name+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source=161089,bundle_sha256=BUNDLE,source_sha256=SOURCE,partition_rows=len(out1),complete_partition_rows=len(a),state_rows=len(st),context_rows=len(b),complete_context_rows=int(b.status.eq('complete').sum()),max_margin_error=float(a.max_margin_error.max()),max_identity_error=float(a.max_identity_error.max()),max_interaction_error=float(a.max_interaction_error.max()),max_context_identity_error=float(b.identity_error.max()),aggregate_only=True,no_causal_inference=True)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))
    primary='measure=="D1_PC3" and representation=="BIO15_RSDS" and resolution=="quintile" and floor=="represented"'
    print(out1.query(primary)[['species','comparison','functional','background','weight','TV_oneway','TV_pairwise','pairwise_fraction_of_association','threeway_fraction_total','ratio_spread','maximal_thinning_retention']].to_string(index=False))
    print(b.query(primary)[['species','comparison','background','weight','TV_common_sort_residual','shared_conditional_TV_after_common_sort','excess_conditional_TV_after_common_sort','context_residual_fraction','context_ratio_spread']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('bundle','source','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();run(a.bundle,a.source,a.out)
