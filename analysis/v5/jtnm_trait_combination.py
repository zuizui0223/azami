"""Climate-transported phenotype marginal/association decomposition, PR259 aggregates."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
from itertools import product, combinations
import numpy as np
import pandas as pd

SHA='d0ab6fc740760cad55b0b826bd965eeb6d6b78e0fd06842572e61e6de199db2a'
KEY=['species','comparison','scale','region','continent','background','weight','resolution','measure','representation','floor','functional']
TRAITS=('chroma','angle','outline'); LEVELS=('low','middle','high')
JOINT=['joint:'+':'.join(x) for x in product(LEVELS,repeat=3)]
TOL=1e-10

def margin(x,j):
    return x.sum(axis=tuple(k for k in range(3) if k!=j))

def update(x,p,j):
    shape=[1,1,1];shape[j]=3
    return x*(margin(p,j)/margin(x,j)).reshape(shape)

def kl(p,q):
    return float(np.sum(p*np.log(p/q)))

def tv(p,q):
    return float(.5*np.abs(p-q).sum())

def fit(p,q):
    assert p.shape==q.shape==(3,3,3) and min(p.min(),q.min())>0
    np.testing.assert_allclose([p.sum(),q.sum()],1,atol=TOL,rtol=0)
    singles=[update(q,p,j) for j in range(3)]
    r=q.copy()
    for iteration in range(1,10001):
        for j in range(3):r=update(r,p,j)
        err=max(np.max(np.abs(margin(r,j)-margin(p,j))) for j in range(3))
        if err<=1e-13:break
    else:raise ValueError('IPF failed')
    assert r.min()>0
    np.testing.assert_allclose(r.sum(),1,atol=TOL,rtol=0)
    total=kl(p,q);marg=kl(r,q);res=kl(p,r)
    a=kl(singles[0],q);b=kl(r,singles[0]);err2=max(abs(total-marg-res),abs(total-a-b-res))
    for j,s in enumerate(singles):
        err2=max(err2,abs(kl(s,q)-kl(margin(p,j),margin(q,j))),abs(total-kl(p,s)-kl(s,q)))
    assert err2<1e-9 and min(total,marg,res,a,b)>-TOL
    # log(R/Q) must be a sum of one-way log multipliers (no changed reference interaction).
    z=np.log(r/q);mean=z.mean();add=sum(z.mean(axis=tuple(k for k in range(3) if k!=j)).reshape(tuple(3 if k==j else 1 for k in range(3))) for j in range(3))-2*mean
    err3=float(np.max(np.abs(z-add)));assert err3<1e-9
    row=dict(TV_original=tv(p,q),KL_original=total,KL_all_margins=marg,KL_after_all_margins=res,
        KL_chroma_first=a,KL_other_margins_after_chroma=b,TV_after_all_margins=tv(p,r),
        KL_residual_fraction=res/total if total>TOL else np.nan,KL_chroma_fraction=a/total if total>TOL else np.nan,
        KL_all_margins_fraction=marg/total if total>TOL else np.nan,iterations=iteration,max_margin_error=float(err),
        max_KL_identity_error=float(err2),max_log_interaction_error=err3)
    for j,t in enumerate(TRAITS):
        row['TV_after_'+t]=tv(p,singles[j]);row['KL_after_'+t]=kl(p,singles[j]);row['KL_margin_'+t]=kl(singles[j],q)
    for i,j in combinations(range(3),2):
        k=3-i-j;row['TV_pair_'+TRAITS[i]+'_'+TRAITS[j]]=tv(p.sum(axis=k),r.sum(axis=k))
    return row,r

def test():
    rng=np.random.default_rng(44);q=rng.dirichlet(np.ones(27)).reshape(3,3,3)
    p=q*np.array([.3,1.,2.])[:,None,None]*np.array([1.2,.4,1.4])[None,:,None];p/=p.sum()
    z,r=fit(p,q);np.testing.assert_allclose(r,p,atol=TOL,rtol=0);assert z['KL_after_all_margins']<TOL
    q=np.ones((3,3,3))/27;d=np.array([1.,-1.,0.]);p=q+.01*d[:,None,None]*d[None,:,None]*d[None,None,:]
    z,r=fit(p,q);assert z['KL_original']>0;np.testing.assert_allclose(r,q,atol=TOL);np.testing.assert_allclose(z['KL_residual_fraction'],1,atol=TOL)
    assert max(z[k] for k in z if k.startswith('TV_pair_'))<TOL
    print('PASS multiplicative marginal shift and three-way parity examples')

def run(source,out):
    test();assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with ZipFile(source) as z:
        assert z.testzip() is None
        rec=json.load(z.open('receipt.json'));t=pd.read_csv(z.open('transport.csv'));jtv=pd.read_csv(z.open('joint_tv.csv'))
    assert rec['source']==161089 and rec['status']=='COMPLETE' and len(t)==138240 and len(jtv)==960
    assert not t.duplicated(KEY+['endpoint']).any()
    rows=[];states=[];err=0.;t=t[t.functional.isin(['full','shared','excess'])]
    for key,g in t.groupby(KEY,sort=True):
        assert len(g)==36;meta=dict(zip(KEY,key));g=g.set_index('endpoint');h=g.loc[JOINT];a=h.alpha.iloc[0];mass={'full':1.,'shared':a,'excess':1-a}[key[-1]];assert mass>0
        p=h.actual.to_numpy().reshape(3,3,3);q=h.predicted_lower.to_numpy().reshape(3,3,3)
        np.testing.assert_allclose(p.sum(),mass,atol=TOL,rtol=0)
        missing=max(0.,mass-q.sum());np.testing.assert_allclose(h.predicted_upper-h.predicted_lower,missing,atol=TOL,rtol=0)
        for x,col in [(p,'actual'),(q,'predicted_lower')]:
            for k,tr in enumerate(TRAITS):
                v=g.loc[[tr+':'+l for l in LEVELS],col].to_numpy();err=max(err,float(np.max(np.abs(margin(x,k)-v))));np.testing.assert_allclose(margin(x,k),v,atol=TOL,rtol=0)
        base=dict(**meta,component_mass=mass,missing_fraction=missing/mass)
        if missing/mass>TOL:rows.append(dict(**base,status='incomplete_climate_support'));continue
        if min(p.min(),q.min())<=0:rows.append(dict(**base,status='zero_state_mass'));continue
        p/=p.sum();q/=q.sum();v,r=fit(p,q);rows.append(dict(**base,status='complete',**v))
        for k,l in enumerate(JOINT):states.append(dict(**meta,endpoint=l,actual=p.ravel()[k],transported_native=q.ravel()[k],all_margin_adjusted=r.ravel()[k]))
    d=pd.DataFrame(rows);s=pd.DataFrame(states);assert len(d)==2880 and len(s)==1696*27
    assert d.status.eq('complete').sum()==1696
    q=d.query('functional=="full" and status=="complete"').merge(jtv,on=KEY[:-1],validate='one_to_one')
    np.testing.assert_allclose(q.TV_original,q.lower_TV,atol=TOL,rtol=0);np.testing.assert_allclose(q.TV_original,q.upper_TV,atol=TOL,rtol=0)
    out.mkdir(parents=True,exist_ok=True);d.to_csv(out/'metrics.csv',index=False);s.to_csv(out/'states.csv',index=False)
    summary=dict(status='COMPLETE',source=161089,source_sha256=SHA,conditions=len(d),complete=int(d.status.eq('complete').sum()),incomplete=int(d.status.ne('complete').sum()),state_rows=len(s),max_marginal_replay_error=err,max_margin_error=float(d.max_margin_error.max()),max_KL_identity_error=float(d.max_KL_identity_error.max()),max_log_interaction_error=float(d.max_log_interaction_error.max()),aggregate_only=True,no_new_fit=True,no_causal_inference=True)
    (out/'receipt.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary))
    k=d.query('measure=="D1_PC3" and representation=="BIO15_RSDS" and resolution=="quintile" and floor=="represented"')
    print(k[['species','comparison','background','weight','functional','TV_original','TV_after_chroma','TV_after_all_margins','KL_chroma_fraction','KL_residual_fraction','KL_original','KL_after_all_margins']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.source,a.out)
