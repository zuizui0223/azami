"""Aggregate angle moments and mean-conditioned source mixture envelopes (PR234)."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
SHA='02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2'
K=['species','comparison','scale','region','continent']
WEIGHTS=['observer','record','depth16']
CA='Cirsium arvense'; CV='Cirsium vulgare'
N='native_leave_region_out'; I='introduced_vs_native'
TOL=1e-8

def load(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('regional.csv'),dtype={'region':str,'continent':str})
        x=pd.read_csv(z.open('draws.csv'),dtype={'region':str,'continent':str})
    assert len(d)==7839 and len(x)==10452
    assert not d.duplicated(K+['weight','endpoint']).any()
    assert not x.duplicated(K+['draw','endpoint']).any()
    np.testing.assert_allclose(d.target-d.reference,d.delta,atol=1e-12)
    np.testing.assert_allclose(x.target-x.reference,x.delta,atol=1e-12)
    a=d.pivot(index=K+['weight'],columns='endpoint',values='target').reset_index()
    b=x.pivot(index=K+['draw'],columns='endpoint',values='target').reset_index()
    assert len(a)==603 and len(b)==804
    cols=[c for c in a if c not in K+['weight']]
    dd=b.groupby(K)[cols].mean().sort_index()
    aa=a[a.weight=='depth16'].set_index(K)[cols].sort_index()
    np.testing.assert_allclose(dd,aa,atol=1e-12)
    np.testing.assert_allclose(a.trace,a[['variance_angle','variance_chroma','variance_outline']].sum(axis=1),atol=1e-10)
    b['second']=b.variance_angle+b.mean_angle**2
    c=b.groupby(K).second.mean()
    a['second']=a.variance_angle+a.mean_angle**2
    q=a.weight.eq('depth16')
    a.loc[q,'second']=pd.MultiIndex.from_frame(a.loc[q,K]).map(c).to_numpy()
    a['within_region']=a.second-a.mean_angle**2
    a['middle_angle']=1-a.low_angle-a.high_angle
    a['draw_mean_variance']=a.within_region-a.variance_angle
    assert (a.within_region>=-TOL).all() and (a.draw_mean_variance>=-TOL).all()
    assert a.middle_angle.between(-TOL,1+TOL).all()
    return a,d

def moment(g):
    mu=g.mean_angle.mean(); sec=g.second.mean(); v=sec-mu**2
    within=g.within_region.mean(); between=np.mean((g.mean_angle-mu)**2)
    assert abs(v-within-between)<TOL
    return dict(regions=len(g),mean=mu,second=sec,variance=v,within=within,between=between,
        mean_within_draw=g.variance_angle.mean(),draw_mean_variance=g.draw_mean_variance.mean(),
        low=g.low_angle.mean(),middle=g.middle_angle.mean(),high=g.high_angle.mean())

def envelope(src,mean,variance):
    m=src.mean_angle.to_numpy(); s=src.second.to_numpy()
    base=dict(donors=len(m),observed_mean=mean,observed_variance=variance,source_mean_min=m.min(),source_mean_max=m.max())
    if mean<m.min()-TOL or mean>m.max()+TOL:
        return dict(**base,status='mean_outside',min_variance=np.nan,max_variance=np.nan,lower_gap=np.nan,upper_gap=np.nan,certificate_error=np.nan)
    mean=float(np.clip(mean,m.min(),m.max()))
    # Enumerate all 1- and 2-vertex feasible combinations, independently of LP.
    vals=list(s[np.abs(m-mean)<=1e-12])
    for j in range(len(m)):
        for k in range(j+1,len(m)):
            if abs(m[j]-m[k])<1e-14:continue
            f=(mean-m[k])/(m[j]-m[k])
            if -1e-12<=f<=1+1e-12:vals.append(f*s[j]+(1-f)*s[k])
    assert vals
    eq=np.vstack((np.ones(len(m)),m));rhs=[1,mean]
    lo=linprog(s,A_eq=eq,b_eq=rhs,bounds=(0,None),method='highs')
    hi=linprog(-s,A_eq=eq,b_eq=rhs,bounds=(0,None),method='highs')
    assert lo.success and hi.success
    err=max(abs(lo.fun-min(vals)),abs(-hi.fun-max(vals)),np.max(abs(eq@lo.x-rhs)),np.max(abs(eq@hi.x-rhs)))
    assert err<TOL
    l=lo.fun-mean**2; h=-hi.fun-mean**2
    assert l>=-TOL and h>=l-TOL
    status='below' if variance<l-TOL else 'above' if variance>h+TOL else 'within'
    return dict(**base,status=status,min_variance=l,max_variance=h,lower_gap=variance-l,upper_gap=variance-h,certificate_error=err)

def main(path,out):
    a,d=load(path); observed=[];env=[];half=[]
    for sp,ng,ig in [(CA,40,50),(CV,37,74)]:
        for w in WEIGHTS:
            g=a[(a.species==sp)&(a.weight==w)]; n=g[g.comparison==N]; i=g[g.comparison==I]
            assert (len(n),len(i))==(ng,ig)
            panels=[('global',n,i)]
            if sp==CA:
                eu=n[n.continent=='1']; na=i[i.continent=='7'];assert (len(eu),len(na))==(29,46)
                panels.extend([('europe_NA',eu,na),('all_native_NA',n,na)])
            for panel,src,tgt in panels:
                for group,q in [('native',src),('introduced',tgt)]:
                    observed.append(dict(species=sp,weight=w,panel=panel,group=group,**moment(q)))
                if sp!=CA or panel=='global':continue
                z=moment(tgt)
                env.append(dict(panel=panel,weight=w,kind='NA_pooled',region='all',**envelope(src,z['mean'],z['variance'])))
                for row in tgt.itertuples():
                    env.append(dict(panel=panel,weight=w,kind='NA_region',region=row.region,**envelope(src,row.mean_angle,row.within_region)))
                for row in src.itertuples():
                    env.append(dict(panel=panel,weight=w,kind='native_LOO',region=row.region,**envelope(src[src.region!=row.region],row.mean_angle,row.within_region)))
        q=d[(d.species==sp)&(d.weight=='observer')&d.endpoint.isin(['low_angle','high_angle'])]
        q=q.pivot(index=K,columns='endpoint',values=['half0_delta','half1_delta']).reset_index()
        for comp in [N,I]:
            t=q[q[('comparison','')]==comp]
            for panel,z in [('global',t)]+([('europe_NA',t[t[('continent','')]==('1' if comp==N else '7')])] if sp==CA else []):
                lo=z[[('half0_delta','low_angle'),('half1_delta','low_angle')]].to_numpy()
                hi=z[[('half0_delta','high_angle'),('half1_delta','high_angle')]].to_numpy()
                for endpoint,v in [('low',lo),('high',hi),('middle',-lo-hi)]:
                    half.append(dict(species=sp,panel=panel,comparison=comp,endpoint=endpoint,regions=len(z),both_negative=int((v<0).all(axis=1).sum()),both_positive=int((v>0).all(axis=1).sum())))
    o=pd.DataFrame(observed);e=pd.DataFrame(env);h=pd.DataFrame(half)
    assert len(o)==24 and len(e)==489 and len(h)==18
    assert not e.duplicated(['panel','weight','kind','region']).any()
    assert e.certificate_error.max()<TOL
    c=e.groupby(['panel','weight','kind','status']).size().unstack(fill_value=0).reset_index()
    out.mkdir(parents=True,exist_ok=True)
    for name,table in [('moments',o),('envelopes',e),('envelope_counts',c),('observer_halves',h)]:table.to_csv(out/(name+'.csv'),index=False)
    (out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE',source_sha256=SHA,rows={x:len(y) for x,y in [('moments',o),('envelopes',e),('counts',c),('halves',h)]},max_lp_error=float(e.certificate_error.max())),indent=2)+'\n')
    print(o.to_string(index=False));print(c.to_string(index=False));print(e[e.kind=='NA_pooled'].to_string(index=False));print(h.to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.archive,a.out)
