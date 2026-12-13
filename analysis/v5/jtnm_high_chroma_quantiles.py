"""High-chroma conditional empirical quantiles on fixed common climate support.

Internal cell arrays are never exported. Quantiles are first cumulative mass >= q.
Output is the shared-climate-weighted average of cell quantiles, not the quantile
of a pooled distribution or an estimate of the population maximum.
"""
import json
import sys
import zipfile
from pathlib import Path
import numpy as np

PROBS=np.array([.1,.25,.5,.75,.9])
DEPTHS={'moderate':(20,10,10.),'deep':(40,20,20.)}
TOL=1e-8
CDF_TIE_TOL=1e-12  # numerical tie convention in normalized cumulative mass only
BASE={'status','common_mass','support_fraction','strict_support_fraction','eligible_cells'}
VECTORS={'reference_quantiles','target_quantiles','delta_quantiles'}
SCALARS={'reference_lower_width','target_lower_width','delta_lower_width',
         'reference_upper_width','target_upper_width','delta_upper_width',
         'reference_iqr','target_iqr','delta_iqr',
         'reference_high_variance','target_high_variance','delta_high_variance',
         'reference_high_mean','target_high_mean','delta_high_mean',
         'reference_high_fraction','target_high_fraction','delta_high_fraction',
         'high_conditional_variance_contribution'}

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=TOL)

def quantiles_sorted(y,w):
    y=np.asarray(y,float);w=np.asarray(w,float)
    if not len(y) or y.shape!=w.shape or not np.isfinite(y).all() or not np.isfinite(w).all() or np.any(w<=0) or np.any(np.diff(y)<0):
        raise ValueError('invalid sorted positive-weight high-chroma sample')
    # Normalization can put an exact probability boundary one ulp to either
    # side of q. Preserve the first crossing under positive weight rescaling.
    cum=np.cumsum(w.astype(np.longdouble),dtype=np.longdouble)
    cdf=cum/cum[-1]
    idx=np.minimum(np.searchsorted(cdf,PROBS.astype(np.longdouble)-CDF_TIE_TOL,side='left'),len(y)-1)
    return y[idx]

def profile(c,w,y,g,uid,k):
    take=np.asarray(g)==2
    c,w,y,uid=(np.asarray(x)[take] for x in (c,w,y,uid))
    obs=np.zeros(k,int);ess=np.zeros(k,float)
    n=np.bincount(c.astype(int),minlength=k)
    qs=np.full((k,5),np.nan)
    if len(c):
        order=np.lexsort((y,c));c,w,y,uid=(x[order] for x in (c,w,y,uid))
        starts=np.r_[0,np.flatnonzero(np.diff(c))+1,len(c)]
        for l,r in zip(starts[:-1],starts[1:]):
            if r-l<20:continue
            j=int(c[l])
            _,inv=np.unique(uid[l:r],return_inverse=True)
            ow=np.bincount(inv,weights=w[l:r])
            obs[j]=len(ow)
            ess[j]=ow.sum()**2/(ow@ow)
            if obs[j]>=10 and ess[j]>=10-TOL:
                qs[j]=quantiles_sorted(y[l:r],w[l:r])
    return dict(n=n,obs=obs,ess=ess,q=qs)

def support(p,depth):
    n,o,e=depth
    return (p['n']>=n)&(p['obs']>=o)&(p['ess']>=e-TOL)&np.isfinite(p['q']).all(1)

def moments(p,mask):
    mass=p['mass'][mask]; high=mass[:,2]
    u=p['first'][mask,2]/high
    v=np.maximum(p['second'][mask,2]/high-u*u,0)
    return high/mass.sum(1),u,v

def summarize(a,b,m,profiles,strict):
    m=np.asarray(m,float);strict=np.asarray(strict,bool)
    full=float(m.sum());base=float(m[strict].sum())
    if full<=0:raise ValueError('empty climate support')
    out={}
    for name,depth in DEPTHS.items():
        keep=strict.copy()
        for arm in profiles:keep &= support(arm['high_tail'],depth)
        mass=float(m[keep].sum())
        r=dict(status='descriptive' if mass>0 else 'no_quantile_support',
               common_mass=mass,support_fraction=mass/full,
               strict_support_fraction=mass/base if base>0 else 0.,
               eligible_cells=int(keep.sum()))
        if mass>0:
            w=m[keep]/mass
            aq=w@a['high_tail']['q'][keep];bq=w@b['high_tail']['q'][keep]
            r.update(reference_quantiles=aq.tolist(),target_quantiles=bq.tolist(),
                     delta_quantiles=(bq-aq).tolist())
            for label,i,j in [('lower_width',2,0),('upper_width',4,2),('iqr',3,1)]:
                r['reference_'+label]=float(aq[i]-aq[j]);r['target_'+label]=float(bq[i]-bq[j])
                r['delta_'+label]=r['target_'+label]-r['reference_'+label]
            p,u,v=moments(a,keep);q,x,z=moments(b,keep)
            for label,aa,bb in [('high_fraction',p,q),('high_mean',u,x),('high_variance',v,z)]:
                r['reference_'+label]=float(w@aa);r['target_'+label]=float(w@bb)
                r['delta_'+label]=float(w@(bb-aa))
            r['high_conditional_variance_contribution']=float(w@((p+q)/2*(z-v)))
        out[name]=r
    validate(out,full,base)
    return out

def validate(d,full,base):
    if not isinstance(d,dict) or set(d)!=set(DEPTHS):raise ValueError('quantile gates')
    for r in d.values():
        if r['status']=='no_quantile_support':
            if set(r)!=BASE or any(r[k]!=0 for k in BASE-{'status'}):raise ValueError('unsupported quantile schema')
            continue
        if r['status']!='descriptive' or set(r)!=BASE|VECTORS|SCALARS:raise ValueError('quantile schema')
        if not 0<r['common_mass']<=base+TOL or r['eligible_cells']<1:raise ValueError('quantile support')
        close(r['support_fraction'],r['common_mass']/full)
        close(r['strict_support_fraction'],r['common_mass']/base)
        aa,bb,dd=(np.asarray(r[k],float) for k in ('reference_quantiles','target_quantiles','delta_quantiles'))
        if any(x.shape!=(5,) or not np.isfinite(x).all() for x in (aa,bb,dd)):raise ValueError('quantile vector')
        if np.min(np.diff(aa))<-TOL or np.min(np.diff(bb))<-TOL:raise ValueError('nonmonotone quantiles')
        close(dd,bb-aa)
        for label,i,j in [('lower_width',2,0),('upper_width',4,2),('iqr',3,1)]:
            close(r['reference_'+label],aa[i]-aa[j]);close(r['target_'+label],bb[i]-bb[j])
        for label in ('lower_width','upper_width','iqr','high_fraction','high_mean','high_variance'):
            close(r['delta_'+label],r['target_'+label]-r['reference_'+label])
        for arm in ('reference','target'):
            if not 0<=r[arm+'_high_fraction']<=1+TOL or r[arm+'_high_variance']<-TOL:raise ValueError('invalid high moment')
        if not np.isfinite([r[k] for k in SCALARS]).all():raise ValueError('nonfinite summary')
    if d['deep']['common_mass']>d['moderate']['common_mass']+TOL or d['deep']['eligible_cells']>d['moderate']['eligible_cells']:
        raise ValueError('nested quantile support')

def self_test():
    rng=np.random.default_rng(321)
    for _ in range(100):
        y=np.sort(rng.normal(size=120));w=rng.uniform(.5,1.5,len(y))
        q=quantiles_sorted(y,w)
        close(quantiles_sorted(y+2,w),q+2)
        close(quantiles_sorted(y*2,w),q*2)
        close(quantiles_sorted(y,w*10),q)
        close(quantiles_sorted(np.repeat(y,2),np.repeat(w/2,2)),q)
        ids=np.arange(len(y)).astype(str)
        a=profile(np.zeros(len(y),int),w,y,np.full(len(y),2),ids,1)
        assert support(a,DEPTHS['deep'])[0]
        b=profile(np.zeros(len(y),int),w,y,np.full(len(y),2),np.repeat('one',len(y)),1)
        assert not support(b,DEPTHS['moderate'])[0]
        c=profile(np.zeros(len(y),int),w,y,np.full(len(y),1),ids,1)
        assert not support(c,DEPTHS['moderate'])[0]
    # Exact integer-mass oracle includes ties, not just random continuous weights.
    num=np.array([10,25,50,75,90])
    for n in (20,40,80,120,1000,10000,161089):
        y=np.arange(n,dtype=float);expected=y[(num*n+99)//100-1]
        for scale in (1.,1e-12,1e-6,.03,1/3,17.7,1e6,1e12):
            np.testing.assert_array_equal(quantiles_sorted(y,np.full(n,scale)),expected)
    for _ in range(300):
        n=int(rng.integers(20,300));w=rng.integers(1,11,n);y=np.sort(rng.normal(size=n))
        cum=np.cumsum(w);expected=y[np.searchsorted(100*cum,num*cum[-1])]
        for scale in (1.,1/7,1e-9,1e9):
            np.testing.assert_array_equal(quantiles_sorted(y,w*scale),expected)
        np.testing.assert_array_equal(quantiles_sorted(np.repeat(y,2),np.repeat(w/2,2)),expected)
    # A genuinely smaller CDF, outside floating-point tie tolerance, must not
    # be rounded up to the threshold.
    y=np.array([0.,1.]);w=np.array([.1-1e-9,.9+1e-9])
    assert quantiles_sorted(y,w)[0]==1.
    print('PASS original 100 randomized checks plus integer-mass boundary oracle, rescaling and replication')

def strip(d):
    for case in d['results']:
        for r in case['summaries']:
            if r['status']=='descriptive':
                z=r['chroma_variance'];q=z.pop('high_quantiles')
                validate(q,z['all_climate_support']['common_mass'],z['strict']['common_mass'])
            elif 'chroma_variance' in r:raise ValueError('unsupported summary')
    return d

def verify(oldzip,newpath):
    with zipfile.ZipFile(oldzip) as z:
        if z.testzip() is not None:raise ValueError('prior archive CRC')
        old=json.loads(z.read('jtnm_direct.json'))
    new=json.loads(Path(newpath).read_text());strip(new)
    def cmp(a,b):
        if isinstance(a,dict):
            if set(a)!=set(b):raise ValueError('prior keys')
            for k in a:cmp(a[k],b[k])
        elif isinstance(a,list):
            if len(a)!=len(b):raise ValueError('prior length')
            for x,y in zip(a,b):cmp(x,y)
        elif isinstance(a,(int,float)) and not isinstance(a,bool):close(a,b)
        elif a!=b:raise ValueError('prior value')
    for k in old:
        if k!='original_receipt_sha256':cmp(old[k],new[k])
    print('PASS exact previous pairwise aggregate replay')

if __name__=='__main__':
    if len(sys.argv)==1:self_test()
    elif len(sys.argv)==3:verify(sys.argv[1],sys.argv[2])
    else:raise ValueError('usage: module [prior_zip new_json]')
