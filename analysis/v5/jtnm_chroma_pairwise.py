"""Exact state/pairwise attribution of the already frozen chroma variance decomposition."""
import json
import sys
import zipfile
from pathlib import Path
import numpy as np

PAIRS=((0,1),(0,2),(1,2))
KEYS=('state_frequency_within','state_conditional_variance','pair_frequency_between',
      'pair_conditional_mean','state_reference_mean','state_target_mean',
      'state_reference_variance','state_target_variance','pair_reference_gap2','pair_target_gap2')
TOTAL_KEYS=('frequency_within','conditional_variance','frequency_between','conditional_mean')

def close(a,b):
    np.testing.assert_allclose(a,b,atol=1e-8,rtol=0)

def detail(w,p,u,v,q,x,z):
    i,j=np.asarray(PAIRS).T
    a,b=p[:,i]*p[:,j],q[:,i]*q[:,j]
    d,e=(u[:,i]-u[:,j])**2,(x[:,i]-x[:,j])**2
    vectors=(w@((q-p)*(v+z)/2),w@((p+q)*(z-v)/2),
             w@((b-a)*(d+e)/2),w@((a+b)*(e-d)/2),
             w@u,w@x,w@v,w@z,w@d,w@e)
    return {k:val.tolist() for k,val in zip(KEYS,vectors)}

def validate(r):
    d=r['pairwise']
    if set(d)!=set(KEYS):raise ValueError('invalid pairwise schema')
    for k,v in d.items():
        a=np.asarray(v,float)
        if a.shape!=(3,) or not np.isfinite(a).all():raise ValueError('invalid pairwise vector')
        if ('variance' in k and k.startswith('state_reference')) or k in ('state_target_variance','pair_reference_gap2','pair_target_gap2'):
            if (a<-1e-8).any():raise ValueError('negative variance or squared gap')
    for k,t in zip(KEYS[:4],TOTAL_KEYS):close(sum(d[k]),r[t])
    close(sum(sum(d[k]) for k in KEYS[:4]),r['delta_total'])

def self_test():
    rng=np.random.default_rng(318)
    for _ in range(200):
        k=17;w=rng.dirichlet(np.ones(k));p=rng.dirichlet(np.ones(3),k);q=rng.dirichlet(np.ones(3),k)
        u=np.sort(rng.normal(size=(k,3)),axis=1);x=np.sort(rng.normal(size=(k,3)),axis=1)
        v=rng.uniform(0,1,(k,3));z=rng.uniform(0,1,(k,3))
        W=lambda p,v: np.sum(p*v,axis=1)
        B=lambda p,u: np.sum(p*(u-np.sum(p*u,axis=1,keepdims=True))**2,axis=1)
        r=dict(frequency_within=.5*w@(W(q,v)-W(p,v)+W(q,z)-W(p,z)),
               conditional_variance=.5*w@(W(p,z)-W(p,v)+W(q,z)-W(q,v)),
               frequency_between=.5*w@(B(q,u)-B(p,u)+B(q,x)-B(p,x)),
               conditional_mean=.5*w@(B(p,x)-B(p,u)+B(q,x)-B(q,u)),
               delta_total=w@(W(q,z)+B(q,x)-W(p,v)-B(p,u)))
        r['pairwise']=detail(w,p,u,v,q,x,z);validate(r)
        f=detail(w,p,u,v,q,u,v);close(f['state_conditional_variance'],0);close(f['pair_conditional_mean'],0)
        f=detail(w,p,u,v,p,x,z);close(f['state_frequency_within'],0);close(f['pair_frequency_between'],0)
        rev=detail(w,q,x,z,p,u,v)
        for name in KEYS[:4]:close(np.asarray(rev[name]),-np.asarray(r['pairwise'][name]))
    print('PASS 200 randomized pairwise closure, pure frequency/moment, reversal cases')

def verify(oldzip,newpath):
    with zipfile.ZipFile(oldzip) as z:
        if z.testzip() is not None:raise ValueError('prior archive CRC')
        old=json.loads(z.read('jtnm_direct.json'))
    new=json.loads(Path(newpath).read_text())
    def compare(a,b):
        if isinstance(a,dict):
            if set(a)!=set(b):raise ValueError('prior key mismatch')
            for k in a:compare(a[k],b[k])
        elif isinstance(a,list):
            if len(a)!=len(b):raise ValueError('prior list mismatch')
            for x,y in zip(a,b):compare(x,y)
        elif isinstance(a,(float,int)) and not isinstance(a,bool):close(a,b)
        elif a!=b:raise ValueError('prior value mismatch')
    n=0
    for c in new['results']:
        for r in c['summaries']:
            if r['status']=='descriptive':
                r['chroma_variance'].pop('high_quantiles',None)
                for tag in ('positive','strict'):
                    v=r['chroma_variance'][tag]
                    if v['status']=='descriptive':
                        validate(v);v.pop('pairwise');n+=1
                    elif 'pairwise' in v:raise ValueError('unsupported pairwise output')
    for key in old:
        if key!='original_receipt_sha256':compare(old[key],new[key])
    print({'prior_variance_replay':'PASS','pairwise_supported_rows':n})

if __name__=='__main__':
    if len(sys.argv)==1:self_test()
    elif len(sys.argv)==3:verify(sys.argv[1],sys.argv[2])
    else:raise ValueError('usage: module [prior_zip new_json]')
