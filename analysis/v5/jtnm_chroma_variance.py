"""Aggregate-only chroma variance attribution on the frozen JTNM climate support."""
import json
import sys
import zipfile
from pathlib import Path
import numpy as np
try:
    from . import jtnm_chroma_pairwise as P
    from . import jtnm_high_chroma_quantiles as Q
except ImportError:
    import jtnm_chroma_pairwise as P
    import jtnm_high_chroma_quantiles as Q

ATOL=1e-8

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=ATOL)

def profile(c,w,y,lab,uid,k):
    c=np.asarray(c,int); w=np.asarray(w,float); y=np.asarray(y,float)[:,0]
    g=np.asarray(lab,int)[:,0]; uid=np.asarray(uid,str)
    keep=w>0; c,w,y,g,uid=(x[keep] for x in (c,w,y,g,uid))
    w=w/w.sum(); j=c*3+g
    def bc(v=None): return np.bincount(j,weights=v,minlength=k*3).reshape(k,3)
    pairs=np.unique(np.column_stack((j.astype(str),uid)),axis=0)
    o=np.bincount(pairs[:,0].astype(int),minlength=k*3).reshape(k,3)
    return dict(mass=bc(w),n=bc(),o=o,first=bc(w*y),second=bc(w*y*y),
                high_tail=Q.profile(c,w,y,g,uid,k))

def fields(p,keep):
    a=p['mass'][keep]; total=a.sum(1,keepdims=True)
    q=a/total
    mu=np.divide(p['first'][keep],a,out=np.zeros_like(a),where=a>0)
    sec=np.divide(p['second'][keep],a,out=np.zeros_like(a),where=a>0)
    v=sec-mu**2
    if np.min(v)<-ATOL: raise ValueError('negative state variance')
    return q,mu,np.maximum(v,0)

def W(p,v): return np.sum(p*v,axis=1)
def B(p,mu): return np.sum(p*(mu-np.sum(p*mu,axis=1,keepdims=True))**2,axis=1)

def summarize(a,b,m,gate_profiles,expected_a,expected_b):
    m=np.asarray(m,float); keep=m>0
    if not keep.any(): raise ValueError('empty climate support')
    def exact(keep):
        w=m[keep]/m[keep].sum(); p,u,v=fields(a,keep); q,x,z=fields(b,keep)
        wa,wb,ba,bb=W(p,v),W(q,z),B(p,u),B(q,x)
        out=dict(common_mass=float(m[keep].sum()),support_fraction=float(m[keep].sum()/m.sum()),
                 eligible_cells=int(keep.sum()),reference_within_state=float(w@wa),target_within_state=float(w@wb),
                 reference_between_state=float(w@ba),target_between_state=float(w@bb),
                 delta_within_state=float(w@(wb-wa)),delta_between_state=float(w@(bb-ba)),
                 reference_total=float(w@(wa+ba)),target_total=float(w@(wb+bb)),
                 delta_total=float(w@(wb+bb-wa-ba)),reference_state_mass=(w@p).tolist(),target_state_mass=(w@q).tolist())
        close(out['delta_total'],out['delta_within_state']+out['delta_between_state'])
        return out,(w,p,u,v,q,x,z)
    full,_=exact(keep)
    close(full['reference_total'],expected_a);close(full['target_total'],expected_b)
    out={'all_climate_support':full}
    strict_gate=keep.copy()
    for tag,n,o in [('positive',1,1),('strict',5,3)]:
        gate=keep.copy()
        for arm in gate_profiles:
            gate &= ((arm['n']>=n)&(arm['o']>=o)&(arm['mass']>0)).all(1)
        if tag=='strict':strict_gate=gate.copy()
        if not gate.any():
            out[tag]=dict(status='no_state_support',common_mass=0.,support_fraction=0.,eligible_cells=0)
            continue
        r,(w,p,u,v,q,x,z)=exact(gate)
        fw=.5*w@(W(q,v)-W(p,v)+W(q,z)-W(p,z))
        mw=.5*w@(W(p,z)-W(p,v)+W(q,z)-W(q,v))
        fb=.5*w@(B(q,u)-B(p,u)+B(q,x)-B(p,x))
        mb=.5*w@(B(p,x)-B(p,u)+B(q,x)-B(q,u))
        r.update(status='descriptive',frequency_within=float(fw),frequency_between=float(fb),
                 conditional_variance=float(mw),conditional_mean=float(mb),frequency_total=float(fw+fb),
                 conditional_moment_total=float(mw+mb))
        close(fw+mw,r['delta_within_state']);close(fb+mb,r['delta_between_state'])
        close(fw+fb+mw+mb,r['delta_total'])
        r['pairwise']=P.detail(w,p,u,v,q,x,z)
        P.validate(r)
        out[tag]=r
    out['high_quantiles']=Q.summarize(a,b,m,gate_profiles,strict_gate)
    return out

def self_test():
    rng=np.random.default_rng(1364)
    for _ in range(100):
        k=4; c=np.repeat(np.arange(k),30);g=np.tile(np.repeat(np.arange(3),10),k)
        y=np.column_stack((g*3+rng.normal(0,.3,len(g)),g,g)); lab=np.column_stack((g,g,g)); uid=np.arange(len(g)).astype(str)
        a=profile(c,np.ones(len(c)),y,lab,uid,k)
        b=profile(c,np.choose(g,[1.,2.,5.]),y,lab,uid,k)
        m=np.ones(k)/k
        def total(a):
            p,u,v=fields(a,m>0);return m@(W(p,v)+B(p,u))
        r=summarize(a,b,m,[a,b],total(a),total(b)); close(r['strict']['conditional_moment_total'],0)
        close(r['strict']['frequency_total'],r['strict']['delta_total'])
        y2=y.copy();y2[:,0]=g*4+(y[:,0]-g*3)*2
        b=profile(c,np.ones(len(c)),y2,lab,uid,k)
        r=summarize(a,b,m,[a,b],total(a),total(b));close(r['strict']['frequency_total'],0)
        w=np.ones(len(c));w[(c==0)&(g==0)]=0
        u2=uid.copy();u2[(c==1)&(g==0)]='one'
        b=profile(c,w,y,lab,u2,k)
        r=summarize(a,b,m,[a,b],total(a),total(b));close(r['positive']['support_fraction'],.75);close(r['strict']['support_fraction'],.5)
        r=summarize(a,a,m,[a,b],total(a),total(a));close(r['strict']['delta_total'],0);close(r['strict']['support_fraction'],.5)
    print('PASS 100 randomized frequency-only, moment-only, missing-state and shared-gate cases')

def verify_replay(old_zip,new_path):
    with zipfile.ZipFile(old_zip) as z:
        if z.testzip() is not None:raise ValueError('old artifact CRC')
        old=json.loads(z.read('jtnm_direct.json'))
    new=json.loads(Path(new_path).read_text())
    def compare(x,y):
        if isinstance(x,dict):
            if set(x)!=set(y): raise ValueError('replay keys')
            for k in x:compare(x[k],y[k])
        elif isinstance(x,list):
            if len(x)!=len(y):raise ValueError('replay length')
            for a,b in zip(x,y):compare(a,b)
        elif isinstance(x,(float,int)) and not isinstance(x,bool):close(x,y)
        elif x!=y:raise ValueError('replay value')
    def cases(d):return {json.dumps(a['case'],sort_keys=True):a['summaries'] for a in d['results']}
    a,b=cases(old),cases(new)
    if a.keys()!=b.keys():raise ValueError('replay case roster')
    for key in old.keys()-{'results','original_receipt_sha256'}:compare(old[key],new[key])
    n=0
    for k in a:
        if len(a[k])!=len(b[k]):raise ValueError('replay row count')
        for x,y in zip(a[k],b[k]):
            z=y.get('chroma_variance')
            if x['status']=='descriptive':
                if not z:raise ValueError('missing new decomposition')
                f=z['all_climate_support'];close(f['reference_total'],x['reference_within'][0][0]);close(f['target_total'],x['target_within'][0][0]);n+=1
            compare(x,{j:v for j,v in y.items() if j!='chroma_variance'})
    print({'replayed_cases':len(a),'decomposed_rows':n})

if __name__=='__main__':
    if len(sys.argv)==3:verify_replay(sys.argv[1],sys.argv[2])
    elif len(sys.argv)==1:self_test()
    else:raise ValueError('usage: module [prior_zip new_json]')
