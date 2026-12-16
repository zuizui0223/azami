"""Exploratory decomposition of introduced rarity. No record-level exports."""
import numpy as np
from scipy.stats import rankdata
from itertools import product

AX=['angle','chroma','outline']
PAIR=['angle_chroma','angle_outline','chroma_outline']

def signs(n):
    if n<=16:return np.array(list(product((-1,1),repeat=n)),float)
    return np.vstack([np.ones(n),np.random.default_rng(170312).choice([-1,1],size=(99999,n))])

def score(A,F):
    # Squared length of the vector of pooled contrasts, invariant to a common sign.
    A=np.asarray(A).reshape(F.shape[1],-1)
    v=np.sum(A,axis=0)
    null=np.sum((F@A)**2,axis=1)
    return np.mean(null>=v@v-1e-12)

def adjust(rows):
    h=0.
    for j,r in enumerate(sorted(rows,key=lambda z:z['p'])):
        h=min(1,max(h,(len(rows)-j)*r['p']))
        r['holm']=h

def association(sp,cl,joint,marg,g,out):
    # Original ranks vs product of the three univariate native KDEs.
    total=marg.sum(1)
    raw=np.column_stack([joint,total,joint-total,marg])
    R=rankdata(np.column_stack([cl,raw]),axis=0)/len(cl)
    parts=[]
    for k in np.unique(g):
        ix=g==k
        if ix.sum()<3: continue
        z=R[ix]-R[ix].mean(0)
        if not np.all(z[:,:2].std(0)>0):continue
        a=z[:,0]
        parts.append((a@a,(z[:,1:]**2).sum(0),a@z[:,1:],a@raw[ix],ix.sum()))
    x,y,c,d,n=map(np.asarray,zip(*parts))
    norms=np.sqrt(x.sum()*y.sum(0))
    rr=c/norms
    F=signs(len(n))
    def emit(key,val,kind):
        row=dict(species=sp,term=key,scale=kind,estimate=val.sum(),blocks=len(n),cells=n.sum(),
                 p=score(val,F))
        out.setdefault('rarity',[]).append(row)
    for j,key in enumerate(['joint','independent','dependence']+AX):
        emit(key,rr[:,j],'rho')
        emit(key,d[:,j]/x.sum(),'log_slope')
    emit('joint_minus_independent',rr[:,0]-rr[:,1],'rank_difference')
    np.testing.assert_allclose(d[:,0],d[:,1]+d[:,2],atol=1e-9)
    return rr.sum(0)

def metrics(Y):
    V=np.cov(Y.T)
    a=np.triu_indices(3,1)
    return np.r_[Y.mean(0),V.trace(),V.diagonal(),V[a],np.corrcoef(Y.T)[a]]

def structure(sp,cl,Y,g,out,minimum=6,equal=False):
    parts=[]
    for k in np.unique(g):
        ids=np.where(g==k)[0]
        if len(ids)<minimum: continue
        ids=ids[np.argsort(cl[ids],kind='stable')]
        m=len(ids)//2
        if cl[ids[m-1]]>=cl[ids[-m]]:continue
        L,H=Y[ids[:m]],Y[ids[-m:]]
        A,B=metrics(L),metrics(H)
        if not np.isfinite([A,B]).all(): continue
        parts.append((m,A,B))
    m,L,H=map(np.asarray,zip(*parts))
    assert len(m)>=5
    w=np.ones(len(m)) if equal else m
    w=w/w.sum()
    F=signs(len(m))
    dif=(H-L)*w[:,None]
    spec='equal' if equal else 'min'+str(minimum)
    for key,b,e in [('mean',0,3),('trace',3,4),('variance',4,7),('covariance',7,10),('correlation',10,13)]:
        out.setdefault('families',[]).append(dict(species=sp,spec=spec,term=key,blocks=len(m),cells=2*m.sum(),p=score(dif[:,b:e],F)))
    names=['mean_'+s for s in AX]+['trace']+['var_'+s for s in AX]+['cov_'+s for s in PAIR]+['cor_'+s for s in PAIR]
    for j,key in enumerate(names):
        delta=dif[:,j].sum()
        loo=(delta-dif[:,j])/(1-w)
        out.setdefault('components',[]).append(dict(species=sp,spec=spec,term=key,low=w@L[:,j],high=w@H[:,j],delta=delta,
            positive=int((H[:,j]>L[:,j]).sum()),blocks=len(m),cells=2*m.sum(),loo_min=loo.min(),loo_max=loo.max(),p=score(dif[:,j],F)))

def run(sp,y,yy,g,splits,scores,out):
    from analysis.v5.r3_bridge import density
    marg=np.zeros_like(yy,dtype=float)
    for tr,_ in splits:
        ref=y[tr]
        mu=ref.mean(0);sd=ref.std(0)
        for j in range(3):
            marg[:,j]-=density(((ref-mu)/sd)[:,[j]],((yy-mu)/sd)[:,[j]])[0]/len(splits)
    r=association(sp,*scores,marg,g,out)
    np.testing.assert_allclose(r[0],{'Cirsium arvense':.061582,'Cirsium vulgare':.151288}[sp],atol=6e-7,rtol=0)
    for minimum,equal in [(6,False),(12,False),(6,True)]:
        structure(sp,scores[0],yy,g,out,minimum,equal)

def finish(out):
    for spec in ('min6','min12','equal'):
        for k in ('families','components'):
            adjust([r for r in out[k] if r['spec']==spec])
    adjust(out['rarity'])

if __name__=='__main__':
    rng=np.random.default_rng(41)
    g=np.repeat(np.arange(12),40)
    x=np.tile(np.arange(40),12)
    Y=rng.normal(size=(480,3))
    Y[x>=20,0]+=4
    Y[x>=20,1]*=3
    Y[x>=20,2]=Y[x>=20,1]+Y[x>=20,2]*.05
    out={}
    structure('synthetic',x,Y,g,out)
    assert all(r['p']<.01 for r in out['families'])
    a=association('synthetic',x,Y.sum(1),Y,g,out)
    assert np.isclose(a[0],a[1])
    print('Synthetic tests passed')
