"""Conditional block inference. No cell or block IDs exported."""
import numpy as np
from scipy.stats import rankdata

def moments(a,b,g,keys):
    r=rankdata(np.column_stack((a,b)),axis=0)/len(a)
    M=np.zeros((len(keys),4))
    for j,k in enumerate(keys):
        v=r[g==k]
        if len(v)<3: continue
        u,w=(v-v.mean(0)).T
        if u@u>0 and w@w>0: M[j]=[u@w,u@u,w@w,len(v)]
    return M

def rho(z):
    return z[...,0]/np.sqrt(z[...,1]*z[...,2])

def contrast(N,I):
    # Each draw uses the same reference for both ranges. Cohort ranks fixed.
    # One random weight per geographic block across both ranges and all draws.
    active=(N[:,:,3]+I[:,:,3]).sum(0)>0
    N,I=N[:,active,:],I[:,active,:]
    if min((N[:,:,3].sum(0)>0).sum(),(I[:,:,3].sum(0)>0).sum())<8:
        raise ValueError('insufficient geographic replication')
    def stat(W,M):
        return rho((W@M.transpose(1,0,2).reshape(M.shape[1],-1)).reshape(len(W),len(M),4)).mean(1)
    n,i=rho(N.sum(1)),rho(I.sum(1))
    assert np.isfinite(n+i).all()
    d=(i-n).mean()
    rng=np.random.default_rng(121703)
    W=rng.exponential(size=(9999,N.shape[1]))
    boot=stat(W,I)-stat(W,N)
    lo,hi=np.quantile(boot,[.025,.975])
    return dict(rho_native=n.mean(),rho_introduced=i.mean(),delta=d,
        conditional_lo=lo,conditional_hi=hi,
        native_blocks=int((N[:,:,3].sum(0)>0).sum()),introduced_blocks=int((I[:,:,3].sum(0)>0).sum()),
        native_min_blocks_per_draw=int((N[:,:,3]>0).sum(1).min()),
        positive_draws=int((i>n).sum()),draws=len(n),
        p=(1+np.sum(abs(boot-d)>=abs(d)-1e-12))/10000)

def direction(x,y,g):
    # Frisch-Waugh-Lovell partial slope and null-imposed cluster score signs
    keep=np.array([(g==k).sum()>=3 for k in g])
    g=g[keep]
    z=np.column_stack((x,y))[keep].astype(float)
    z=(z-z.mean(0))/z.std(0)
    keys=np.unique(g)
    for k in keys:z[g==k]-=z[g==k].mean(0)
    assert len(keys)>=8 and np.linalg.matrix_rank(z[:,:5])==5
    rng=np.random.default_rng(121704)
    flips=rng.choice([-1,1],size=(49999,len(keys)))
    rows=[]
    for j,t,s,label in [(2,5,1,'BIO12_angle'),(4,5,-1,'RSDS_angle'),(3,6,1,'BIO15_chroma')]:
        C=np.delete(z[:,:5],j,axis=1)
        V=z[:,[j,t]]
        a,b=(V-C@np.linalg.lstsq(C,V,rcond=None)[0]).T
        scores=np.array([a[g==k]@b[g==k] for k in keys])
        p=(1+np.sum(abs(flips@scores)>=abs(scores.sum())-1e-12))/50000
        rows.append(dict(term=label,expected=s,beta=a@b/(a@a),aligned=bool(s*(a@b)>0),
                         cells=len(g),blocks=len(keys),p=p))
    return rows

def run(sp,n,i,x,y,xx,yy,splits,evaluations,out):
    gn=n.block.to_numpy()
    gi=i.block.to_numpy()
    keys=np.union1d(gn,gi)
    mats=[]
    for group,g in [('heldout_native',gn),('introduced',gi)]:
        e=evaluations[group]
        mats.append(np.stack([moments(e['climate'][j]['rarity'],e['trait'][j]['rarity'],
                     g[cal] if group=='heldout_native' else g,keys) for j,(_,cal) in enumerate(splits)]))
    result=contrast(*mats)
    e=evaluations['introduced']
    a,b=[np.mean([v['rarity'] for v in e[k]],axis=0) for k in ('climate','trait')]
    orig=rho(moments(a,b,gi,keys).sum(0))
    np.testing.assert_allclose(orig,{'Cirsium arvense':.061582,'Cirsium vulgare':.151288}[sp],atol=6e-7,rtol=0)
    out.setdefault('range_delta',[]).append(dict(species=sp,original_rho=orig,**result))
    for r in direction(xx,yy,gi):
        out.setdefault('part1_direction',[]).append(dict(species=sp,**r))

def adjust(out):
    for k,count in [('range_delta',2),('part1_direction',6)]:
        assert len(out[k])==count
        p=0.0
        for j,row in enumerate(sorted(out[k],key=lambda r:r["p"])):
            p=min(1,max(p,(count-j)*row["p"]))
            row['holm']=p

if __name__=='__main__':
    rng=np.random.default_rng(1)
    g=np.repeat(np.arange(14),15)
    x=rng.normal(size=(len(g),5))
    y=np.c_[x[:,2]-x[:,4],x[:,3],x[:,0]]+rng.normal(size=(len(g),3))*.5
    rows=direction(x,y,g)
    assert all(r['aligned'] and r['p']<.01 for r in rows)
    A=np.stack([moments(x[:,0],x[:,j],g,np.unique(g)) for j in [1,2,3,4]])
    B=np.stack([moments(x[:,0],x[:,0],g,np.unique(g))]*4)
    assert contrast(A,A)['delta']==0 and contrast(A,B)['conditional_lo']>.5
    print('Synthetic checks passed')
