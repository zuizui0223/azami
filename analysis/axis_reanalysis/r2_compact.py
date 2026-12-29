"""Drop-in projection for the archived 1-degree R2 design."""
import numpy as np
from analysis.v5 import part1_v143_v18_regional_covariance as M

def projection(taxa, *, draws=None, draw_seed=20261109):
    h=M.h
    rng=np.random.default_rng(draw_seed)
    n=np.array([len(t['x']) for t in taxa])
    starts=n.cumsum()-n
    x=np.vstack([t['x'] for t in taxa])
    y=np.vstack([t['y'] for t in taxa])
    sector=np.array([t['sector'] for t in taxa])
    i,j=np.where(np.triu(sector[:,None]!=sector,1))
    kinds=np.sort(np.stack([sector[i],sector[j]],axis=1),axis=1)
    w=np.zeros_like(x,dtype=float)
    counts=[]
    used=np.zeros(len(n),bool)
    m=h.RAREFIED_CELLS
    for _ in range(24):
        ix=starts[:,None]+np.array([rng.choice(k,m,replace=False) for k in n])
        z=x[ix]
        hit=np.linalg.norm(z[i,:,None,:]-z[j,None,:,:],axis=-1)<=M.THRESH
        ok=((hit.sum((1,2))>=h.MIN_ANALOG_CELL_PAIRS)
            &(hit.any(1).sum(1)>=h.MIN_DISTINCT_CELLS_PER_SIDE)
            &(hit.any(2).sum(1)>=h.MIN_DISTINCT_CELLS_PER_SIDE))
        if ok.sum()<h.MIN_ELIGIBLE_TAXON_PAIRS or len(np.unique(kinds[ok],axis=0))<h.MIN_SECTOR_PAIR_TYPES:
            continue
        degree=np.bincount(np.r_[i[ok],j[ok]],minlength=len(n))
        if draws is not None:
            draws.append((ix-starts[:,None],degree/(m*int(ok.sum()))))
        counts.append(int(ok.sum()))
        used|=degree>0
        # Cells are unique within a draw. Common factors m and number of
        # successful draws cancel from both sides of the normal equations.
        w[ix]+=(z-z.mean(1,keepdims=True))*(degree[:,None,None]/counts[-1])
    if len(counts)<h.MIN_SUCCESSFUL_DRAWS:
        raise ValueError('Insufficient climate overlap')
    gram=w.T@x
    if np.linalg.cond(gram)>=1e8:
        raise ValueError('Ill-conditioned climate design')
    L=np.linalg.solve((gram+gram.T)/2,w.T)
    return L@y,np.split(L,starts[1:],axis=1),dict(qualified_draws=len(counts),
        mean_pairs_per_draw=float(np.mean(counts)),represented_taxa=int(used.sum()))
