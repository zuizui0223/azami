"""Spatial partition and fixed-radius overlap for the matched WorldClim sample."""
import numpy as np
from scipy.stats import qmc, chi2


def volume(c):
    return np.sqrt(np.maximum(0., np.linalg.det(c)))


def distance2(a, center, cov):
    d = a-center
    return ((d @ np.linalg.inv(cov))*d).sum(1)


def inside_fraction(m, c, target_m, target_c, radius):
    # Uniform volume in a ball, then affine transformation.
    u, v, w = qmc.Sobol(3, scramble=True, seed=330).random_base2(17).T
    z = 2*v-1
    h = np.sqrt(1-z*z)
    ball = np.column_stack((h*np.cos(2*np.pi*u),h*np.sin(2*np.pi*u),z))*w[:,None]**(1/3)
    x = m+np.sqrt(radius)*ball @ np.linalg.cholesky(c).T
    return np.mean(distance2(x,target_m,target_c)<=radius)


def components(y, w, g):
    _, j = np.unique(g,return_inverse=True)
    p = np.bincount(j,weights=w)
    mu = np.zeros((len(p),3))
    np.add.at(mu,j,y*w[:,None])
    mu /= p[:,None]
    r = y-mu[j]
    within = (r.T*w)@r
    m = w@y
    between = ((mu-m).T*p)@(mu-m)
    total = ((y-m).T*w)@(y-m)
    np.testing.assert_allclose(within+between,total,atol=1e-9)
    # Finite-weight correction conditional on non-singleton cells.
    f = 1-np.bincount(j,weights=w*w)/p**2
    keep = f>1e-9
    coverage = p[keep].sum()
    k = keep[j]
    corrected = (r[k].T*(w[k]/f[j[k]]))@r[k]/coverage
    return m,total,within,corrected,coverage,len(p)


def partition(cells, weights, y, grid, observer, reference, rain, temp, design):
    rows=[]
    for sp,base in [('CA',0),('CV',2)]:
        for mode in ['record','observer','grid']:
            pair=[]
            for arm in (base,base+1):
                ix = np.concatenate([c[arm] for c in cells])
                parts=[]
                for c,mass in zip(cells,weights):
                    q=c[arm]
                    if mode=='record':
                        v=np.ones(len(q))
                    else:
                        key=observer if mode=='observer' else grid
                        _,j,n=np.unique(key[q],return_inverse=True,return_counts=True)
                        v=1./n[j]
                    parts.append(mass*v/v.sum())
                pair.append((y[ix],np.concatenate(parts),grid[ix]))
            for size in [5,10,20]:
                step=size//5
                a,b=[components(t,w,(g//100//step)*100+g%100//step) for t,w,g in pair]
                ratio=volume(b[1])/volume(a[1])
                wr=volume(b[2])/volume(a[2])
                total=100*(ratio-1)
                np.testing.assert_allclose(total,reference[sp+'_'+mode],atol=1e-7)
                row=dict(design=design,temperature=temp,rain=rain,species=sp,mode=mode,degrees=size,
                         total_pct=total,within_pct=100*(wr-1),
                         corrected_pct=100*(volume(b[3])/volume(a[3])-1),
                         between_multiplier=ratio/wr)
                for arm,z in [('native',a),('NA',b)]:
                    row.update({arm+'_coverage':z[4],arm+'_cells':z[5],
                                arm+'_between_trace':np.trace(z[1]-z[2])/np.trace(z[1])})
                if size==5:
                    r=chi2.ppf(.95,3)
                    i=inside_fraction(*a[:2],*b[:2],r)
                    j=inside_fraction(*b[:2],*a[:2],r)
                    assert abs(i-j*ratio)<.015
                    share=min(1.,ratio,(i+j*ratio)/2)
                    row.update(jaccard=share/(1+ratio-share),NA_unique=1-share/ratio,
                               native_unique=1-share)
                    x,w,_=pair[0]
                    d=distance2(x,*a[:2])
                    order=np.argsort(d)
                    cut=d[order[np.searchsorted(np.cumsum(w[order]),.95)]]
                    t,v,_=pair[1]
                    row.update(native_outside=w@(d>cut),NA_outside=v@(distance2(t,*a[:2])>cut))
                rows.append(row)
    return rows
