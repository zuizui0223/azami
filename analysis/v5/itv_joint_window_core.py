"""Exact cropped adjoint of fixed deposited product KDE; source independent."""
import itertools
import numpy as np
from scipy.ndimage import gaussian_filter
STEP=.25; H=.5; RAD=8; PAD=RAD+1
INNER=np.arange(-8,9); GRID=np.arange(INNER[0]-PAD,INNER[-1]+PAD+1)
SHAPE=(len(GRID),)*3; CORE=(slice(PAD,PAD+len(INNER)),)*3
TOL=1e-8
CENTERS=tuple(itertools.product((-1.,0.,1.),repeat=3)); WIDTHS=(.25,.5,1.)

def close(a,b): np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

class WindowGrid:
    def __init__(self,t):
        t=np.asarray(t,float); assert t.ndim==2 and t.shape[1]==3 and np.isfinite(t).all()
        z=t/STEP; b=np.floor(z).astype(np.int64); f=z-b
        self.n=len(t); self.parts=[]
        for off in itertools.product((0,1),repeat=3):
            o=np.array(off); a=b+o-GRID[0]; valid=((a>=0)&(a<len(GRID))).all(1)
            ix=np.ravel_multi_index(np.clip(a,0,len(GRID)-1).T,SHAPE)
            w=np.prod(np.where(o,f,1-f),axis=1)*valid
            self.parts.append((ix,w))
    def mass(self,w):
        w=np.asarray(w,float); assert len(w)==self.n
        z=np.zeros(np.prod(SHAPE))
        for ix,f in self.parts:z+=np.bincount(ix,weights=f*w,minlength=z.size)
        return gaussian_filter(z.reshape(SHAPE),H/STEP,mode='constant',truncate=4.)[CORE].copy()
    def adjoint(self,field):
        field=np.asarray(field,float);assert field.shape==(len(INNER),)*3 and np.isfinite(field).all()
        x=np.zeros(SHAPE);x[CORE]=field
        v=gaussian_filter(x,H/STEP,mode='constant',truncate=4.).ravel()
        r=np.zeros(self.n)
        for ix,f in self.parts:r+=f*v[ix]
        return r

class Moments:
    def __init__(self,t,x,r1,r3,w):
        self.t=np.asarray(t,float);self.x=np.asarray(x,float);self.w=np.asarray(w,float)
        assert len(t)==len(x)==len(r1)==len(r3)==len(w)>0
        assert np.isfinite(t).all() and np.isfinite(x).all() and np.isfinite(w).all() and (w>=0).all();close(w.sum(),1.)
        _,self.g1=np.unique(r1,return_inverse=True);_,self.g3=np.unique(r3,return_inverse=True)
        for i in np.unique(self.g3):assert len(np.unique(self.g1[self.g3==i]))==1
        self.n1=int(self.g1.max()+1);self.n3=int(self.g3.max()+1)
        self.full=self.compute(w)
    def compute(self,w):
        mass=float(w.sum());assert mass>0;assert np.all(w>=-TOL)
        w=np.maximum(w,0)/mass
        tmu=w@self.t;tv=w@((self.t-tmu)**2)
        mu=w@self.x;xc=self.x-mu
        def means(g,n):
            p=np.bincount(g,weights=w,minlength=n)
            a=np.column_stack([np.bincount(g,weights=w*xc[:,i],minlength=n) for i in range(xc.shape[1])])
            return p,np.divide(a,p[:,None],out=np.zeros_like(a),where=p[:,None]>0)[g]
        p,u=means(self.g3,self.n3);q,v=means(self.g1,self.n1)
        parts=np.stack([w@((xc-u)**2),w@((u-v)**2),w@(v*v),w@(xc*xc)])
        close(parts[:3].sum(0),parts[3]);assert parts.min()>=-TOL
        return dict(mass=mass,ess=float(1/(w@w)),positive_records=int((w>0).sum()),regions=int((p>0).sum()),major_regions=int((q>0).sum()),region_ESS=float(1/(p@p)),trait_variance=tv,trait_mean=tmu,climate_mean=mu,climate_components=parts)


def full_smoothed_marginal(t,w):
    """Exact full marginal smoothed means/variance (deposition then finite Gaussian)."""
    z=t/STEP; f=z-np.floor(z); g=np.arange(-RAD,RAD+1)
    a=np.exp(-.5*(g/(H/STEP))**2);a/=a.sum()
    mu=w@t
    return w@((t-mu)**2)+STEP**2*(w@(f*(1-f))+float(a@(g*g)))


def cube_moments(p,mask):
    z=p*mask;mass=z.sum();assert mass>0
    z=z/mass;v=[]
    for j in range(3):
        a=z.sum(axis=tuple(k for k in range(3) if j!=k));x=INNER*STEP;mu=a@x;v.append(a@((x-mu)**2))
    return np.array(v)


def selftest():
    rng=np.random.default_rng(20261211);t=rng.normal(size=(80,3));t[:3]=[[-4,0,0],[4,0,0],[2.24,-2.2,1.1]];w=rng.random(len(t));w/=w.sum();a=WindowGrid(t)
    pos=t/STEP;b=np.floor(pos).astype(int);f=pos-b;off=np.arange(-RAD,RAD+1);g=np.exp(-.5*(off/(H/STEP))**2);g/=g.sum()
    def lookup(d):return np.where(abs(d)<=RAD,g[np.clip(d+RAD,0,2*RAD)],0.)
    k=[]
    for j in range(3):
        d=INNER[None,:]-b[:,j,None];k.append((1-f[:,j,None])*lookup(d)+f[:,j,None]*lookup(d-1))
    mass=np.einsum('n,ni,nj,nk->ijk',w,*k,optimize=True);close(a.mass(w),mass)
    field=rng.random((len(INNER),)*3);r=a.adjoint(field);direct=np.einsum('ni,nj,nk,ijk->n',*k,field,optimize=True);close(r,direct);close(w@r,np.sum(mass*field))
    x=rng.normal(size=(len(t),5));r3=np.arange(len(t))%8;r1=r3//2;mom=Moments(t,x,r1,r3,w);v=mom.compute(w*r)
    ww=w*r/(w@r);close(v['climate_components'][3],ww@((x-ww@x)**2));close(v['trait_variance'],ww@((t-ww@t)**2))
    # Geographic-only fixture: identical traits, climate variance only among regions.
    y=np.zeros((8,3));x=np.repeat(np.arange(4.),2)[:,None]*np.ones((1,5));r3=np.repeat(np.arange(4),2);r1=r3//2
    v=Moments(y,x,r1,r3,np.ones(8)/8).full;close(v['climate_components'][0],0.);close(v['climate_components'][1:3].sum(0),v['climate_components'][3]);close(v['trait_variance'],0.)
    mask=np.ones_like(mass,bool);assert (cube_moments(mass,mask)<=4+TOL).all()
    print({'status':'PASS','direct_mass_max_error':float(abs(a.mass(w)-mass).max()),'adjoint_max_error':float(abs(r-direct).max()),'windows':len(CENTERS)*len(WIDTHS)})

if __name__=='__main__': selftest()
