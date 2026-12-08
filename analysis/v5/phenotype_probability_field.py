"""Scalable continuous spatial multinomial probability field.
Fixed spherical radial-basis approximation, ridge-penalized MAP, no cell aggregation.
Holdout blocks are dependence/validation units only. No estimated detection process.
All 27 joint categories fixed by native 20/80 cutpoints.
"""
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.special import softmax,logsumexp
from scipy.optimize import minimize

N_KNOTS=768
SUPPORT_KM=2000.
NCLASS=27
NFOLD=3
MAXITER=1200
CHECKPOINTS=(160,480,1200)
GAP_PER_RECORD=1e-4
SEED=20261208
EARTH=6371.0088

def unit(geo):
    a,b=np.radians(np.asarray(geo,float)).T
    return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])

def knots(n=N_KNOTS):
    k=np.arange(n)+.5
    z=1-2*k/n
    phi=k*np.pi*(3-np.sqrt(5))
    r=np.sqrt(1-z*z)
    return np.column_stack([r*np.cos(phi),r*np.sin(phi),z])

def block(geo):
    a,b=np.asarray(geo,float).T
    i=np.clip(np.floor((a+90)/20),0,8).astype(int)
    j=np.floor(((b+180)%360)/20).astype(int)
    return i*18+j

def folds(geo):
    bl=block(geo)
    ids,iv,n=np.unique(bl,return_inverse=True,return_counts=True)
    if len(ids)<NFOLD:raise ValueError("too few spatial validation blocks")
    rng=np.random.default_rng(SEED)
    priority=rng.permutation(len(ids))
    order=priority[np.argsort(-n[priority],kind="stable")]
    f=np.zeros(len(ids),int);loads=np.zeros(NFOLD,int)
    for j in order:
        k=int(np.argmin(loads));f[j]=k;loads[k]+=n[j]
    return f[iv]

def field(geo):
    p=unit(geo);v=knots()
    rad=2*np.sin(SUPPORT_KM/(2*EARTH))
    c=cKDTree(p).sparse_distance_matrix(cKDTree(v),rad,output_type="coo_matrix")
    u=np.clip(c.data/rad,0,1)
    val=(1-u)**4*(1+4*u)
    B=sparse.csr_matrix((val,(c.row,c.col)),shape=(len(p),len(v)))
    B.eliminate_zeros()
    scale=np.sqrt(np.asarray(B.multiply(B).sum(1)).ravel())
    if not np.all(scale>0):raise ValueError("spatial basis gap")
    B=B.multiply((1/scale)[:,None]).tocsr()
    return B

def design(geo,group,climate):
    """Fixed design columns: global & group intercepts, shared & group spatial
    fields, then within- and among-group climate and group slope deviations.
    All input climate values already share a fixed z scale.
    """
    X=np.asarray(climate,float);group=np.asarray(group)
    names,g=np.unique(group,return_inverse=True)
    n,ng=len(g),len(names)
    a=np.arange(n)
    Z=field(geo)
    co=Z.tocoo()
    code=g[co.row]*Z.shape[1]+co.col
    _,iv=np.unique(code,return_inverse=True)
    GZ=sparse.csr_matrix((co.data,(co.row,iv)),shape=(n,len(np.unique(code))))
    I=sparse.csr_matrix((np.ones(n),(a,g)),shape=(n,ng))
    global_intercept=sparse.csr_matrix(np.full((n,1),4.))
    X0=sparse.hstack([global_intercept,1.5*I,.8*Z,.8*GZ],format="csr")
    count=np.bincount(g)
    mean=np.column_stack([np.bincount(g,weights=X[:,j])/count for j in range(X.shape[1])])
    between=mean[g];within=X-between
    p=X.shape[1];assert p==5
    gi=(g[:,None]*p+np.arange(p)).ravel()
    GX=sparse.csr_matrix((within.ravel(),(np.repeat(a,p),gi)),shape=(n,ng*p))
    X1=sparse.hstack([X0,sparse.csr_matrix(within),sparse.csr_matrix(between),.35*GX],format="csr")
    X1.eliminate_zeros()
    info=dict(groups=ng,spatial_terms=X0.shape[1]-ng-1,base=X0.shape[1],group_codes=g)
    return X0,X1,info

def fit(X,y):
    y=np.asarray(y,int)
    if len(y)==0 or not np.all((y>=0)&(y<NCLASS)):raise ValueError("bad category")
    # Diagonal preconditioner preserves the same ridge-penalized objective.
    s=np.sqrt(1+.08*np.asarray(X.multiply(X).sum(0)).ravel())
    A=X.multiply((1/s)[None,:]).tocsr()
    inv=1/s;idx=np.arange(len(y))
    n,p=A.shape
    def fg(v):
        t=v.reshape(p,NCLASS)
        z=A@t
        l=logsumexp(z,axis=1)
        pen=t*inv[:,None]
        loss=float((l-z[idx,y]).sum()+.5*np.sum(pen**2))
        prob=np.exp(z-l[:,None]);prob[idx,y]-=1
        grad=A.T@prob+t*(inv[:,None]**2)
        return loss,grad.ravel()
    # Same convex objective, preprocessing, folds and regularization as pilot.
    # In original coefficients the unit ridge gives 1-strong convexity:
    # objective gap <= ||original gradient||^2 / 2.
    # This is a conservative numerical certificate, not a statistical interval.
    checkpoints=[];v=np.zeros(p*NCLASS);last=0;total=0
    for target in CHECKPOINTS:
        opt=minimize(fg,v,jac=True,method="L-BFGS-B",
            options=dict(maxiter=target-last,ftol=1e-11,gtol=1e-5,maxcor=12))
        if not np.isfinite(opt.fun) or not np.isfinite(opt.x).all():
            raise RuntimeError("nonfinite field fit")
        v=opt.x;total+=int(opt.nit);last=target
        original_grad=opt.jac.reshape(p,NCLASS)*s[:,None]
        gap=float(np.sum(original_grad**2)/(2*n))
        cp=dict(budget=target,iterations=total,loss_per_record=float(opt.fun/n),
            max_preconditioned_gradient=float(np.max(abs(opt.jac))),
            original_grad_l2=float(np.linalg.norm(original_grad)),
            objective_gap_upper_per_record=gap,optimizer_success=bool(opt.success),
            optimizer_status=int(opt.status))
        checkpoints.append(cp)
        print("optimizer checkpoint",cp,flush=True)
        if gap<=GAP_PER_RECORD:break
    coeff=v.reshape(p,NCLASS)*inv[:,None]
    first=checkpoints[0];final=checkpoints[-1]
    diag=dict(converged=bool(final["objective_gap_upper_per_record"]<=GAP_PER_RECORD),
        iterations=total,loss_per_record=final["loss_per_record"],
        max_preconditioned_gradient=final["max_preconditioned_gradient"],
        objective_gap_upper_per_record=final["objective_gap_upper_per_record"],
        initial_checkpoint_loss=first["loss_per_record"],
        loss_improvement=first["loss_per_record"]-final["loss_per_record"],
        optimizer_status=int(opt.status),optimizer_success=bool(opt.success),
        checkpoints=checkpoints)
    return coeff,diag

def predict(X,b):
    p=softmax(X@b,axis=1)
    assert np.isfinite(p).all() and np.allclose(p.sum(1),1,atol=1e-9)
    return p

def marginal_matrix():
    m=np.indices((3,3,3)).reshape(3,-1).T
    return np.column_stack([m[:,j]==k for j in range(3) for k in range(3)]).astype(float)

def marginal(p):
    return (p@marginal_matrix()).reshape(len(p),3,3)

def derivatives(p,b,g,base):
    """Partial probability slopes per fixed climate SD; hold spatial position
    and other terms fixed. Model-derived, not causal or temporal effects."""
    out=np.zeros((len(p),2,5,6),dtype=np.float32)
    M=marginal_matrix()[:,[0,2,3,5,6,8]]
    for i in range(5):
        for lev in (0,1):
            beta=b[base+i] + .35*b[base+10+g*5+i] if lev==0 else b[base+5+i]
            d=p*(beta-(p*beta).sum(1)[:,None])
            out[:,lev,i,:]=d@M
    return out

def crossfit(geo,group,climate,y,with_derivatives=True):
    y=np.asarray(y,int)
    X0,X1,info=design(geo,group,climate)
    f=folds(geo);n=len(y)
    out0=np.zeros((n,NCLASS),np.float32);out1=np.zeros_like(out0)
    deriv=np.zeros((n,2,5,6),np.float32) if with_derivatives else None
    diag=[]
    for k in range(NFOLD):
        test=f==k;train=~test
        if not test.any() or not train.any():raise ValueError("empty validation fold")
        for model,X,dest in (("space_only",X0,out0),("climate_space",X1,out1)):
            b,d=fit(X[train],y[train])
            pp=predict(X[test],b);dest[test]=pp
            if model=="climate_space" and with_derivatives:
                deriv[test]=derivatives(pp,b,info["group_codes"][test],info["base"])
            d.update(fold=k,model=model,train_records=int(train.sum()),test_records=int(test.sum()),
                     parameters=int(b.size),test_blocks=len(np.unique(block(np.asarray(geo)[test]))))
            diag.append(d)
            print("field fold",k,model,d,flush=True)
    assert np.allclose(out0.sum(1),1,atol=1e-6) and np.allclose(out1.sum(1),1,atol=1e-6)
    return out0,out1,deriv,f,diag

def losses(p,y):
    y=np.asarray(y,int)
    return -np.log(np.maximum(p[np.arange(len(y)),y],1e-12))

def brier(p,y):
    return (p*p).sum(1)-2*p[np.arange(len(y)),y]+1

def self_test():
    rng=np.random.default_rng(15)
    geo=rng.uniform([-65,-170],[65,170],(180,2))
    g=np.repeat(np.arange(3),60);x=rng.normal(size=(180,5))
    a,b,info=design(geo,g,x)
    assert a.shape[0]==b.shape[0]==180 and b.shape[1]==a.shape[1]+10+15
    assert np.array_equal(folds(geo),folds(geo))
    y=rng.integers(0,NCLASS,len(g))
    coef,diag=fit(b,y)
    p=predict(b,coef);m=marginal(p)
    assert np.allclose(m.sum(2),1) and np.isfinite(losses(p,y)).all()
    d=derivatives(p,coef,info["group_codes"],info["base"])
    assert d.shape==(180,2,5,6) and np.isfinite(d).all()
    # Fixed-coefficient derivative of the within term, including group slope.
    v=coef[info["base"]]+.35*coef[info["base"]+10+info["group_codes"]*5]
    q=softmax(np.log(p)+1e-5*v,axis=1)
    approx=(marginal(q)-m)/1e-5
    np.testing.assert_allclose(d[:,0,0],approx[:,:,[0,2]].reshape(180,6),atol=2e-5)
    print("PASS continuous spatial basis, multinomial probabilities and derivative contracts")
if __name__=="__main__":self_test()
