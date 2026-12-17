"""Simultaneous penalized location and log-variance fields for individual photographs."""
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.stats import t
from analysis.v5.r3_structure import adjust
AX=['angle','chroma','outline']
def fit(X,y,w):
    d=X.shape[1]
    # Whiten the penalized design for numerical conditioning.
    P=np.diag(np.r_[np.full(d-4,5.),np.full(4,.01)])
    R=np.linalg.inv(np.linalg.cholesky((X.T*w)@X+P).T)
    Z=X@R;K=R.T@P@R
    def fun(v):
        b,c=v.reshape(2,d)
        e=y-Z@b;h=Z@c
        u=np.exp(np.clip(-h,-100,100))
        val=w@(h+e**2*u)+b@K@b+c@K@c
        return val/2,np.r_[K@b-Z.T@(w*e*u),K@c+Z.T@(w*(1-e**2*u))/2]
    v=np.r_[Z.T@(w*y),np.zeros(d)]
    o=minimize(fun,v,jac=True,method='L-BFGS-B',options=dict(ftol=1e-12,maxiter=500,gtol=1e-6))
    assert o.success and np.max(abs(o.jac))<.01,(o.message,np.max(abs(o.jac)))
    b,c=o.x.reshape(2,d)
    assert np.max(abs(Z@c))<30
    return R@b,R@c,P,np.max(abs(o.jac))
def infer(X,y,w,gi,b,c,P):
    u=np.exp(-X@c);e=y-X@b
    def gram(v):return (X.T*(v*w))@X
    A=gram(e*u)
    H=np.block([[gram(u)+P,A],[A,gram(.5*e**2*u)+P]])
    np.linalg.cholesky(H)
    S=np.c_[X*(w*e*u)[:,None],X*(.5*w*(e**2*u-1))[:,None]]
    B=np.zeros((gi.max()+1,S.shape[1]));np.add.at(B,gi,S)
    D=np.linalg.solve(H,B.T)
    return np.sqrt(D.var(1,ddof=1)*len(B))
def part(mu,V,w,g):
    w=w/w.sum()
    W=np.bincount(g,w);j=W>0
    m=w@mu
    B=np.sum(np.bincount(g,w*mu)[j]**2/W[j])-m*m
    M=w@(mu**2)-m*m
    return np.array([B,M-B,w@V,M+w@V])
def run(sp,q,Y,km,out):
    from analysis.v5.r3_field import xyz
    w=1/q.groupby('user_id').user_id.transform('size').to_numpy();w/=w.mean()
    pos=xyz(q)
    g=np.floor((q.latitude.to_numpy()+90)/20)*18+np.floor((q.longitude.to_numpy()+180)/20)
    keys,gi=np.unique(g,return_inverse=True)
    d=np.full(len(q),np.inf);D=[]
    for _ in range(120):
        j=d.argmax()
        if d[j]<km*.65:break
        r=np.linalg.norm(pos-pos[j],axis=1);d=np.minimum(d,r);D.append(np.exp(-.5*(r/km)**2))
    Z=q[['cl','tax','size','coverage']].to_numpy()
    Z=Z-np.average(Z,axis=0,weights=w)
    Z/=np.sqrt(np.average(Z**2,axis=0,weights=w))
    X=np.c_[np.eye(len(keys))[gi],np.array(D).T,Z]
    ids=pd.factorize(q.user_id)[0]
    fold=np.random.default_rng(175).integers(0,5,ids.max()+1)[ids]
    R=dict(species=sp,km=km,n=len(q),observers=len(set(ids)),blocks=len(keys),basis=len(D))
    high=np.zeros(len(q),bool)
    for j in range(len(keys)):
        ix=np.where(gi==j)[0];ix=ix[np.argsort(Z[ix,0])]
        high[ix]=np.cumsum(w[ix])-.5*w[ix]>=w[ix].sum()/2
    for l,axis in enumerate(AX):
        y=Y[:,l];b,c,P,err=fit(X,y,w)
        se=infer(X,y,w,gi,b,c,P).reshape(2,-1)
        for j,term in enumerate(['climate','taxonomic','size_W1']):
            for h,(what,p) in enumerate([('mean',b),('logvar',c)]):
                est=p[j-4];s=se[h,j-4];cr=t.ppf(.975,len(keys)-1)*s
                out['effects'].append(dict(**R,axis=axis,field=what,term=term,estimate=est,se=s,lo=est-cr,hi=est+cr,p=2*t.sf(abs(est/s),len(keys)-1),gradient=err))
        mu=X@b;V=np.exp(X@c)
        for group,W in [('all',w),('low',w*(~high)),('high',w*high)]:
            for grain in [20,10,5]:
                gg=np.unique(np.floor((q.latitude.to_numpy()+90)/grain)*(360/grain)+np.floor((q.longitude.to_numpy()+180)/grain),return_inverse=True)[1].ravel()
                vals=part(mu,V,W,gg)
                out['partition'].append(dict(**R,axis=axis,group=group,grain=grain,between=vals[0],local_mean=vals[1],conditional=vals[2],total=vals[3],observed=np.average((y-np.average(y,weights=W))**2,weights=W)))
        pred=np.zeros(len(y));var=pred.copy();const=pred.copy();base=pred.copy()
        for j in range(5):
            tr=fold!=j;U=X[tr];wt=w[tr];v=y[tr]
            bb,cc,_,_=fit(U,v,wt)
            pred[~tr]=X[~tr]@bb;var[~tr]=np.exp(X[~tr]@cc)
            B=np.linalg.solve((U.T*wt)@U+P,U.T@(wt*v))
            base[~tr]=X[~tr]@B;const[~tr]=np.average((v-U@B)**2,weights=wt)
        gain=.5*(np.log(const/var)+(y-base)**2/const-(y-pred)**2/var)
        W=np.bincount(gi,w);G=np.bincount(gi,w*gain)
        loo=(G.sum()-G)/(W.sum()-W)
        out['validation'].append(dict(**R,axis=axis,gain=np.average(gain,weights=w),loo_min=loo.min(),loo_max=loo.max(),positive=sum(G>0),calibration=np.average((y-pred)**2/var,weights=w)))
        print(sp,km,axis,'verified',flush=True)

if __name__=='__main__':
    rng=np.random.default_rng(413)
    X=np.c_[np.ones(5000),rng.normal(size=(5000,4))]
    y=X[:,1]*.4+np.exp(X[:,2]*.25)*rng.normal(size=len(X))
    b,c,_,_=fit(X,y,np.ones(len(y)))
    assert abs(b[1]-.4)<.06 and abs(c[2]-.5)<.07
    np.testing.assert_allclose(part(np.arange(4.),np.ones(4),np.ones(4),np.array([0,0,1,1])),[1,.25,1,2.25])
    print('joint field checks passed')
