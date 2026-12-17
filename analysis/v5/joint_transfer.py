import os
"""Same frozen training sample for two geographic destinations. Aggregate export only."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
import ctypes
OUT=Path("work/submission/joint_transfer")
def batch(train,test,obs,target):
    fn=ctypes.CDLL(str(Path('geo_fast.so').resolve())).predict
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[ctypes.c_int]*2+[arr]*5
    fn.restype=None
    out=np.empty((4,len(test),3))
    assert train.shape==(len(obs),8) and test.shape==(len(target),8)
    fn(len(train),len(test),*[np.ascontiguousarray(x,dtype=float) for x in [train,test,obs,target]],out)
    assert np.isfinite(out).all() and out.min()>=0
    return out
def analyze(sp,x,y,u,ids,xy,rows):
    n,i=ids
    a,b=np.radians(xy).T
    unit=np.column_stack((np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)))
    _,_,V=np.linalg.svd(unit[n]-unit[n].mean(0),full_matrices=False)
    v=V[0]*np.sign(V[0,np.argmax(abs(V[0]))])
    pos=unit[n]@v
    fold=int(os.environ['SIDE'])
    # Hold out the outer geographic quintile. Reserve a random tenth of
    # observers in the remaining region, independently of traits or climate.
    order=n[np.argsort(pos if fold==0 else -pos,kind="stable")]
    far=order[:len(n)//5]
    rem=order[len(far):]
    rng=np.random.default_rng(11731+fold)
    eligible=rem[~np.isin(u[rem],u[np.r_[far,i]])]
    uu=rng.permutation(np.unique(u[eligible]))
    near=eligible[np.isin(u[eligible],uu[:len(uu)//10])]
    pool=eligible[~np.isin(u[eligible],u[near])]
    d=cKDTree(unit[np.r_[far,i]]).query(unit[pool])[0]
    pool=rng.permutation(pool[d>2*np.sin(200/12742)])
    train=pool[:12000]
    if fold==1:compare(sp,fold,'original',train,far,i,unit,x,y,u,rows)
    # Concentrate training in western Europe to extend native test distances.
    if fold==0:
        la,lo=np.radians([50.,5.])
        center=np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
        ok=n[~np.isin(u[n],u[i])]
        train=ok[np.argsort(np.linalg.norm(unit[ok]-center,axis=1),kind='stable')[:12000]]
        far=n[~np.isin(u[n],u[train])]
        far=far[cKDTree(unit[train]).query(unit[far])[0]>2*np.sin(200/12742)]
        compare(sp,fold,'compact',train,far,i,unit,x,y,u,rows)

def spatial(unit,V):
    from scipy.spatial.distance import cdist
    xyz,ix=np.unique(unit,axis=0,return_inverse=True)
    W=np.zeros((len(xyz),V.shape[1]))
    np.add.at(W,ix.ravel(),V)
    total=np.zeros((2,V.shape[1]))
    for j in range(0,len(W),128):
        D=cdist(xyz[j:j+128],xyz)*6371
        for k,r in enumerate([500,1000]):
            t=np.minimum(D/r,1.)
            total[k]+=np.sum(((1-t)**4*(1+4*t)@W)*W[j:j+128],axis=0)
    return np.sqrt(np.maximum(total,0))

def balance(X,n,base,knots):
    from sklearn.preprocessing import SplineTransformer
    from scipy.optimize import minimize
    from scipy.special import expit
    a,b=[SplineTransformer(n_knots=knots,degree=3,knots='quantile',include_bias=False).fit_transform(t[:,None]) for t in X.T]
    B=np.column_stack((a,b,(a[:,:,None]*b[:,None,:]).reshape(len(X),-1),X))
    B=(B-B.mean(0))/np.maximum(B.std(0),.001)
    B=np.column_stack((np.ones(len(X)),B))
    sign=np.where(np.arange(len(X))<n,1.,-1.)
    def loss(beta):
        v=sign*(B@beta)
        return base@np.logaddexp(0,v)+.05*(beta@beta),B.T@(base*sign*expit(v))+.1*beta
    fit=minimize(loss,np.zeros(B.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':3000,'ftol':1e-13,'maxcor':30})
    assert fit.success or np.max(abs(fit.jac))<.01
    w=base*expit(sign*(B@fit.x))
    mass=w.sum()/base.sum()
    w[:n]/=w[:n].sum()
    w[n:]/=w[n:].sum()
    return w,mass

def estimates(d,c,u,g,n):
    X=np.column_stack((np.log2(d),np.log2(1+c)))
    flag=np.arange(len(g))>=n
    plans=[('all',np.r_[np.ones(n)/n,np.ones(len(g)-n)/(len(g)-n)],1.)]
    for name,knots in [('smooth',5),('coarse',3),('observer',5)]:
        base=np.ones(len(g))
        if name=='observer':
            for sl in [slice(None,n),slice(n,None)]:
                ids=np.unique(u[sl],return_inverse=True)[1].ravel()
                base[sl]=1/np.bincount(ids)[ids]
                base[sl]/=base[sl].mean()
        plans.append((name,*balance(X,n,base,knots)))
    vals=[]
    for name,w,mass in plans:
        r=dict(model=name,mass=mass)
        v=np.zeros(len(g))
        for side,sl,sign in [('n',slice(None,n),-1.),('i',slice(n,None),1.)]:
            q=w[sl]
            ow=np.bincount(np.unique(u[sl],return_inverse=True)[1].ravel(),weights=q)
            for k,t in [('ess',1/(q@q)),('obsess',1/(ow@ow)),('maxobs',ow.max()),('km',q@d[sl]),('nov',q@c[sl]),('g',q@g[sl])]:
                r[k+'_'+side]=t
            v[sl]=sign*q*(g[sl]-r['g_'+side])
        for k,t in [('d',X[:,0]),('c',X[:,1]),('km',d),('nov',c)]:
            def moments(sl):
                avg=w[sl]@t[sl]
                return avg,w[sl]@((t[sl]-avg)**2)
            l,h=moments(slice(None,n)),moments(slice(n,None))
            r['smd_'+k]=(h[0]-l[0])/np.sqrt((l[1]+h[1])/2)
        vals.append((dict(r,term='contrast',estimate=r['g_i']-r['g_n']),v))
        if name in ('all','smooth','observer'):
            slopes=[]
            for side,sl in [('n',~flag),('i',flag)]:
                Z=np.column_stack((np.ones(sum(sl)),X[sl]))
                L=np.linalg.solve(Z.T@(w[sl,None]*Z),Z.T*w[sl])
                beta=L@g[sl]
                U=np.zeros((len(g),2))
                U[sl]=(L[1:]*(g[sl]-Z@beta)).T
                slopes.append((beta[1:],U))
            slopes.append((slopes[1][0]-slopes[0][0],slopes[1][1]-slopes[0][1]))
            for side,(beta,U) in zip(['n','i','diff'],slopes):
                for j,k in enumerate(['distance','novelty']):
                    vals.append((dict(r,term=k+'_'+side,estimate=beta[j]),U[:,j]))
    return vals

def compare(sp,fold,design,train,far,i,unit,x,y,u,rows):
    test=np.r_[far,i]
    assert len(train)==12000 and not np.isin(u[train],u[test]).any()
    z=np.column_stack((y,x))
    z=(z-z[train].mean(0))/z[train].std(0)
    d=12742*np.arcsin(np.clip(cKDTree(unit[train]).query(unit[test])[0]/2,0,1))
    c=cKDTree(z[train,3:]).query(z[test,3:])[0]
    n=len(far)
    target=np.r_[np.full(n,.5/n),np.full(len(i),.5/len(i))]
    g=np.log(batch(z[train],z[test],np.ones(len(train))/len(train),target)[1,:,0])
    assert np.isfinite(g).all()
    print(sp,design,fold,n,len(i),flush=True)
    vals=estimates(d,c,u[test],g,n)
    V=np.column_stack([v for _,v in vals])
    assert np.max(abs(V.sum(0)))<1e-6
    rows.append((vals,unit[test],u[test]))

def joint_se(x,V):
    xyz,ix=np.unique(x,axis=0,return_inverse=True)
    W=np.zeros((len(xyz),V.shape[1]))
    np.add.at(W,ix.ravel(),V)
    out=np.zeros((2,W.shape[1]))
    fn=ctypes.CDLL(str(Path('geo_fast.so').resolve())).covariance
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[ctypes.c_int]*2+[arr]*3
    fn.restype=None
    fn(len(xyz),W.shape[1],np.ascontiguousarray(xyz),W,out)
    assert (out>=-1e-9).all()
    return np.sqrt(np.maximum(out,0))

def joint(results):
    (v,x,u),(a,y,t)=results
    V=np.vstack((np.column_stack([col for _,col in v]),-np.column_stack([col for _,col in a])))
    lab=np.unique(np.r_[u,t],return_inverse=True)[1].ravel()
    h,j=joint_se(np.vstack((x,y)),V)
    rows=[]
    for k,((r,_),(s,_)) in enumerate(zip(v,a)):
        assert (r['model'],r['term'])==(s['model'],s['term'])
        rows.append(dict(model=r['model'],term=r['term'],split='B' if os.environ['SIDE']=='1' else 'W',
            cv=r['estimate'],ca=s['estimate'],estimate=r['estimate']-s['estimate'],se500=h[k],se1000=j[k],
            se_obs=np.linalg.norm(np.bincount(lab,weights=V[:,k]))))
    return rows

def sensitivity():
    from analysis.v5.seasonal_exposure import normals
    w=pd.read_csv(A.ROOT/'private/focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(w)==297622 and w.obs_id.is_unique
    v=A.load_three_axis(A.ROOT/'private/original-measured.csv.gz')
    w=w.drop(columns=[k for k in v if k!='obs_id'],errors='ignore').merge(v,on='obs_id',validate='one_to_one')
    cols=list(R.cols())
    ok=np.isfinite(w[cols].to_numpy(float)).all(1)
    for c in cols:
        if 'angle' in c or 'orientation' in c:ok &= w[c].between(0,180).to_numpy()
    w=w.loc[ok & w.range_state.isin(['native','introduced'])].sort_values('obs_id').reset_index(drop=True)
    data=normals(w,A.ROOT/'temp')
    t,p,s=[data[a].astype(float) for a in ['tavg','prec','srad']]
    x=np.column_stack([t.mean(1),t.std(1),p.sum(1),100*p.std(1)/(1+p.mean(1)),s.mean(1)])
    valid=np.isfinite(x).all(1)
    result=[]
    for sp in ['Cirsium vulgare','Cirsium arvense']:
        ids=[np.flatnonzero((w.taxon_name==sp)&(w.range_state==r)&valid) for r in ['native','introduced']]
        n,i=ids

        assert (len(n),len(i))=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        analyze(sp,x,w[cols].to_numpy(float),w.user_id.to_numpy(),ids,w[['latitude','longitude']].to_numpy(float),result)
    result=joint(result)
    assert len(result)==22
    OUT.mkdir(exist_ok=False,parents=True)
    pd.DataFrame(result).to_csv(OUT/'joint.csv',index=False)
if __name__=='__main__':
    from analysis.v5.part2_fixed_phenotype_state_niches import A,R
    sensitivity()

