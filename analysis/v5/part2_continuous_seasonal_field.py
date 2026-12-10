"""Observation-level seasonal spatial field. No geographic cell response summaries."""
import argparse,json
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import splu
from analysis.v5 import part2_matched_seasonal_hierarchy as H
from analysis.v5 import part2_seasonal_climate_clock as clock
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J

OUT=B.ROOT/"part2_continuous_seasonal_field"
MODELS=("space_calendar","annual","observed_month","annual_plus_deviation")
CONTRASTS=((0,1),(0,2),(1,2),(1,3),(0,3))
LABELS=MODELS+("gain_annual_over_base","gain_monthly_over_base",
    "gain_monthly_over_annual","gain_deviation_over_annual","gain_joint_over_base")
TRAITS=("joint",)+H.TRAITS
RANGES=("native","introduced")
SCENARIOS=(("native","native"),("native","introduced"),("introduced","introduced"))
WEIGHTS=("observer","record")
BOOT=399
SEED=20261210

def design(geo,z):
    assert z.shape==(len(geo),H.P)
    a=z[:,:3];d=z[:,3:6];m=a+d
    nuisance=z[:,6:18]
    spatial=sparse.hstack([.8*F.field(geo),.8*J.fine_field(geo)],format="csr")
    base=sparse.hstack([sparse.csr_matrix(np.column_stack([np.full(len(z),4.),nuisance])),spatial],format="csr")
    x=[base]+[sparse.hstack([base,sparse.csr_matrix(c)],format="csr") for c in (a,m,np.column_stack([a,d]))]
    return x

def train_weights(u,weight):
    if weight=="record":return np.ones(len(u))
    return clock.weights(u,"observer")*len(np.unique(u))

def ridge(X,y,w):
    assert len(y)==X.shape[0]==len(w) and (w>0).all()
    assert np.isfinite(y).all() and np.isfinite(w).all()
    q=X.multiply(np.sqrt(w)[:,None]).tocsr()
    G=(q.T@q).tocsc()+sparse.eye(X.shape[1],format="csc")
    rhs=np.asarray(X.T@(w[:,None]*y))
    b=splu(G).solve(rhs)
    pred=X@b
    grad=np.asarray(X.T@(w[:,None]*(pred-y)))+b
    maxgrad=float(np.max(abs(grad)))
    relative=maxgrad/max(1.,float(np.max(abs(rhs))))
    if not np.isfinite(b).all() or relative>1e-8:
        raise ValueError("UNCERTIFIED_SPARSE_RIDGE")
    return b,dict(max_gradient=maxgrad,relative_gradient=relative,
        loss=float(.5*np.sum(w[:,None]*(pred-y)**2)+.5*np.sum(b*b)),train_weight_sum=float(w.sum()),
        n_parameters=int(b.size))

def losses(pred,y):
    e=(pred-y)**2
    return np.column_stack([e.sum(1),e])

def fit_all(X,y,u,tr,weight):
    w=train_weights(u[tr],weight)
    bs=[];ds=[]
    for name,x in zip(MODELS,X):
        b,d=ridge(x[tr],y[tr],w)
        bs.append(b);ds.append(dict(model=name,train_records=int(tr.sum()),
            train_observers=len(np.unique(u[tr])),**d))
    return bs,ds

def contrast_array(a):
    return np.concatenate([a,np.stack([a[:,i]-a[:,j] for i,j in CONTRASTS],axis=1)],axis=1)

def intervals(a):
    nb=len(a)
    if not nb:return np.full((len(LABELS),4),np.nan),np.full((2,len(LABELS),4),np.nan)
    a=contrast_array(a)
    point=a.mean(0)
    if nb<8:return point,np.full((2,len(LABELS),4),np.nan)
    rng=np.random.default_rng(SEED)
    draws=rng.integers(0,nb,size=(BOOT,nb))
    return point,np.quantile(a[draws].mean(1),[.025,.975],axis=0)

def extrapolation(z,tr,te):
    a=np.column_stack([z[:,:3],z[:,:3]+z[:,3:6]])
    lower=a[tr].min(0);upper=a[tr].max(0)
    return np.any((a[te]<lower-1e-10)|(a[te]>upper+1e-10),axis=1)

def evaluate(f,z,X):
    geo=f[["latitude","longitude"]].to_numpy(float)
    block=F.block(geo);fold=F.folds(geo);u=f.user_id.astype(str).to_numpy();half=B.E.obs_fold(u)
    rg=f.range_state.to_numpy();y=z[:,-3:]
    out={k:[] for k in ("scores","support","fit_diagnostics","coefficients")}
    for weight in WEIGHTS:
        saved={s:{} for s in SCENARIOS}
        # One fit per source/fold/half, never fitted on recipient observations.
        for sr in RANGES:
            tr=(rg==sr)
            bs,ds=fit_all(X,y,u,tr,weight)
            for d in ds:out["fit_diagnostics"].append(dict(weight=weight,train_range=sr,fold=-1,half=-1,**d))
            for name,b in zip(MODELS[1:],bs[1:]):
                axes=H.AXES if name!="annual_plus_deviation" else tuple("annual_"+k for k in H.AXES)+tuple("deviation_"+k for k in H.AXES)
                for i,axis in enumerate(axes):
                    for j,trait in enumerate(H.TRAITS):
                        out["coefficients"].append(dict(weight=weight,train_range=sr,model=name,axis=axis,trait=trait,coefficient=b[-len(axes)+i,j]))
            for k in range(F.NFOLD):
                for h in (0,1):
                    tr=(rg==sr)&(fold!=k)&(half!=h)
                    train_ok=len(np.unique(u[tr]))>=20 and len(np.unique(block[tr]))>=2
                    if not train_ok:continue
                    bs,ds=fit_all(X,y,u,tr,weight)
                    for d in ds:out["fit_diagnostics"].append(dict(weight=weight,train_range=sr,fold=k,half=h,**d))
                    for scenario in SCENARIOS:
                        if scenario[0]!=sr:continue
                        dr=scenario[1]
                        te=(rg==dr)&(fold==k)&(half==h)
                        assert not set(u[tr])&set(u[te]) and not set(block[tr])&set(block[te])
                        if not te.any():continue
                        ix=np.flatnonzero(te)
                        err=np.stack([losses(x[te]@b,y[te]) for x,b in zip(X,bs)],axis=1)
                        extra=extrapolation(z,tr,te)
                        tb=block[te];tu=u[te]
                        for bb in np.unique(tb):
                            take=tb==bb;n=int(take.sum());nu=len(np.unique(tu[take]))
                            if n<20 or nu<8:continue
                            w=clock.weights(tu[take],weight)
                            v=np.einsum("i,ijk->jk",w,err[take])
                            assert np.isfinite(v).all() and np.allclose(v[:,0],v[:,1:].sum(1))
                            assert h not in saved[scenario].get(int(bb),{})
                            saved[scenario].setdefault(int(bb),{})[h]=(v,n,int(extra[take].sum()),float(w@extra[take]))
                    print("fit fold",weight,sr,k,h,flush=True)
        for sr,dr in SCENARIOS:
            s=saved[sr,dr];both=[v for v in s.values() if len(v)==2]
            nb=len(both);nr=sum(v[0][1]+v[1][1] for v in both)
            ne=sum(v[0][2]+v[1][2] for v in both)
            ex=float(np.mean([(v[0][3]+v[1][3])/2 for v in both])) if nb else np.nan
            a=np.stack([(v[0][0]+v[1][0])/2 for v in both]) if nb else np.empty((0,4,4))
            point,ci=intervals(a)
            prefix=dict(weight=weight,train_range=sr,test_range=dr)
            out["support"].append(dict(**prefix,records_total=int((rg==dr).sum()),records_evaluated=nr,
                blocks_total=len(np.unique(block[rg==dr])),blocks_any_half=len(s),blocks_both_halves=nb,
                extrapolated_records=ne,extrapolated_record_fraction=ne/nr if nr else np.nan,
                block_equal_extrapolated_fraction=ex))
            for j,name in enumerate(LABELS):
                for l,trait in enumerate(TRAITS):
                    out["scores"].append(dict(**prefix,model_or_gain=name,trait=trait,estimate=point[j,l],
                        lo=ci[0,j,l],hi=ci[1,j,l],blocks=nb,records=nr,
                        status="conditional_pointwise" if nb>=8 else ("descriptive" if nb else "insufficient_support")))
    return out

def self_test():
    rng=np.random.default_rng(3)
    n=250;geo=rng.uniform([-65,-170],[65,170],(n,2));z=rng.normal(size=(n,H.P))
    y=z[:,3:6]+.1*rng.normal(size=(n,3))
    z[:,-3:]=y
    X=design(geo,z)
    w=rng.uniform(.1,2,n);D=sparse.csr_matrix(rng.normal(size=(n,7)))
    b,diag=ridge(D,y,w);a=D.toarray()
    ref=np.linalg.solve(a.T@(w[:,None]*a)+np.eye(7),a.T@(w[:,None]*y))
    np.testing.assert_allclose(b,ref,atol=1e-11)
    tr=np.arange(n)<200;te=~tr
    a,_=ridge(X[1][tr],y[tr],np.ones(tr.sum()))
    b,_=ridge(X[3][tr],y[tr],np.ones(tr.sum()))
    assert losses(X[3][te]@b,y[te])[:,0].mean()<losses(X[1][te]@a,y[te])[:,0].mean()
    # Continuous coordinates across a former cell boundary yield nearly identical field values.
    g=np.array([[.999999,30.],[1.000001,30.]])
    for basis in (F.field,J.fine_field):
        v=basis(g).toarray();assert np.linalg.norm(v[0]-v[1])<1e-5
    a=rng.random((10,4,4));a[:,:,0]=a[:,:,1:].sum(2)
    p,c=intervals(a);np.testing.assert_allclose(p[4],p[0]-p[1]);np.testing.assert_allclose(p[:,0],p[:,1:].sum(1))
    assert np.isfinite(c).all()
    print("PASS exact ridge, continuous spatial basis, seasonal synthetic transfer and paired score identities")

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    sn,si=B.load(sp);f=pd.concat([sn,si],ignore_index=True)
    assert (len(sn),len(si))==B.F.COUNTS[sp] and f.obs_id.is_unique
    x,m,ok,pos=clock.build_climate(f)
    assert ok.all(),"EXACT_MONTHLY_COHORT_CHANGED"
    z=H.frame_values(f,x,m);geo=f[["latitude","longitude"]].to_numpy(float)
    X=design(geo,z)
    out=evaluate(f,z,X)
    OUT.mkdir(parents=True,exist_ok=False)
    for name,rows in out.items():
        d=pd.DataFrame(rows);d["species"]=sp
        assert not set(d)&{"obs_id","user_id","latitude","longitude","block","cell"}
        d.to_csv(OUT/(name+".csv"),index=False)
        if name=="scores":
            print(d[(d.train_range=="native")&(d.test_range=="introduced")&(d.model_or_gain.str.startswith("gain"))].to_string(index=False),flush=True)
        if name=="support":print(d.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,counts=[len(sn),len(si)],
        S1_scale=[v.tolist() for v in H.SC],source_S1_artifact=16376480521,
        basis={"coarse_knots":F.N_KNOTS,"coarse_km":F.SUPPORT_KM,"fine_knots":J.FINE_KNOTS,"fine_km":J.FINE_SUPPORT_KM,"scale":.8},
        penalty=1,model_names=MODELS,bootstrap=BOOT,aggregate_only=True,geographic_cell_aggregation=False,
        interpretation="conditional pointwise absolute prediction of photographic traits, not actual weather, individual plasticity or selection"),indent=2)+"\n")
if __name__=="__main__":main()
