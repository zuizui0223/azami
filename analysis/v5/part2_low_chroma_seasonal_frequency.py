"""Single fixed low-chroma event, direct seasonal frequency decomposition."""
import argparse,json
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.special import expit
from scipy.stats import t as student_t
from analysis.v5 import part2_continuous_seasonal_field as M
from analysis.v5 import part2_matched_seasonal_hierarchy as H
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_seasonal_climate_clock as clock
from analysis.v5 import part2_seasonal_effect_inference as I

OUT=B.ROOT/"part2_low_chroma_seasonal_frequency"
RANGES=("native","introduced")
SCOPES=RANGES+("introduced_minus_native",)
AXES=tuple("annual_"+a for a in H.AXES)+tuple("deviation_"+a for a in H.AXES)+tuple("deviation_minus_annual_"+a for a in H.AXES)
EFFECTS=tuple("log_odds:"+a for a in AXES)+tuple("probability_derivative_pp:"+a for a in AXES)
FREQ=("observed_low","fitted_actual","uniform_month","calendar_timing","climate_timing","residual","seasonal_actual_component","neutral_actual","neutral_uniform")
NAMES=EFFECTS+FREQ

def state(X,y,w,b):
    eta=X@b;p=expit(eta)
    obj=float(w@(np.logaddexp(0,eta)-y*eta)+.5*(b@b))
    grad=np.asarray(X.T@(w*(p-y))).ravel()+b
    return obj,grad,p

def hessian(X,p,w):
    A=X.multiply(np.sqrt(w*p*(1-p))[:,None]).tocsr()
    return splu((A.T@A).tocsc()+sparse.eye(X.shape[1],format="csc"))

def fit(X,y,w):
    b=np.zeros(X.shape[1])
    scale=max(1.,float(np.max(abs(X.T@(w*y)))))
    for it in range(60):
        obj,g,p=state(X,y,w,b)
        rel=float(np.max(abs(g))/scale)
        if rel<=1e-8:
            return b,p,hessian(X,p,w),dict(iterations=it,relative_gradient=rel,objective=obj,weight_sum=float(w.sum()))
        d=hessian(X,p,w).solve(g)
        descent=float(g@d);assert descent>=-1e-12
        step=1.
        for _ in range(35):
            v=b-step*d;trial=state(X,y,w,v)[0]
            if trial<=obj-1e-4*step*descent+1e-10:
                b=v;break
            step*=.5
        else:raise ValueError("LOGISTIC_LINE_SEARCH")
    raise ValueError("LOGISTIC_GRADIENT_GATE")

def expand(v):
    return np.concatenate([v,v[...,3:6]-v[...,:3]],axis=-1)

def probability_metrics(X,z,x,month,year,geo,y,b,wn):
    eta=X@b;p=expit(eta);s=p*(1-p)
    n=len(y);P=len(b)
    # q holds per-record estimands, G their weighted-mean parameter gradients.
    qlog=np.broadcast_to(expand(b[-6:]),(n,9)).copy()
    glog=np.zeros((P,9));glog[-6:,:6]=np.eye(6)
    glog[-6:,6:]=np.vstack([-np.eye(3),np.eye(3)])
    qame=100*s[:,None]*expand(b[-6:])[None,:]
    ds=np.asarray(X.T@(wn*s*(1-2*p))).ravel()
    game=100*(glog*(wn@s)+ds[:,None]*expand(b[-6:])[None,:])
    # Same locations/years; change calendar and seasonal climate together.
    obs_n=z[:,6:18];D=z[:,3:6];mu,sd,ym,ys=H.SC
    eta0=eta-D@b[-3:]
    def pg(eta,delta_n=None,delta_d=None):
        v=expit(eta);r=wn*v*(1-v)
        g=np.asarray(X.T@r).ravel()
        if delta_n is not None:g[1:13]+=delta_n.T@r
        if delta_d is not None:g[-3:]+=delta_d.T@r
        return v,g
    pa,ga=pg(eta);p0,g0=pg(eta0,delta_d=-D)
    pu=np.zeros(n);gu=np.zeros(P);p0u=np.zeros(n);g0u=np.zeros(P)
    a=(x.mean(1)-mu)/sd
    for m in range(12):
        alt_n=H.nuisance(geo,np.full(n,m),year)-obs_n
        alt_d=(x[:,m,:]-mu)/sd-a
        dt=alt_n@b[1:13]
        v,g=pg(eta0+dt+alt_d@b[-3:],alt_n,alt_d-D)
        vv,gg=pg(eta0+dt,alt_n,-D)
        pu+=v/12;gu+=g/12;p0u+=vv/12;g0u+=gg/12
    cal=p0-p0u;gcal=g0-g0u
    sea=pa-pu-cal;gsea=ga-gu-gcal
    resid=y-pa;gres=-ga
    qfreq=100*np.column_stack([y,pa,pu,cal,sea,resid,pa-p0,p0,p0u])
    gfreq=100*np.column_stack([np.zeros(P),ga,gu,gcal,gsea,gres,ga-g0,g0,g0u])
    np.testing.assert_allclose(qfreq[:,0],qfreq[:,2:6].sum(1),atol=1e-10)
    np.testing.assert_allclose(gfreq[:,0],gfreq[:,2:6].sum(1),atol=1e-8)
    q=np.column_stack([qlog,qame,qfreq]);g=np.column_stack([glog,game,gfreq])
    assert q.shape==(n,len(NAMES)) and g.shape==(P,len(NAMES))
    return q,g

def estimates(X,z,x,m,year,geo,y,w):
    b,p,lu,d=fit(X,y,w)
    wn=w/w.sum();q,g=probability_metrics(X,z,x,m,year,geo,y,b,wn)
    point=wn@q
    inv=lu.solve(g)
    # Fixed mass weight perturbation: normalized empirical mean plus fitted coefficient influence.
    score=wn[:,None]*(q-point)+(w*(y-p))[:,None]*(X@inv)-wn[:,None]*(b@inv)
    np.testing.assert_allclose(score.sum(0),0,atol=2e-5)
    return point,score,d

def run(f,z,x,m,y):
    u=f.user_id.astype(str).to_numpy();geo=f[["latitude","longitude"]].to_numpy(float)
    year=pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float)
    rg=f.range_state.to_numpy();block=M.F.block(geo)
    X=M.design(geo,z)[-1]
    out={k:[] for k in ("effects","frequency","fit_diagnostics","support")}
    for weight in M.WEIGHTS:
        pts=[];ss=[]
        for state in RANGES:
            take=rg==state;w=M.train_weights(u[take],weight)
            p,s,d=estimates(X[take],z[take],x[take],m[take],year[take],geo[take],y[take],w)
            pts.append(p);ss.append(s)
            out["fit_diagnostics"].append(dict(weight=weight,range_state=state,records=int(take.sum()),**d))
        for r,scope in enumerate(SCOPES):
            if r<2:
                take=rg==scope;score=ss[r];p=pts[r]
                minimum=len(np.unique(block[take]))
            else:
                take=np.ones(len(f),bool);score=np.zeros((len(f),len(NAMES)))
                score[rg=="native"]=-ss[0];score[rg=="introduced"]=ss[1];p=pts[1]-pts[0]
                minimum=min(len(np.unique(block[rg==state])) for state in RANGES)
            vv,nn=I.uncertainty(score,block[take],u[take])
            crit=float(student_t.ppf(.975,min(minimum,nn[1])-1)) if minimum>=8 and nn[1]>=8 else np.nan
            out["support"].append(dict(weight=weight,scope=scope,records=int(take.sum()),blocks=nn[0],
                observers=nn[1],intersections=nn[2],min_range_blocks=minimum))
            j=len(EFFECTS)
            np.testing.assert_allclose(p[j],p[j+2:j+6].sum(),atol=1e-9)
            for i,name in enumerate(NAMES):
                row=dict(weight=weight,scope=scope,endpoint=name,estimate=float(p[i]))
                for lab,v in zip(("block","observer","two_way"),vv):
                    se=float(np.sqrt(v[i]))
                    row.update({lab+"_se":se,lab+"_lo":p[i]-crit*se,lab+"_hi":p[i]+crit*se})
                out["effects" if i<j else "frequency"].append(row)
    return out

def self_test():
    rng=np.random.default_rng(33);n=160
    geo=rng.uniform([-60,-160],[60,160],(n,2));m=rng.integers(0,12,n);year=rng.integers(2010,2026,n)
    mu,sd,_,_=H.SC
    x=mu[None,None,:]+sd[None,None,:]*rng.normal(size=(n,12,3))
    A=(x.mean(1)-mu)/sd;D=(x[np.arange(n),m]-mu)/sd-A
    z=np.column_stack([A,D,H.nuisance(geo,m,year),rng.normal(size=(n,3))])
    X=sparse.csr_matrix(np.column_stack([np.full(n,4.),z[:,6:18],rng.normal(size=(n,3)),A,D]))
    y=rng.binomial(1,expit(D[:,0]));w=rng.uniform(.2,2,n);wn=w/w.sum()
    b,p,lu,di=fit(X,y,w)
    q,g=probability_metrics(X,z,x,m,year,geo,y,b,wn)
    v=rng.normal(size=len(b));eps=1e-6
    qa,_=probability_metrics(X,z,x,m,year,geo,y,b+eps*v,wn)
    qb,_=probability_metrics(X,z,x,m,year,geo,y,b-eps*v,wn)
    np.testing.assert_allclose(wn@((qa-qb)/(2*eps)),g.T@v,atol=2e-6,rtol=1e-6)
    p,s,_=estimates(X,z,x,m,year,geo,y,w)
    v=rng.normal(size=n);v-=wn@v;eps=1e-4
    pa,_,_=estimates(X,z,x,m,year,geo,y,w*(1+eps*v))
    pb,_,_=estimates(X,z,x,m,year,geo,y,w*(1-eps*v))
    np.testing.assert_allclose((pa-pb)/(2*eps),v@s,atol=3e-4,rtol=1e-4)
    print("PASS logistic score, exact timing identity, analytic probability gradients and normalized-weight influence")

def main():
    p=argparse.ArgumentParser();p.add_argument("--species",choices=("arvense","vulgare"));p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:self_test();return
    if not a.species:p.error("species required")
    sp="Cirsium "+a.species;sn,si=B.load(sp);f=pd.concat([sn,si],ignore_index=True)
    assert (len(sn),len(si))==B.F.COUNTS[sp] and f.obs_id.is_unique
    x,m,ok,_=clock.build_climate(f);assert ok.all()
    z=H.frame_values(f,x,m)
    raw=f[H.COLS[1]].to_numpy(float)
    cut=float(np.quantile(raw[:len(sn)],.2));y=(raw<cut).astype(float)
    out=run(f,z,x,m,y)
    OUT.mkdir(parents=True,exist_ok=False)
    for k,rows in out.items():
        tab=pd.DataFrame(rows);tab["species"]=sp
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","block","cell","accepted_key"}
        tab.to_csv(OUT/(k+".csv"),index=False)
        if k in ("frequency","effects"):
            print(tab[["weight","scope","endpoint","estimate","block_lo","block_hi","two_way_lo","two_way_hi"]].to_string(index=False),flush=True)
        else:print(tab.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,counts=[len(sn),len(si)],threshold_native_q20=cut,
        definition="raw image chroma strictly below full native q20",geographic_cell_aggregation=False,aggregate_only=True,
        units="log odds per S1 SD or probability percentage points",interval="conditional fixed-threshold/weight, first-order cluster influence",
        interpretation="cross-sectional observed frequencies and model timing reference; not causal adaptation or validated phenology"),indent=2)+"\n")
if __name__=="__main__":main()
