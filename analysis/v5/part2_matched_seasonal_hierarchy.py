"""S2 matched temporal hierarchy on frozen S1 scales; aggregate-only."""
import argparse,json
import numpy as np
import pandas as pd
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_seasonal_climate_clock as clock

OUT=B.ROOT/"part2_matched_seasonal_hierarchy"
AXES=("prec","srad","previous_tmax")
TRAITS=("angle","chroma","outline")
COLS=("scan_orientation_image_vertical_angle","scan_corolla_lab_chroma","scan_capitulum_outline_aspect_ratio")
MODES=("annual","observed_month","annual_plus_deviation")
PRED=("nuisance",)+MODES
WEIGHTS=("record","observer")
RANGES=("native","introduced")
LEVELS=("among_cells_within_range","within_cell")
SEED=20261210
BOOT=399
TOL=1e-9
NX,NC,NY=6,12,3
P=NX+NC+NY
SC=[np.array(v) for v in (
    [86.627773862396,15108.85937293037,15.208430058058257],
    [80.92529089994608,5814.400537141286,9.688579995667034],
    [72.57813529849862,24.181871830597025,1.024468170410951],
    [40.74375173475577,11.186967902031052,0.13469279827062752])]
# Copied byte-for-byte from verified S1 source e969dba2 (PR233).
def nuisance(geo,month,year):
    lat,lon=np.deg2rad(geo).T
    phase=(month+6*(lat<0))*2*np.pi/12
    h=np.column_stack([np.sin(phase),np.cos(phase),np.sin(2*phase),np.cos(2*phase)])
    return np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat),
                           h,h*(abs(lat)/(np.pi/2))[:,None],(year-2020)/10])

def standard_pinv(a):
    a=(a+a.T)/2
    # Remove zero axes, use correlation eigen cutoff; returns inverse in raw units.
    sd=np.sqrt(np.maximum(0,np.diag(a)));good=sd>1e-12
    inv=np.zeros_like(a)
    if not good.any():return inv
    s=sd[good];q=a[np.ix_(good,good)]/s[:,None]/s
    ev,V=np.linalg.eigh(q);ok=ev>TOL*max(1,ev.max())
    if ok.any():
        inv[np.ix_(good,good)]=(V[:,ok]/ev[ok])@V[:,ok].T/s[:,None]/s
    return inv

def residual(C):
    # Residualize A,D,Y on common calendar/geographic nuisance by covariance.
    f=np.r_[np.arange(NX),np.arange(NX+NC,P)]
    k=np.arange(NX,NX+NC)
    out=C[np.ix_(f,f)]-C[np.ix_(f,k)]@standard_pinv(C[np.ix_(k,k)])@C[np.ix_(k,f)]
    return (out+out.T)/2

def fit_cov(C):
    # Return all coefficients, joint and per-trait R2 on identical residual support.
    Q=residual(C)
    trans=(np.vstack([np.eye(3),np.zeros((3,3))]),
           np.vstack([np.eye(3),np.eye(3)]),np.eye(6))
    beta=np.full((3,6,3),np.nan);r2=np.full((3,4),np.nan)
    yvar=np.diag(Q)[6:]
    if (yvar<=1e-12).any():return beta,r2
    for j,T in enumerate(trans):
        V=T.T@Q[:6,:6]@T
        V=(V+V.T)/2
        sd=np.sqrt(np.maximum(0,np.diag(V)))
        if (sd<=1e-10).any():continue
        corr=V/sd[:,None]/sd
        e=np.linalg.eigvalsh(corr)
        if e.min()<=TOL*max(1,e.max()):continue
        XY=T.T@Q[:6,6:]
        b=np.linalg.solve(corr,XY/sd[:,None])/sd[:,None]
        explained=np.sum(XY*b,axis=0)
        if explained.min()<-1e-8 or np.max(explained-yvar)>1e-8:raise ValueError("VARIANCE_IDENTITY")
        beta[j,:len(b)]=b
        r2[j]=np.r_[explained.sum()/yvar.sum(),explained/yvar]
    if np.isfinite(r2).all():
        assert np.all(r2[2]>=r2[0]-1e-8) and np.all(r2[2]>=r2[1]-1e-8)
    return beta,r2


def frame_values(f,x,m):
    mu,sd,ym,ys=SC
    A=(x.mean(1)-mu)/sd
    M=(x[np.arange(len(x)),m]-mu)/sd
    date=pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True)
    year=date.dt.year.to_numpy(float)
    geo=f[["latitude","longitude"]].to_numpy(float)
    y=(f[list(COLS)].to_numpy(float)-ym)/ys
    assert f[COLS[0]].between(0,180).all() and np.isfinite(y).all()
    z=np.column_stack([A,M-A,nuisance(geo,m,year),y])
    assert z.shape==(len(f),P) and np.isfinite(z).all()
    return z

def cells(geo,degree):
    return np.floor((geo+[90,180])/degree).astype(int)

def within(z,c,w):
    if len(z)==0:raise ValueError("empty support")
    _,i=np.unique(c,axis=0,return_inverse=True)
    mass=np.bincount(i,weights=w)
    cm=np.column_stack([np.bincount(i,weights=w*z[:,j]) for j in range(P)])/mass[:,None]
    q=z-cm[i]
    return (q*w[:,None]).T@q

def block_stats(z,c,block,w,union):
    stats=[]
    # Fixed cells must be nested in 20-degree blocks, not cut by resampling.
    _,ix=np.unique(c,axis=0,return_inverse=True)
    assert len(np.unique(np.column_stack([ix,block]),axis=0))==len(np.unique(ix))
    for b in union:
        ok=block==b;a=z[ok];v=w[ok]
        if not ok.any():
            stats.append((0.,np.zeros(P),np.zeros((P,P)),np.zeros((P,P))))
        else:
            stats.append((v.sum(),v@a,(a*v[:,None]).T@a,within(a,c[ok],v)))
    return [np.stack([a[i] for a in stats]) for i in range(4)]

def covariances(s,W):
    mass,first,second,local=s
    den=W@mass
    good=den>0
    den=np.where(good,den,np.nan)
    mu=W@first/den[:,None]
    T=(W@second.reshape(len(mass),-1)).reshape(-1,P,P)/den[:,None,None]-np.einsum("bi,bj->bij",mu,mu)
    L=(W@local.reshape(len(mass),-1)).reshape(-1,P,P)/den[:,None,None]
    return T-L,L

def fit_safe(C):
    if not np.isfinite(C).all():return np.full((3,6,3),np.nan),np.full((3,4),np.nan)
    return fit_cov(C)

def interval(a,blocks):
    a=np.asarray(a);v=a[1:][np.isfinite(a[1:])]
    lo=hi=np.nan
    if blocks>=8 and np.isfinite(a[0]) and len(v)>=.95*BOOT:
        lo,hi=np.quantile(v,[.025,.975])
    return dict(estimate=a[0],lo=lo,hi=hi,valid_bootstrap=len(v),blocks=blocks,
        status="conditional_block_interval" if np.isfinite(lo) else ("descriptive" if np.isfinite(a[0]) else "rank_or_support_gate"))

def estimates(f,z):
    block=B.R.block(f);u=f.user_id.astype(str).to_numpy();geo=f[["latitude","longitude"]].to_numpy(float)
    rg=f.range_state.to_numpy();union=np.unique(block)
    rng=np.random.default_rng(SEED)
    W=np.vstack([np.ones(len(union)),rng.multinomial(len(union),np.full(len(union),1/len(union)),size=BOOT)])
    out={k:[] for k in ("slopes","variance","support")}
    for degree in (1,5):
        c=cells(geo,degree)
        for weight in WEIGHTS:
            cov=[];ns=[]
            for state in RANGES:
                take=rg==state;nb=len(np.unique(block[take]));ns.append(nb)
                w=clock.weights(u[take],weight)
                a=block_stats(z[take],c[take],block[take],w,union)
                cv=covariances(a,W)
                np.testing.assert_allclose(sum(v[0] for v in cv),((z[take]-w@z[take])*w[:,None]).T@(z[take]-w@z[take]),atol=1e-9)
                vals=[]
                for level,C in zip(LEVELS,cv):
                    fit=[fit_safe(v) for v in C]
                    beta=np.stack([a[0] for a in fit]);r2=np.stack([a[1] for a in fit])
                    vals.append((beta,r2))
                    out["support"].append(dict(degree=degree,weight=weight,range_state=state,level=level,
                        records=int(take.sum()),observers=len(set(u[take])),cells=len(np.unique(c[take],axis=0)),blocks=nb,
                        trait_trace=float(np.trace(C[0,-3:,-3:])),rank_complete=int(np.isfinite(r2[:,2]).all(1).sum())))
                cov.append(vals)
            for j,level in enumerate(LEVELS):
                a,b=cov[0][j],cov[1][j]
                for state,(beta,r2),nb in zip(RANGES+("introduced_minus_native",),(a,b,(b[0]-a[0],b[1]-a[1])),ns+[min(ns)]):
                    prefix=dict(degree=degree,weight=weight,level=level,range_state=state)
                    for k,mode in enumerate(MODES):
                        axes=AXES if k<2 else tuple("annual_"+x for x in AXES)+tuple("deviation_"+x for x in AXES)
                        for i,axis in enumerate(axes):
                            for t,trait in enumerate(TRAITS):
                                out["slopes"].append(dict(**prefix,model=mode,axis=axis,trait=trait,**interval(beta[:,k,i,t],nb)))
                    for mode,v in zip(MODES+("monthly_minus_annual","increment_deviation_over_annual"),
                        (r2[:,0],r2[:,1],r2[:,2],r2[:,1]-r2[:,0],r2[:,2]-r2[:,0])):
                        for t,trait in enumerate(("joint",)+TRAITS):
                            out["variance"].append(dict(**prefix,model=mode,trait=trait,**interval(v[:,t],nb)))
    return out

def full_coefficients(C):
    beta,r2=fit_cov(C)
    if not np.isfinite(r2).all():raise ValueError("focal predictor rank")
    N=C[NX:NX+NC,NX:NX+NC]
    Ni=standard_pinv(N)
    ny=C[NX:NX+NC,-3:]
    nx=C[NX:NX+NC,:NX]
    trans=(np.vstack([np.eye(3),np.zeros((3,3))]),np.vstack([np.eye(3),np.eye(3)]),np.eye(6))
    out=[np.vstack([np.zeros((NX,NY)),Ni@ny])]
    for k,T in enumerate(trans):
        b=T@beta[k,:T.shape[1]]
        out.append(np.vstack([b,Ni@(ny-nx@b)]))
    return np.stack(out)

def score_cov(C,coef):
    y=C[-3:,-3:];X=C[:-3,:-3];xy=C[:-3,-3:]
    v=np.stack([np.diag(y-2*b.T@xy+b.T@X@b) for b in coef])
    if v.min()<-1e-8:raise ValueError("negative squared loss")
    return np.column_stack([v.sum(1),v])

def holdouts(f,z):
    block=B.R.block(f);u=f.user_id.astype(str).to_numpy();rg=f.range_state.to_numpy()
    geo=f[["latitude","longitude"]].to_numpy(float);fold=clock.W.folds(geo);half=B.E.obs_fold(u)
    scores=[];support=[]
    for degree in (1,5):
        c=cells(geo,degree)
        for weight in WEIGHTS:
            for sr,dr in (("native","native"),("native","introduced"),("introduced","introduced")):
                saved={}
                for k in np.unique(fold):
                    for h in (0,1):
                        te=(rg==dr)&(fold==k)&(half==h)
                        tb=np.unique(block[te])
                        tr=(rg==sr)&(fold!=k)&(half!=h)&~np.isin(block,tb)
                        ok=len(set(u[tr]))>=20 and len(np.unique(block[tr]))>=2
                        assert not set(u[tr])&set(u[te]) and not set(block[tr])&set(block[te])
                        if ok:
                            try: coef=full_coefficients(within(z[tr],c[tr],clock.weights(u[tr],weight)))
                            except (ValueError,np.linalg.LinAlgError):ok=False
                        for b in tb:
                            take=te&(block==b);n=int(take.sum());nobs=len(set(u[take]))
                            if not ok or n<20 or nobs<8:continue
                            C=within(z[take],c[take],clock.weights(u[take],weight))
                            if np.trace(C[-3:,-3:])<=1e-10:continue
                            loss=score_cov(C,coef)
                            assert h not in saved.get(int(b),{})
                            saved.setdefault(int(b),{})[h]=(loss,n)
                both=[v for v in saved.values() if len(v)==2]
                nb=len(both);nt=sum(sum(v[h][1] for h in (0,1)) for v in both)
                support.append(dict(degree=degree,weight=weight,train_range=sr,test_range=dr,
                    target_records=int((rg==dr).sum()),eligible_records=nt,blocks_total=len(np.unique(block[rg==dr])),
                    blocks_any_half=len(saved),blocks_both_halves=nb))
                if nb:
                    a=np.stack([(v[0][0]+v[1][0])/2 for v in both])
                    # paired, fixed-prediction block bootstrap
                    rng=np.random.default_rng(SEED)
                    ix=rng.integers(0,nb,size=(BOOT,nb))
                    m=np.vstack([a.mean(0)[None,:,:],a[ix].mean(1)])
                else:m=np.full((BOOT+1,4,4),np.nan)
                for mode,v in zip(PRED+("gain_annual_over_nuisance","gain_monthly_over_nuisance",
                    "gain_monthly_over_annual","gain_deviation_over_annual"),
                    tuple(m[:,j] for j in range(4))+(m[:,0]-m[:,1],m[:,0]-m[:,2],m[:,1]-m[:,2],m[:,1]-m[:,3])):
                    for j,trait in enumerate(("joint",)+TRAITS):
                        scores.append(dict(degree=degree,weight=weight,train_range=sr,test_range=dr,model_or_gain=mode,
                            trait=trait,**interval(v[:,j],nb)))
    return scores,support

def self_test():
    rng=np.random.default_rng(7);z=rng.normal(size=(200,P));z[:,-3:]=z[:,3:6]+.2*rng.normal(size=(200,3))
    c=np.column_stack([np.repeat(np.arange(20),10),np.zeros(200)]);block=c[:,0]//5;w=np.ones(200)/200
    C=within(z,c,w);coef=full_coefficients(C);loss=score_cov(C,coef)
    beta,r2=fit_cov(C);assert loss[3,0]<loss[1,0] and np.all(r2[2,1:]>.85)
    cov=covariances(block_stats(z,c,block,w,np.unique(block)),np.ones((1,4)))
    np.testing.assert_allclose(cov[1][0],C,atol=1e-12)
    np.testing.assert_allclose(cov[0][0]+C,np.cov(z,rowvar=False,bias=True),atol=1e-12)
    print("PASS S1 identical estimator, block covariance and contrast loss")

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    sn,si=B.load(sp);f=pd.concat([sn,si],ignore_index=True)
    assert (len(sn),len(si))==B.F.COUNTS[sp] and f.obs_id.is_unique
    assert set(COLS)==set(B.R.cols()),"TRAIT_MAPPING_CHANGED"
    x,m,ok,pos=clock.build_climate(f)
    assert ok.all(),"EXACT_MONTHLY_COHORT_CHANGED"
    z=frame_values(f,x,m)
    out=estimates(f,z)
    out["heldout_scores"],out["heldout_support"]=holdouts(f,z)
    OUT.mkdir(parents=True,exist_ok=False)
    for k,rows in out.items():
        d=pd.DataFrame(rows);d["species"]=sp
        assert not set(d)&{"obs_id","user_id","latitude","longitude","block","cell"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k=="heldout_scores":print(d[(d.degree==1)&(d.weight=="record")&(d.trait=="joint")].to_string(index=False),flush=True)
        if k=="slopes":print(d[(d.degree==1)&(d.weight=="record")&(d.level=="within_cell")&(d.axis=="deviation_prec")&(d.trait=="angle")].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,counts=[len(sn),len(si)],S1_scale=[v.tolist() for v in SC],
        bootstrap=BOOT,source_S1_artifact=16376480521,aggregate_only=True,estimand="matched cross-sectional covariance and heldout centered within-cell contrast prediction"),indent=2)+"\n")
if __name__=="__main__":main()
