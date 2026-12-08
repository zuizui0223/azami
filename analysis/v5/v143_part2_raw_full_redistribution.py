"""Raw R4 conditional representation and actual native-HDR sensitivity."""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import PerfectSeparationError
from scipy.special import expit
from scipy.stats import t,f
from scipy.spatial import cKDTree
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import part2_matched_continuous as r

MODES=("records","observer_balanced","local_density_balanced")
TRAITS=raw.TRAITS

def both_classes(g,lab,mask):
    keep=mask.copy()
    for k in np.unique(g[keep]):
        ix=keep&(g==k)
        if len(np.unique(lab[ix]))!=2:keep[ix]=False
    return keep

def conditional(z,y,g,blocks,users,w):
    """Fixed stratum intercepts; 3 linear and 3 quadratic terms.
    Scale columns numerically only; return coefficients in native SD units.
    """
    _,ix=np.unique(g,return_inverse=True)
    ng=ix.max()+1;N=len(y)
    X=np.column_stack([z,z*z,np.eye(ng)[ix]])
    w=w/w.mean()
    sc=np.sqrt(np.average(X*X,weights=w,axis=0))
    if np.any(sc<=1e-12):raise ValueError("constant design")
    X=X/sc
    if np.linalg.matrix_rank(X)<X.shape[1] or N<=X.shape[1]:raise ValueError("rank")
    fit=sm.GLM(y,X,family=sm.families.Binomial(),freq_weights=w).fit(maxiter=100,tol=1e-9)
    if not fit.converged or not np.isfinite(fit.params).all():raise ValueError("nonconvergence")
    p=expit(X@fit.params)
    H=X.T@((w*p*(1-p))[:,None]*X)
    if np.linalg.cond(H)>1e12:raise ValueError("ill-conditioned information")
    inv=np.linalg.inv(H);score=X*(w*(y-p))[:,None]
    m1,g1=raw.meat(score,blocks);m2,g2=raw.meat(score,users)
    m3,g3=raw.meat(score,pd.MultiIndex.from_arrays([blocks,users]))
    beta=fit.params[:6]/sc[:6]
    cov=None;df=min(g1,g2)-1
    if min(g1,g2)>=10 and g3>=2:
        cf=(N-1)/(N-X.shape[1])
        V=inv@(cf*(g1/(g1-1)*m1+g2/(g2-1)*m2-g3/(g3-1)*m3))@inv
        V=V[:6,:6]/np.outer(sc[:6],sc[:6]);V=(V+V.T)/2
        if np.isfinite(V).all() and np.linalg.eigvalsh(V).min()>=-1e-12:cov=V
    return beta,cov,df

def curves(sp,definition,subset,frame,z,lab,g,native,center,scale,out):
    modes=raw.weights(frame);nb=len(np.unique(raw.block(frame)));nu=frame.user_id.nunique()
    counts=np.bincount(lab,minlength=2);ng=len(np.unique(g))
    allow=min(counts)>=20 and ng>=3 and len(frame)>=60
    for mode in MODES:
        meta=dict(species=sp,definition=definition,subset=subset,weight=mode,records=len(frame),
                  analogous=int(counts[0]),novel=int(counts[1]),blocks=nb,observers=nu,strata=ng)
        coef=cov=None;df=None;status="insufficient_support"
        if allow:
            try:
                coef,cov,df=conditional(z,lab,g,raw.block(frame),frame.user_id.to_numpy(),modes[mode])
                status="estimated" if cov is not None and subset=="all_local" and mode=="records" else "descriptive"
            except (ValueError,np.linalg.LinAlgError,RuntimeError,PerfectSeparationError) as e:
                status="model_failed_"+type(e).__name__
        infer=coef is not None and cov is not None and subset=="all_local" and mode=="records"
        for j,tr in enumerate(TRAITS):
            ix=[j,j+3]
            row=dict(**meta,trait=tr,status=status)
            if infer:
                V=cov[np.ix_(ix,ix)];b=coef[ix]
                if np.linalg.eigvalsh(V).min()>1e-12:
                    F=float(b@np.linalg.solve(V,b)/2)
                    row.update(F=F,df=df,p=float(f.sf(F,2,df)))
                else:row["status"]="nonpositive_trait_covariance"
            out["trait_tests"].append(row)
            for k,term in zip(ix,("linear","quadratic")):
                rr=dict(**meta,trait=tr,term=term,status=status)
                if coef is not None:rr["beta"]=coef[k]
                if infer and cov[k,k]>1e-12:
                    se=np.sqrt(cov[k,k]);crit=t.ppf(.975,df)
                    rr.update(se=se,df=df,p=2*t.sf(abs(coef[k]/se),df),lo=coef[k]-crit*se,hi=coef[k]+crit*se)
                out["curve_coefficients"].append(rr)
            if coef is not None:
                for val in np.linspace(*np.quantile(native[:,j],[.05,.95]),101):
                    v=(val-center[j])/scale[j];a=np.array([v,v*v]);L=float(a@coef[ix])
                    rr=dict(**meta,trait=tr,value=val,native_z=v,log_relative_odds=L,
                            relative_odds=float(np.exp(L)) if abs(L)<700 else np.nan)
                    if infer:
                        se=np.sqrt(max(float(a@cov[np.ix_(ix,ix)]@a),0))
                        crit=t.ppf(.975,df);rr.update(log_lo=L-crit*se,log_hi=L+crit*se)
                    out["curves"].append(rr)

def quintile_codes(v,cuts,lo,hi):
    rank=np.stack([np.searchsorted(cuts[:,j],v[:,j],side="right") for j in range(3)],axis=1)
    k=rank@np.array([25,5,1])
    k[np.any((v<lo)|(v>hi),axis=1)]=125
    return k

def profiles(sp,definition,subset,frame,lab,v,native,out):
    if not len(frame):return
    q20,q80=np.quantile(native,[.2,.8],axis=0)
    cuts=np.quantile(native,[.2,.4,.6,.8],axis=0)
    lo,hi=native.min(0),native.max(0)
    support=np.bincount(quintile_codes(native,cuts,lo,hi),minlength=126)>0
    support[125]=False
    code=quintile_codes(v,cuts,lo,hi);weights=raw.weights(frame)
    for (kind,name),mask in raw.masks(frame).items():
        for k in (0,1):
            ix=mask&(lab==k)
            for mode,w in weights.items():
                rr=dict(species=sp,definition=definition,subset=subset,group_type=kind,group=name,
                    novel=k,weight=mode,records=int(ix.sum()),blocks=len(np.unique(raw.block(frame)[ix])),
                    observers=frame.loc[ix,"user_id"].nunique())
                if ix.sum()>=5:
                    a=w[ix]
                    rr["joint_native_bin_support"]=np.average(support[code[ix]],weights=a)
                    for j,tr in enumerate(TRAITS):
                        x=v[ix,j];m=np.average(x,weights=a)
                        rr.update({tr+"_mean":m,tr+"_sd":np.sqrt(np.average((x-m)**2,weights=a)),
                            tr+"_low":np.average(x<q20[j],weights=a),tr+"_high":np.average(x>=q80[j],weights=a)})
                out["local_profiles"].append(rr)
        if min((mask&(lab==0)).sum(),(mask&(lab==1)).sum())>=5:
            for mode,w in weights.items():
                hs=[]
                for k in (0,1):
                    ix=mask&(lab==k);a=np.bincount(code[ix],weights=w[ix],minlength=126);hs.append(a/a.sum())
                gain=np.maximum(hs[1]-hs[0],0)
                out["joint_gains"].append(dict(species=sp,definition=definition,subset=subset,group_type=kind,group=name,
                    weight=mode,total_positive_gain=gain.sum(),native_supported_gain=gain[support].sum(),
                    outside_support_gain=gain[~support].sum(),native_supported_gain_fraction=
                    gain[support].sum()/gain.sum() if gain.sum()>0 else np.nan))

def analogue(a,b):
    """Original continuous RMS/per-axis climate tolerance, many-to-many support.
    Unique climate vectors accelerate lookup only; every record gets a label.
    """
    b=np.unique(b,axis=0);tree=cKDTree(b);rad=r.CALIPER*np.sqrt(a.shape[1])
    ds,idx=tree.query(a,k=1)
    ok=(ds<=rad+1e-10)&(np.max(abs(a-b[idx]),axis=1)<=r.MAX_AXIS+1e-10)
    for j in np.flatnonzero((ds<=rad+1e-10)&~ok):
        near=tree.query_ball_point(a[j],rad+1e-10)
        ok[j]=bool(len(near) and np.any(np.max(abs(b[near]-a[j]),axis=1)<=r.MAX_AXIS+1e-10))
    return ok

def same_climate(sp,sn,si,ca,cb,out):
    for state,frame,mask in (("native",sn,analogue(ca,cb)),("introduced",si,analogue(cb,ca))):
        v=frame[raw.cols()].to_numpy(float)
        for status,k in (("shared_climate_support",mask),("outside_support",~mask)):
            for j,tr in enumerate(TRAITS):
                rr=dict(species=sp,range=state,support=status,trait=tr,records=int(k.sum()),
                    blocks=len(np.unique(raw.block(frame)[k])))
                if k.sum()>=5:
                    p=np.quantile(v[k,j],[.1,.5,.9]);rr.update(mean=v[k,j].mean(),sd=v[k,j].std(),median=p[1],central80_width=p[2]-p[0])
                out["same_climate"].append(rr)

def analyze(sp,sn,si,lab,alt,inside,ca,cb,out):
    native=sn[raw.cols()].to_numpy(float);v=si[raw.cols()].to_numpy(float)
    center=np.median(native,axis=0);scale=native.std(0)
    assert np.all(scale>0)
    z=(v-center)/scale
    g=np.array([f"{a}:{b}" for a,b in zip(raw.region(si),raw.block(si))])
    for definition,ll in (("raw_core95",lab),("raw_density_surplus",alt)):
        initial=both_classes(g,ll,raw.local_support(si,ll)&(ll>=0))
        for subset,keep0 in (("all_local",initial),("native_HDR_local",initial&inside)):
            keep=both_classes(g,ll,keep0)
            fr=si.loc[keep].copy()
            curves(sp,definition,subset,fr,z[keep],ll[keep],g[keep],native,center,scale,out)
            profiles(sp,definition,subset,fr,ll[keep],v[keep],native,out)
    same_climate(sp,sn,si,ca,cb,out)

def self_test():
    rng=np.random.default_rng(35)
    N=600;g=np.repeat(np.arange(12),50);users=np.tile(np.arange(50),12)
    z=rng.normal(size=(N,3));p=expit(.4*z[:,0]-.2*z[:,1]**2)
    y=rng.binomial(1,p)
    b,V,df=conditional(z,y,g,g,users,np.ones(N))
    assert len(b)==6 and np.isfinite(b).all() and df==11
    a=np.zeros((2,5));a[1]=3
    assert np.array_equal(analogue(a,np.zeros((1,5))),[True,False])
    cuts=np.tile(np.arange(1,5)[:,None],(1,3))
    assert np.array_equal(quintile_codes(np.array([[0,0,0],[5,5,5],[6,0,0]]),cuts,np.zeros(3),np.full(3,5)),[0,124,125])
