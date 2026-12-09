"""Continuous counterpart of the original 27-category spatial softmax field.
A fixed training-only Gaussian density dictionary; conditional weights from
the original two-scale spherical Wendland/section/taxon design. Optimize the
continuous observed-data mixture likelihood, never hard component labels.
Nonconvex fit: stationarity diagnostics, NOT a global ridge gap certificate.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp,softmax,ndtr
from scipy.optimize import minimize,check_grad
from sklearn.mixture import GaussianMixture
from analysis.v5 import v19_r2_event_probabilities as E

S,B,F,J=E.S,E.B,E.F,E.J
K=8
SEED=20261209
REG_COV=.01
CHECKPOINTS=(160,480,1200)
STATIONARITY=.02
MODELS=("mixture_constant","mixture_space","mixture_four","mixture_five")
PAIRS=E.PAIRS
EVENTS=E.EVENTS
TRAITS=B.TRAITS
METRICS=("logscore","mse","independent_minus_joint_logscore","all_marginal_brier","all_joint_pair_brier")
AXES=B.AXES
EXCESS=tuple("excess_"+e for e in EVENTS[9:])
NAMES=tuple("mean_"+t for t in TRAITS)+tuple("variance_"+t for t in TRAITS)+tuple(
    "covariance_"+TRAITS[i]+"__"+TRAITS[j] for i,j in PAIRS)+EVENTS+EXCESS

def dictionary(y,seed):
    # No climate labels, no test outcomes. Shared dictionary across all models.
    # K is fixed a priori as a modest pilot, not chosen by heldout success.
    g=GaussianMixture(n_components=K,covariance_type="full",reg_covar=REG_COV,
        n_init=2,max_iter=300,tol=1e-4,random_state=seed).fit(y)
    if not np.isfinite(g.lower_bound_) or not np.isfinite(g.covariances_).all():
        raise RuntimeError("DICTIONARY_NONFINITE")
    order=np.lexsort(g.means_.T[::-1])
    return (g.weights_[order],g.means_[order],g.covariances_[order],
        dict(converged=bool(g.converged_),iterations=int(g.n_iter_),
             lower_bound=float(g.lower_bound_),min_weight=float(g.weights_.min()),
             min_eigenvalue=float(np.linalg.eigvalsh(g.covariances_).min())))

def logdens(y,mu,c):
    out=np.empty((len(y),len(mu)));marg=np.empty((len(y),len(mu),3))
    for k,(m,v) in enumerate(zip(mu,c)):
        l=np.linalg.cholesky(v);e=y-m
        u=np.linalg.solve(l,e.T).T
        out[:,k]=-.5*(3*np.log(2*np.pi)+2*np.log(np.diag(l)).sum()+(u*u).sum(1))
        var=np.diag(v)
        marg[:,k,:]=-.5*(np.log(2*np.pi*var)+e**2/var)
    return out,marg

def fg(v,A,inv,ld,offset):
    t=v.reshape(A.shape[1],ld.shape[1])
    z=A@t+offset
    norm=logsumexp(z,axis=1)
    den=logsumexp(z+ld,axis=1)
    loss=float((norm-den).sum()+.5*np.sum((t*inv[:,None])**2))
    # Derivative is predicted mixture weight minus conditional component
    # responsibility given the continuous observed trait vector.
    p=np.exp(z-norm[:,None]);r=np.exp(z+ld-den[:,None])
    grad=A.T@(p-r)+t*inv[:,None]**2
    return loss,grad.ravel()

def fit(X,ld,offset):
    s=np.sqrt(1+.08*np.asarray(X.power(2).sum(0)).ravel())
    inv=1/s;A=X.multiply(inv).tocsr()
    n,p=A.shape
    v=np.zeros(p*ld.shape[1]);start=fg(v,A,inv,ld,offset)[0]
    last=0;initial=start;nit=0;trace=[]
    for cap in CHECKPOINTS:
        q=minimize(fg,v,args=(A,inv,ld,offset),jac=True,method="L-BFGS-B",
            options=dict(maxiter=cap-last,ftol=1e-11,gtol=1e-5,maxcor=8))
        v=q.x;nit+=q.nit;last=cap
        loss,grad=fg(v,A,inv,ld,offset)
        if not np.isfinite(loss) or not np.isfinite(grad).all() or loss>start+1e-7:
            raise RuntimeError("MIXTURE_GATE_NUMERICAL_FAILURE")
        gn=float(np.linalg.norm(grad.reshape(p,-1)*s[:,None])/np.sqrt(n))
        trace.append(dict(budget=cap,iterations=nit,loss_per_record=loss/n,
                          gradient_l2_per_sqrt_record=gn,optimizer_success=bool(q.success)))
        start=loss
        if gn<=STATIONARITY:break
    # The observed-data objective is nonconvex. This is a first-order
    # diagnostic only. Report all results, but withhold validation claims
    # for any comparison whose fit has not passed the stationary threshold.
    return v.reshape(p,-1)*inv[:,None],dict(stationary=bool(gn<=STATIONARITY),
         iterations=int(nit),loss_per_record=float(loss/n),initial_loss_per_record=float(initial/n),
         gradient_l2_per_sqrt_record=gn,trace=trace)

def predict(X,b,offset):return softmax(X@b+offset,axis=1)

def moments(p,mu,c):
    m=p@mu
    sec=np.einsum("nk,kij->nij",p,c+mu[:,:,None]*mu[:,None,:])
    cov=sec-m[:,:,None]*m[:,None,:]
    return m,cov

def comp_stats(mu,c,cut):
    ev,err=E.event_probs(mu,c,cut,True)
    raw2=c+mu[:,:,None]*mu[:,None,:]
    return ev,raw2,err

def stats(p,mu,c,ev):
    m,v=moments(p,mu,c);a=p@ev
    cross=np.column_stack([v[:,i,j] for i,j in PAIRS])
    ex=[];k=9
    for i,j in PAIRS:
        for l in (0,2):
            for h in (0,2):
                ex.append(a[:,k]-a[:,3*i+l]*a[:,3*j+h]);k+=1
    return np.column_stack((m,np.diagonal(v,axis1=1,axis2=2),cross,a,*ex))

def derivative(p,beta,mu,c,ev):
    """Exact change in soft mixture weights, holding component densities
    fixed. Includes full mean/variance/covariance and event probabilities."""
    dp=p*(beta-(p*beta).sum(1,keepdims=True))
    m=p@mu;dm=dp@mu
    second=np.einsum("nk,kij->nij",dp,c+mu[:,:,None]*mu[:,None,:])
    dc=second-dm[:,:,None]*m[:,None,:]-m[:,:,None]*dm[:,None,:]
    a=p@ev;da=dp@ev;ex=[];k=9
    for i,j in PAIRS:
        for l in (0,2):
            for h in (0,2):
                ex.append(da[:,k]-da[:,3*i+l]*a[:,3*j+h]-a[:,3*i+l]*da[:,3*j+h]);k+=1
    return np.column_stack((dm,np.diagonal(dc,axis1=1,axis2=2),
                           np.column_stack([dc[:,i,j] for i,j in PAIRS]),da,*ex))

def loss(p,ld,lm,y,obs,mu,c,ev):
    lp=np.log(np.maximum(p,1e-300))
    joint=logsumexp(lp+ld,axis=1)
    ind=logsumexp(lp[:,:,None]+lm,axis=1).sum(1)
    pm=p@ev
    b=(pm-obs)**2
    return np.column_stack((-joint,np.mean((y-p@mu)**2,axis=1),joint-ind,
                            b[:,:9].mean(1),b[:,9:].mean(1))),pm,b

def self_test():
    from scipy import sparse
    rng=np.random.default_rng(38)
    # Continuous synthetic mixture: known opposite logistic changes in weights.
    n=4000;x=rng.uniform(-2,2,n);X=sparse.csr_matrix(np.column_stack((np.ones(n),x)))
    m=np.array([[-1.,-.8,0.],[1.,.8,0.]])
    c=np.stack((np.eye(3)*.3,np.eye(3)*.3))
    p=softmax(np.column_stack((x,-x)),axis=1)
    lab=(rng.random(n)>=p[:,0]).astype(int)
    y=m[lab]+rng.normal(size=(n,3))*np.sqrt(.3)
    ld,lm=logdens(y,m,c);off=np.log(np.array([.5,.5]));inv=np.ones(2)
    v=rng.normal(scale=.1,size=4)
    assert check_grad(lambda v:fg(v,X[:200],inv,ld[:200],off)[0],lambda v:fg(v,X[:200],inv,ld[:200],off)[1],v)<3e-5
    b,di=fit(X[:2000],ld[:2000],off)
    q=predict(X[2000:],b,off);assert np.corrcoef(q[:,0],x[2000:])[0,1]>.9
    cut=np.array([[-.8,-.8,-.8],[.8,.8,.8]])
    ev,_,_=comp_stats(m,c,cut);obs=E.event_observed(y[2000:],cut)
    ll,_,_=loss(q,ld[2000:],lm[2000:],y[2000:],obs,m,c,ev)
    ll0,_,_=loss(np.full_like(q,.5),ld[2000:],lm[2000:],y[2000:],obs,m,c,ev)
    assert ll[:,0].mean()<ll0[:,0].mean()-.1
    beta=np.broadcast_to(b[1],q.shape)
    ds=derivative(q,beta,m,c,ev)
    eps=1e-5;eta=np.log(q)
    delta=(stats(softmax(eta+eps*beta,axis=1),m,c,ev)-stats(softmax(eta-eps*beta,axis=1),m,c,ev))/(2*eps)
    np.testing.assert_allclose(ds,delta,atol=2e-7)
    np.testing.assert_allclose(ds[:,9:18].reshape(len(q),3,3).sum(-1),0,atol=1e-12)
    _,v=moments(q,m,c);assert np.linalg.eigvalsh(v).min()>0
    # One-component case exactly reduces to a Gaussian density.
    ld1,lm1=logdens(y[:10],m[:1],c[:1])
    ev1,_,_=comp_stats(m[:1],c[:1],cut)
    l,_,_=loss(np.ones((10,1)),ld1,lm1,y[:10],E.event_observed(y[:10],cut),m[:1],c[:1],ev1)
    np.testing.assert_allclose(l[:,0],-ld1[:,0])
    print("PASS continuous mixture likelihood gradient, heldout signal, Gaussian reduction, exact probability derivatives and normalization",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out","baseline1","baseline2","atlas"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    yraw=d[list(B.PHENOTYPE)].to_numpy(float)
    g,keys=pd.factorize(d.accepted_key,sort=True)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    sections=S.resolve(raw,list(keys),dict(zip(table.species,table.scheme+":"+table.section)))
    geo=d[["latitude","longitude"]].to_numpy(float)
    X0,X5,info=J.hierarchy_design(geo,g,x,sections)
    rad=list(AXES).index("radiation");base=info["base"]
    keep=np.ones(X5.shape[1],bool)
    keep[base+rad]=False;keep[base+5+rad]=False
    keep[base+10+np.arange(info["groups"])*5+rad]=False
    if info["sections"]:
        keep[info["section_slope_start"]+np.arange(info["sections"])*5+rad]=False
    X4=X5[:,keep].tocsr()
    fold=F.folds(geo);agg=E.Aggregate(g,F.block(geo),J.section_clusters(g,sections))
    diagnostics=[];dictrows=[];components=[];cuts=[]
    for k in range(F.NFOLD):
        tr=fold!=k;te=~tr
        cy,sy=S.train_scale(yraw,g,tr);y=(yraw-cy)/sy
        cut=E.quantiles(y,g,tr)
        for j,t in enumerate(TRAITS):
            cuts.append(dict(fold=k,trait=t,low=float(cut[0,j]*sy[j]+cy[j]),high=float(cut[1,j]*sy[j]+cy[j])))
        w,mu,c,di=dictionary(y[tr],SEED+k);dictrows.append(dict(fold=k,**di))
        # Component labels are arbitrary and fold-specific; publish only aggregate shapes.
        for j in range(K):
            components.append(dict(fold=k,component=j,weight=float(w[j]),
                **{t+"_mean":float(mu[j,h]) for h,t in enumerate(TRAITS)},
                **{t+"_sd":float(np.sqrt(c[j,h,h])) for h,t in enumerate(TRAITS)}))
        offset=np.log(w);ld,lm=logdens(y,mu,c)
        ev,_,_=comp_stats(mu,c,cut);obs=E.event_observed(y[te],cut)
        vals={};briers={}
        agg.add("observed",te,obs)
        for model,X in zip(MODELS,(None,X0,X4,X5)):
            if X is None:
                p=np.broadcast_to(w,(te.sum(),K))
            else:
                coef,di=fit(X[tr],ld[tr],offset)
                diagnostics.append(dict(fold=k,model=model,**di))
                p=predict(X[te],coef,offset)
                print("gate",k,model,"stationary",di["stationary"],"gradient",di["gradient_l2_per_sqrt_record"],flush=True)
                if model in ("mixture_four","mixture_five"):
                    if model=="mixture_four":
                        b=np.zeros((X5.shape[1],K));b[keep]=coef
                    else:b=coef
                    sc=info["section_codes"][te];mapped=sc>=0
                    for lev in ("within","among"):
                        for j,axis in enumerate(AXES):
                            if model=="mixture_four" and j==rad:continue
                            if lev=="within":
                                beta=b[base+j]+.35*b[base+10+g[te]*5+j]
                                if info["sections"]:
                                    beta[mapped]+=.35*b[info["section_slope_start"]+sc[mapped]*5+j]
                            else:beta=np.broadcast_to(b[base+5+j],p.shape)
                            v=derivative(p,beta,mu,c,ev)
                            # Trait moments on common full-native reference units;
                            # probability derivatives remain in probability units.
                            factor=sy/sd[5:]
                            v[:,:3]*=factor;v[:,3:6]*=factor**2
                            v[:,6:9]*=np.array([factor[i]*factor[j] for i,j in PAIRS])
                            agg.add(("slope",model,lev,axis),te,v)
            np.testing.assert_allclose(p.sum(1),1,atol=1e-10)
            v,pm,br=loss(p,ld[te],lm[te],y[te],obs,mu,c,ev)
            vals[model]=v;briers[model]=br
            agg.add(("score",model),te,v);agg.add(("prob",model),te,pm)
            agg.add(("brier",model),te,br);agg.add(("cal",model),te,pm-obs)
        for left,right in (("mixture_constant","mixture_space"),("mixture_space","mixture_four"),
                           ("mixture_space","mixture_five"),("mixture_four","mixture_five")):
            tag=left+"_minus_"+right
            agg.add(("gain",tag),te,vals[left]-vals[right])
            agg.add(("event_gain",tag),te,briers[left]-briers[right])
        print("fold complete",k,"dictionary convergence",dictrows[-1]["converged"],flush=True)
    certified=all(z["stationary"] for z in diagnostics) and all(z["converged"] for z in dictrows)
    rows=[];freq=[];slopes=[]
    for m in MODELS:
        rows+=agg.rows(("score",m),[dict(model=m,metric=k) for k in METRICS])
        for key,name in (("prob","frequency"),("brier","brier"),("cal","calibration_error")):
            freq+=agg.rows((key,m),[dict(model=m,event=e,metric=name) for e in EVENTS])
    freq+=agg.rows("observed",[dict(model="observed",event=e,metric="frequency") for e in EVENTS])
    for left,right in (("mixture_constant","mixture_space"),("mixture_space","mixture_four"),
                       ("mixture_space","mixture_five"),("mixture_four","mixture_five")):
        tag=left+"_minus_"+right
        rows+=agg.rows(("gain",tag),[dict(model=tag,metric=k) for k in METRICS])
        freq+=agg.rows(("event_gain",tag),[dict(model=tag,event=e,metric="brier_gain") for e in EVENTS])
    for m in ("mixture_four","mixture_five"):
        for lev in ("within","among"):
            for axis in AXES:
                if m=="mixture_four" and axis=="radiation":continue
                slopes+=agg.rows(("slope",m,lev,axis),[dict(model=m,level=lev,axis=axis,endpoint=t) for t in NAMES])
    # Same fold/unit benchmark (aggregate-only, NOT paired inference).
    g1=pd.read_csv(a.baseline1/"heldout_scores.csv");g2=pd.read_csv(a.baseline2/"heldout_scores.csv")
    ga=pd.concat((g1[g1.model=="M0"],g2[g2.model.isin(("M1","M2","M3"))]))
    ga=ga[ga.metric.isin(("logscore","mse","independent_minus_joint_logscore"))][["weight","model","metric","estimate"]]
    old=pd.read_csv(a.atlas/"training_cutpoints.csv")
    new=pd.DataFrame(cuts)
    check=new.merge(old,on=["fold","trait"],suffixes=("_new","_old"),validate="one_to_one")
    assert len(check)==len(old)==9
    for k in ("low","high"):np.testing.assert_allclose(check[k+"_new"],check[k+"_old"],atol=1e-8,rtol=1e-8)
    a.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("heldout_scores",pd.DataFrame(rows)),("event_probabilities",pd.DataFrame(freq)),
                    ("R2_derivatives",pd.DataFrame(slopes)),("dictionary_diagnostics",pd.DataFrame(dictrows)),
                    ("component_shapes",pd.DataFrame(components)),("gate_diagnostics",pd.DataFrame(diagnostics)),
                    ("training_cutpoints",new),("gaussian_baseline_aggregate",ga)):
        df.to_csv(a.out/(name+".csv"),index=False)
    print("PASS exact atlas training cutpoints",flush=True)
    print("all first-order/dictionary criteria",certified,flush=True)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    print("Gaussian aggregate comparator\n"+ga.to_string(index=False),flush=True)
    sf=pd.DataFrame(slopes)
    print("all marginal probability slopes\n"+sf[(sf.weight=="equal_group") & sf.endpoint.isin(EVENTS[:9])].to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE" if certified else "DIAGNOSTIC_ONLY",records=len(d),taxa=len(keys),K=K,
        dictionary="train-only full-covariance GMM, fixed across spatial/climate gates within each fold",
        regularization="original unit ridge on scaled design; fixed dictionary reg_covar .01",
        gate="continuous observed-data likelihood, not hard labels, nonconvex",
        all_stationary=all(z["stationary"] for z in diagnostics),all_dictionary_converged=all(z["converged"] for z in dictrows),
        stationarity_threshold=STATIONARITY,not_global_optimality_certificate=True,
        folds="original spatial folds; transductive covariate frame and fixed section/taxon design",
        probabilities="continuous density event integrals with exact atlas cutpoints",
        gaussian_comparison="aggregate same-fold values only, no paired uncertainty",
        intervals="conditional crossed evaluation resampling, not refit or multiple-testing inference",
        component_labels="fold-specific latent density components; not biological morphs",
        no_new_p_values=True,aggregate_only=True,part2="NOT FIT")
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
