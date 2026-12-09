"""V19 R2 continuous Gaussian event probability atlas.
Replay M0-M3 on exact original support; event probabilities are integrals of
the continuous predictive density, not a categorical response model.
Analytic marginal and joint event derivatives separate mean, predictive
scale, predictive dependence. Held-out probability scores use train-only cuts.
All uncertainty is conditional on fits; no new significance tests.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from numpy.polynomial.legendre import leggauss
from analysis.v5 import v19_wendland_distribution_stage2 as Q
S,B,F,J=Q.S,Q.B,Q.F,Q.J
MODELS=("M0","M1","M2","M3")
TRAITS=B.TRAITS
PAIRS=Q.PAIRS
AXES=B.AXES
TAILS=("low","middle","high")
EVENTS=tuple(t+"_"+k for t in TRAITS for k in TAILS)+tuple(
    TRAITS[i]+"_"+a+"__"+TRAITS[j]+"_"+b
    for i,j in PAIRS for a in ("low","high") for b in ("low","high"))
SIGNS=(1.,-1.)
COMPONENTS=("M1_mean","M3_mean","M3_scale","M3_correlation","M3_total")
SEED=20261209
BOOT=999
Z,W=leggauss(32)
Z64,W64=leggauss(64)

def phi(x):return np.exp(-.5*x*x)/np.sqrt(2*np.pi)

def bvn(a,b,r,rule=(Z,W)):
    """Plackett integral with r=sin(theta), smooth bounded quadrature.
    Vectorized in blocks of events; no stochastic integration."""
    assert np.all(np.abs(r)<1)
    z,w=rule;theta=np.arcsin(r)
    out=ndtr(a)*ndtr(b)
    for k,v in zip(z,w):
        t=theta*(k+1)/2
        s=np.sin(t);c=np.cos(t)
        # Stable equivalent of a^2 - 2*r*a*b + b^2.
        expo=-.5*(a*a+((b-s*a)/c)**2)
        out+=theta*v*np.exp(expo)/(4*np.pi)
    lo=np.maximum(0.,ndtr(a)+ndtr(b)-1.);hi=np.minimum(ndtr(a),ndtr(b))
    if np.any(out<lo-2e-6) or np.any(out>hi+2e-6):
        raise RuntimeError("BIVARIATE_QUADRATURE_BOUNDS")
    return np.clip(out,lo,hi)

def bvn_grad(a,b,r):
    s=np.sqrt(1-r*r)
    return (phi(a)*ndtr((b-r*a)/s),phi(b)*ndtr((a-r*b)/s),
            np.exp(-.5*(a*a+((b-r*a)/s)**2))/(2*np.pi*s))

def corr_from_cov(c):
    sd=np.sqrt(np.diagonal(c,axis1=-2,axis2=-1))
    rr=c/sd[...,None]/sd[...,None,:]
    return sd,rr

def quantiles(y,g,train):
    """Common native equal-taxon empirical q20 and q80 from outer training
    only; one observed trait cut per fold, not tuned by climate/model."""
    yy=y[train];gg=g[train]
    w=1/np.bincount(gg)[gg];w=w/w.sum()
    cut=np.empty((2,3))
    for j in range(3):
        ix=np.argsort(yy[:,j],kind="stable")
        cut[:,j]=yy[ix[np.searchsorted(np.cumsum(w[ix]),[.2,.8])],j]
    if np.any(cut[1]<=cut[0]):raise RuntimeError("DEGENERATE_TAIL_CUTS")
    return cut

def signed_z(mu,sd,cut):
    return np.stack(((cut[0]-mu)/sd,(mu-cut[1])/sd),axis=-1)

def margins(p):
    return np.stack((p[:,:,0],1-p[:,:,0]-p[:,:,1],p[:,:,1]),axis=-1).reshape(len(p),9)

def event_probs(mu,c,cut,check=False):
    sd,r=corr_from_cov(c)
    z=signed_z(mu,sd,cut)
    p=ndtr(z)
    marg=margins(p)
    cols=[marg]
    max_error=0.
    for i,j in PAIRS:
        for a,sa in enumerate(SIGNS):
            for b,sb in enumerate(SIGNS):
                ri=sa*sb*r[:,i,j]
                v=bvn(z[:,i,a],z[:,j,b],ri)
                cols.append(v[:,None])
                if check:
                    vv=bvn(z[:,i,a],z[:,j,b],ri,(Z64,W64))
                    max_error=max(max_error,float(np.max(np.abs(v-vv))))
    if max_error>2e-6:raise RuntimeError("BIVARIATE_QUADRATURE_PRECISION "+str(max_error))
    return np.column_stack(cols),max_error

def event_observed(y,cut):
    p=np.stack((y<cut[0],y>=cut[1]),axis=-1).astype(float)
    cols=[margins(p)]
    for i,j in PAIRS:
        for a in range(2):
            for b in range(2):cols.append((p[:,i,a]*p[:,j,b])[:,None])
    return np.column_stack(cols)

def derivatives(mu,sd,r,cut,dmean,dlogsd,dcorr):
    """All event probabilities differentiated per 1 climate SD (local slope).
    dmean and dlogsd: N x 10 x 3. dcorr: N x 10 x 3 pair order.
    Each component is a partial derivative holding the other components fixed.
    """
    z=signed_z(mu,sd,cut);p=ndtr(z)
    dm=-dmean[:,:,:,None]/sd[:,None,:,None]*np.array(SIGNS)[None,None,None,:]
    ds=-z[:,None,:,:]*dlogsd[:,:,:,None]
    pm=phi(z)[:,None,:,:]*dm;ps=phi(z)[:,None,:,:]*ds
    def pack(v):
        return np.stack((v[:,:,:,0],-v.sum(-1),v[:,:,:,1]),axis=-1).reshape(len(mu),10,9)
    mean=[pack(pm)];scale=[pack(ps)];dep=[np.zeros_like(mean[0])]
    for k,(i,j) in enumerate(PAIRS):
        for a,sa in enumerate(SIGNS):
            for b,sb in enumerate(SIGNS):
                aa,bb,rr=bvn_grad(z[:,i,a],z[:,j,b],sa*sb*r[:,i,j])
                mean.append((aa[:,None]*dm[:,:,i,a]+bb[:,None]*dm[:,:,j,b])[:,:,None])
                scale.append((aa[:,None]*ds[:,:,i,a]+bb[:,None]*ds[:,:,j,b])[:,:,None])
                dep.append((rr[:,None]*sa*sb*dcorr[:,:,k])[:,:,None])
    return tuple(np.concatenate(q,axis=-1) for q in (mean,scale,dep))

def mean_slope(b,info,g,test):
    n=test.sum();h=g[test];base=info["base"]
    out=np.empty((n,10,3))
    for j in range(5):
        out[:,j]=b[base+j]+.35*b[base+10+h*5+j]
        if info["sections"]:
            sc=info["section_codes"][test];mapped=sc>=0
            out[mapped,j]+=.35*b[info["section_slope_start"]+sc[mapped]*5+j]
        out[:,5+j]=b[base+5+j]
    return out

def accum(scores,w,group,n):
    scores=np.asarray(scores,float)
    assert np.isfinite(scores).all()
    return np.column_stack([np.bincount(group,weights=w*scores[:,j],minlength=n)
                            for j in range(scores.shape[1])])

class Aggregate:
    """Identical crossed block/section-or-taxon bootstrap as stage 2.
    Accumulate sufficient statistics fold by fold; export no individual rows."""
    def __init__(self,g,blocks,cluster):
        bg=np.unique(blocks,return_inverse=True)[1];sg=np.unique(cluster,return_inverse=True)[1]
        ns=sg.max()+1;nb=bg.max()+1
        ids,self.group=np.unique(bg*ns+sg,return_inverse=True)
        self.n=len(ids)
        rng=np.random.default_rng(20261208)
        wb=np.vstack([np.ones(nb),rng.multinomial(nb,np.full(nb,1/nb),size=BOOT)])
        ws=np.vstack([np.ones(ns),rng.multinomial(ns,np.full(ns,1/ns),size=BOOT)])
        self.W=wb[:,ids//ns]*ws[:,ids%ns]
        self.weight=J.weights(g)
        self.den={m:np.bincount(self.group,weights=w,minlength=self.n) for m,w in self.weight.items()}
        self.val={}
    def add(self,key,mask,values):
        v=np.asarray(values,float).reshape(mask.sum(),-1)
        for m,w in self.weight.items():
            tag=(m,key)
            a=accum(v,w[mask],self.group[mask],self.n)
            if tag in self.val:self.val[tag]+=a
            else:self.val[tag]=a
    def rows(self,key,metadata):
        rows=[]
        for m in self.weight:
            v=self.val[m,key];assert v.shape[1]==len(metadata)
            den=self.W@self.den[m]
            for k in range(0,len(metadata),64):
                z=(self.W@v[:,k:k+64])/den[:,None]
                for j,meta in enumerate(metadata[k:k+64]):
                    rows.append(dict(weight=m,**meta,**J.interval(z[:,j])))
        return rows

def loss_normal(y,mu,c):
    e=y-mu;l=np.linalg.cholesky(c);v=np.linalg.solve(l,e[:,:,None])[:,:,0]
    return .5*(3*np.log(2*np.pi)+2*np.log(np.diagonal(l,axis1=1,axis2=2)).sum(1)+(v*v).sum(1))

def self_test():
    from scipy.stats import multivariate_normal
    rng=np.random.default_rng(9)
    for r in [-.999,-.8,0,.7,.999]:
        a=np.array([-2.,-.3,.0,.8,2.]);b=np.array([1.,-.3,.0,-.5,1.])
        p=bvn(a,b,np.full(len(a),r),(Z64,W64))
        ref=np.array([multivariate_normal.cdf([x,y],mean=[0,0],cov=[[1,r],[r,1]]) for x,y in zip(a,b)])
        np.testing.assert_allclose(p,ref,atol=1e-5)
        np.testing.assert_allclose(bvn(a,b,np.full(len(a),r)),p,atol=2e-6)
    n=60;mu=rng.normal(size=(n,3));sd=np.exp(rng.normal(scale=.2,size=(n,3)))
    u=rng.normal(size=(n,3))*.2
    r=Q.correlation(np.tanh(u)*.8)
    c=sd[:,:,None]*r*sd[:,None,:];cut=np.array([[-1.,-.8,-.9],[1.,.8,.9]])
    p,_=event_probs(mu,c,cut,True);y=event_observed(rng.normal(size=(n,3)),cut)
    np.testing.assert_allclose(p[:,:9].reshape(n,3,3).sum(-1),1)
    np.testing.assert_allclose(y[:,:9].reshape(n,3,3).sum(-1),1)
    assert (p>=-1e-10).all() and (p<=1+1e-10).all()
    # Compare analytic mean+scale+correlation derivative to finite difference.
    dm=rng.normal(size=(n,10,3))*.1;ds=rng.normal(size=(n,10,3))*.1
    dr=rng.normal(size=(n,10,3))*.1
    d=derivatives(mu,sd,r,cut,dm,ds,dr)
    eps=1e-5
    def pred(t):
        rr=r.copy()
        for k,(i,j) in enumerate(PAIRS):
            rr[:,i,j]+=t*dr[:,0,k];rr[:,j,i]=rr[:,i,j]
        s=sd*np.exp(t*ds[:,0])
        return event_probs(mu+t*dm[:,0],s[:,:,None]*rr*s[:,None,:],cut)[0]
    np.testing.assert_allclose(sum(d)[:,0],(pred(eps)-pred(-eps))/(2*eps),atol=2e-7)
    for a in d:
        np.testing.assert_allclose(a[:,:,:9].reshape(n,10,3,3).sum(-1),0,atol=1e-12)
    assert np.all(d[2][:,:,:9]==0)
    # Aggregated crossed bootstrap equals previous implementation.
    g=np.repeat(np.arange(6),10);bl=np.tile(np.arange(10),6);cl=g//2
    agg=Aggregate(g,bl,cl);v=rng.normal(size=(n,2))
    for mask in (np.arange(n)<30,np.arange(n)>=30):agg.add("test",mask,v[mask])
    rows=agg.rows("test",[dict(j=j) for j in range(2)])
    for row in rows:
        w=J.weights(g)[row["weight"]]
        ref=J.interval(J.joint_draw(v[:,row["j"]],w,bl,cl)[:,0])
        for k in ("estimate","lo","hi"):np.testing.assert_allclose(row[k],ref[k])
    print("PASS bivariate Gaussian quadrature and bounds, derivative identities, probability conservation, and crossed bootstrap replay",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out","baseline1","baseline2"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    tab=pd.read_csv(S.MAP);assert len(tab)==174 and tab.species.is_unique
    g,keys=pd.factorize(d.accepted_key,sort=True)
    sections=S.resolve(raw,list(keys),dict(zip(tab.species,tab.scheme+":"+tab.section)))
    geo=d[["latitude","longitude"]].to_numpy(float)
    _,center,scale=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/scale[:5]
    yr=d[list(B.PHENOTYPE)].to_numpy(float)
    X0,X1,info=J.hierarchy_design(geo,g,x,sections)
    u=np.column_stack((np.ones(len(d)),X1[:,info["base"]:info["base"]+10].toarray()))
    fold=F.folds(geo);agg=Aggregate(g,F.block(geo),J.section_clusters(g,sections))
    cert=[];cuts=[];max_error=0.
    for k in range(F.NFOLD):
        train=fold!=k;test=~train
        cy,sy=S.train_scale(yr,g,train);y=(yr-cy)/sy
        cut=quantiles(y,g,train)
        for j,t in enumerate(TRAITS):
            cuts.append(dict(fold=k,trait=t,low=float(cut[0,j]*sy[j]+cy[j]),high=float(cut[1,j]*sy[j]+cy[j])))
        obs=event_observed(y[test],cut)
        agg.add("observed",test,obs)
        results={};pred={};brier={}
        for m,X in (("M0",X0),("M1",X1)):
            ee=[];uu=[]
            for h in range(F.NFOLD):
                if h==k:continue
                ca=fold==h;tr=train&~ca
                b,di=S.fit(X[tr],y[tr]);cert.append(dict(fold=k,model=m,role="inner",inner=h,**di))
                ee.append(y[ca]-X[ca]@b);uu.append(u[ca])
            e=np.vstack(ee)
            b,di=S.fit(X[train],y[train]);cert.append(dict(fold=k,model=m,role="outer",inner=-1,**di))
            mu=X[test]@b
            if m=="M0":
                c=S.covariance(e);results[m]=(mu,np.broadcast_to(c,(test.sum(),3,3)))
                continue
            c,base,r,b2,b3,off,d2,d3=Q.fit_cov(np.vstack(uu),e)
            for name,dd in (("M2",d2),("M3",d3)):cert.append(dict(fold=k,model=name,role="covariance",inner=-1,**dd))
            sd,rr,c2,c3=Q.predict_cov(u[test],base,r,b2,b3,off)
            results.update(M1=(mu,np.broadcast_to(c,(test.sum(),3,3))),M2=(mu,c2),M3=(mu,c3))
            dm=mean_slope(b,info,g,test)
            ds,dr=Q.derivs(u[test],base,b2,b3,off)
            c1=results["M1"][1];sd1,r1=corr_from_cov(c1)
            dm1,_,_=derivatives(mu,sd1,r1,cut,dm,np.zeros_like(ds),np.zeros_like(dr))
            a1,a2,a3=derivatives(mu,sd,rr,cut,dm,ds,dr)
            for name,v in zip(COMPONENTS,(dm1,a1,a2,a3,a1+a2+a3)):
                agg.add("slope_"+name,test,v)
        for m,(mu,c) in results.items():
            p,err=event_probs(mu,c,cut,True);max_error=max(max_error,err)
            assert np.isfinite(p).all()
            pred[m]=p;brier[m]=(p-obs)**2
            agg.add("prob_"+m,test,p)
            agg.add("brier_"+m,test,brier[m])
            agg.add("cal_"+m,test,p-obs)
            agg.add("replay_"+m,test,np.column_stack((loss_normal(y[test],mu,c),np.mean((y[test]-mu)**2,axis=1))))
        np.testing.assert_allclose(pred["M2"][:,:9],pred["M3"][:,:9],atol=1e-12)
        for l,r in (("M0","M1"),("M1","M2"),("M2","M3"),("M0","M3")):
            v=brier[l]-brier[r];tag=l+"_minus_"+r
            agg.add("gain_"+tag,test,v)
            agg.add("gain_group_"+tag,test,np.column_stack((v[:,:9].mean(1),v[:,9:].mean(1))))
        print("fold",k,"probability atlas complete; max quadrature difference",max_error,flush=True)
    em=[dict(event=e) for e in EVENTS]
    pr=agg.rows("observed",[dict(event=e,model="observed",metric="frequency") for e in EVENTS])
    for m in MODELS:
        for key,metric in (("prob","frequency"),("brier","brier"),("cal","calibration_error")):
            pr+=agg.rows(key+"_"+m,[dict(event=e,model=m,metric=metric) for e in EVENTS])
    gains=[]
    for l,r in (("M0","M1"),("M1","M2"),("M2","M3"),("M0","M3")):
        tag=l+"_minus_"+r
        gains+=agg.rows("gain_"+tag,[dict(model=tag,event=e,metric="brier_gain") for e in EVENTS])
        gains+=agg.rows("gain_group_"+tag,[dict(model=tag,event=e,metric="brier_gain") for e in ("all_marginal","all_joint_pairs")])
    slopes=[]
    for comp in COMPONENTS:
        meta=[dict(component=comp,level=lev,axis=axis,event=e)
              for lev in ("within","among") for axis in AXES for e in EVENTS]
        slopes+=agg.rows("slope_"+comp,meta)
    replay=[]
    for m in MODELS:
        replay+=agg.rows("replay_"+m,[dict(model=m,metric=q) for q in ("logscore","mse")])
    rp=pd.DataFrame(replay)
    old1=pd.read_csv(a.baseline1/"heldout_scores.csv");old2=pd.read_csv(a.baseline2/"heldout_scores.csv")
    old=pd.concat([old1[old1.model=="M0"],old2[old2.model.isin(("M1","M2","M3"))]])
    old=old[old.metric.isin(("logscore","mse"))][["weight","model","metric","estimate"]]
    cmp=rp.merge(old,on=["weight","model","metric"],suffixes=("_new","_old"),validate="one_to_one")
    assert len(cmp)==len(old)==16
    cmp["difference"]=cmp.estimate_new-cmp.estimate_old
    if cmp.difference.abs().max()>2e-5:raise RuntimeError("STAGE1_STAGE2_REPLAY_FAILED")
    a.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("event_probabilities",pd.DataFrame(pr)),("brier_gain",pd.DataFrame(gains)),
                    ("event_probability_derivatives",pd.DataFrame(slopes)),("baseline_replay",cmp),
                    ("training_cutpoints",pd.DataFrame(cuts)),("fit_certificates",pd.DataFrame(cert))):
        df.to_csv(a.out/(name+".csv"),index=False)
    print("PASS M0-M3 16 score replay; max difference",cmp.difference.abs().max(),flush=True)
    # Log all marginal totals at both levels, and prespecified full joint atlas
    # retained in artifact. No selection using sign or interval.
    df=pd.DataFrame(slopes)
    print("marginal atlas\n"+df[(df.weight=="equal_group") & df.event.isin(EVENTS[:9]) & df.component.isin(("M1_mean","M3_total"))].to_string(index=False),flush=True)
    ga=pd.DataFrame(gains)
    print("aggregate Brier gain\n"+ga[ga.event.isin(("all_marginal","all_joint_pairs"))].to_string(index=False),flush=True)
    print("chroma component atlas\n"+df[(df.weight=="equal_group") & df.event.isin(("chroma_low","chroma_middle","chroma_high"))].to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",records=len(d),taxa=len(keys),original_runs=[48236671417,48241077521],
       score_replay_max_difference=float(cmp.difference.abs().max()),quadrature_max_difference=max_error,
       cuts="outer training equal-taxon native q20/q80; shared across models",
       events=list(EVENTS),axes=list(AXES),models=list(MODELS),components=list(COMPONENTS),
       estimand="local signed probability derivative per 1 climate SD, not a finite 1-SD contrast",
       uncertainty="conditional crossed block and section/taxon bootstrap, not refit intervals",
       covariance="predictive residual, not biological variance/correlation",
       no_new_p_values=True,aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
