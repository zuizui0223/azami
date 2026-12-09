"""V19 stage 1: continuous joint Gaussian predictive distribution pilot.
Same authenticated S1/common 3-trait cohort and fixed spherical Wendland basis.
M0 hierarchy/space; M1 adds all five within/among climate axes and deviations.
Ridge mean with fixed coefficient scales (not estimated variance components).
Cross-fitted training residual covariance for predictive calibration; not a
local biological covariance estimate. No new tests of biological significance.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import lsmr
from scipy.special import ndtr
from scipy.stats import chi2, norm
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_section_integration import resolve
from analysis.v5.part1_grid_free_sections import MAP

SEED = 20261209
GAP = 1e-4
PAIRS = ((0, 1), (0, 2), (1, 2))
MODELS = ("M0", "M1")
# Fixed common random numbers across models; no tuning on held-out scores.
rng = np.random.default_rng(SEED)
Z1, Z2 = rng.normal(size=(64,3)), rng.normal(size=(64,3))

def train_scale(y, g, train):
    a = y[train]
    h = g[train]
    n = np.bincount(h)
    w = 1/n[h]
    mu = np.average(a, axis=0, weights=w)
    sd = np.sqrt(np.average((a-mu)**2, axis=0, weights=w))
    if not np.all(np.isfinite(sd) & (sd > 1e-9)):
        raise ValueError("invalid training trait scale")
    return mu, sd

def fit(x, y):
    """Solve exactly the fixed unit-ridge objective using scaled augmented
    least squares. With a common residual Sigma and matrix-normal penalty
    tr(B Sigma^-1 B^T), these are also the joint mean MAP coefficients.
    No claim that the prior scales are learned from data.
    """
    x = sparse.csr_matrix(x, dtype=np.float64)
    y = np.asarray(y, float)
    n,p = x.shape
    s = np.sqrt(1 + np.asarray(x.power(2).sum(0)).ravel())
    inv = 1/s
    a = sparse.vstack([x.multiply(inv), sparse.diags(inv)], format="csr")
    co = np.empty((p,3))
    gaps, iterations = [], []
    for j in range(3):
        q = lsmr(a, np.r_[y[:,j],np.zeros(p)], atol=1e-9, btol=1e-9, maxiter=1600)
        co[:,j] = q[0]*inv
        grad = x.T@(x@co[:,j]-y[:,j]) + co[:,j]
        gaps.append(float(grad@grad/(2*n)))
        iterations.append(int(q[2]))
    # Strong convexity constant >=1: gradient norm bound on objective gap.
    gap = float(sum(gaps))
    if not np.isfinite(co).all() or gap > GAP:
        raise RuntimeError(f"RIDGE_OBJECTIVE_CERTIFICATE_FAILED gap={gap:.9g}")
    return co, dict(gap=gap,max_iterations=max(iterations),parameters=int(co.size))

def covariance(e):
    """Second moment of honest, held-out calibration residuals around zero.
    Captures predictive error including unmodeled geographic variability;
    cannot identify biological within-site covariance.
    """
    c = e.T@e/len(e)
    if not np.isfinite(c).all() or np.linalg.eigvalsh(c)[0] <= 1e-8:
        raise RuntimeError("INVALID_CALIBRATION_COVARIANCE")
    return c

def logscore(e, c):
    l = np.linalg.cholesky(c)
    z = np.linalg.solve(l, e.T).T
    return .5*(3*np.log(2*np.pi)+2*np.log(np.diag(l)).sum()+(z*z).sum(1))

def expected_abs(mu, sd):
    q = mu/sd
    return sd*np.sqrt(2/np.pi)*np.exp(-q*q/2)+mu*(2*ndtr(q)-1)

def scores(y, mu, c):
    e = y-mu
    l = np.linalg.cholesky(c)
    z = np.linalg.solve(l,e.T).T
    sd = np.sqrt(np.diag(c))
    # Energy score: approximate E||Y-y|| with fixed draws; exact same
    # draws across models, constant term uses independent draws.
    a,b = Z1@l.T,Z2@l.T
    const = .5*np.linalg.norm(a-b,axis=1).mean()
    energy = np.empty(len(y))
    for k in range(0,len(y),2048):
        ee=e[k:k+2048]
        energy[k:k+len(ee)] = np.linalg.norm(ee[:,None,:]-a[None,:,:],axis=2).mean(1)-const
    vg = np.zeros(len(y))
    for j,k in PAIRS:
        d = np.sqrt(c[j,j]+c[k,k]-2*c[j,k])
        v = expected_abs(mu[:,j]-mu[:,k],d)
        vg += (np.abs(y[:,j]-y[:,k])-v)**2/3
    return dict(logscore=logscore(e,c),energy=energy,variogram=vg,
                mse=np.mean(e**2,axis=1),
                joint90=((z*z).sum(1)<=chi2.ppf(.90,3)).astype(float),
                **{"marginal80_"+t:(np.abs(e[:,j]/sd[j])<=norm.ppf(.90)).astype(float)
                   for j,t in enumerate(B.TRAITS)})

def conditional_cov_parts(mu, sigma, g, w):
    """Law of total covariance on a fixed observed support.
    Sigma may include predictive errors. Components are not genetic variance.
    """
    w = np.asarray(w,float); w=w/w.sum()
    g = np.unique(g,return_inverse=True)[1]
    mass=np.bincount(g,weights=w)
    gm=np.column_stack([np.bincount(g,weights=w*mu[:,j])/mass for j in range(3)])
    loc=np.einsum("n,nij->ij",w,sigma)
    within=B.cov(mu-gm[g],w)
    among=B.cov(gm,mass)
    total=loc+B.cov(mu,w)
    np.testing.assert_allclose(loc+within+among,total,atol=1e-9)
    return dict(conditional=loc,within_taxon_mean=within,among_taxon_mean=among,total=total)

def aggregate_rows(g, sections, y, geo, pred, sigma, sdrows):
    """Fold-scaled y scores plus common native scale for covariance reporting.
    Bootstrap conditional evaluation using shared blocks and section/taxon
    weights; no covariance refit or new Holm family.
    """
    rows=[]; covrows=[]
    blocks=F.block(geo)
    cl=J.section_clusters(g,sections)
    for wm,w in J.weights(g).items():
        sc={}
        for m in MODELS:
            sc[m]={}
            for k in range(F.NFOLD):
                ix=sdrows["fold"]==k
                vals=scores(y[ix],pred[m][ix],sigma[m][k])
                for key,v in vals.items():
                    if key not in sc[m]:sc[m][key]=np.empty(len(y))
                    sc[m][key][ix]=v
            # Independence benchmark preserves marginal means and variances.
            v=np.empty(len(y))
            for k in range(F.NFOLD):
                ix=sdrows["fold"]==k; c=sigma[m][k]; e=y[ix]-pred[m][ix]
                v[ix]=logscore(e,np.diag(np.diag(c)))-logscore(e,c)
            sc[m]["independent_minus_joint_logscore"]=v
            for metric,v in sc[m].items():
                a=J.joint_draw(v,w,blocks,cl)[:,0]
                rows.append(dict(weight=wm,model=m,metric=metric,**J.interval(a)))
            # Common native equal-taxon scale used only for descriptive
            # covariance: transform back from each fold's train-only scale.
            native_mu=pred[m]*sdrows["sd"]+sdrows["center"]
            native_mu=(native_mu-sdrows["native_center"])/sdrows["native_sd"]
            cscale=sdrows["sd"]/sdrows["native_sd"]
            cs=np.asarray([sigma[m][k] for k in sdrows["fold"]])
            cs=cs*cscale[:,:,None]*cscale[:,None,:]
            for comp,c in conditional_cov_parts(native_mu,cs,g,w).items():
                for j in range(3):
                    for k in range(j,3):
                        covrows.append(dict(weight=wm,model=m,component=comp,trait1=B.TRAITS[j],trait2=B.TRAITS[k],value=float(c[j,k])))
        for metric in ("logscore","energy","variogram","mse"):
            v=sc["M0"][metric]-sc["M1"][metric]
            a=J.joint_draw(v,w,blocks,cl)[:,0]
            rows.append(dict(weight=wm,model="M0_minus_M1",metric=metric,**J.interval(a)))
    return rows,covrows

def self_test():
    rng=np.random.default_rng(19)
    x=rng.normal(size=(480,6))
    z=np.column_stack([np.ones(len(x)),x])
    c=np.array([[1,.65,-.25],[.65,1,.15],[-.25,.15,1]])
    y=z@rng.normal(size=(7,3)) + rng.multivariate_normal(np.zeros(3),c,len(x))
    b,d=fit(sparse.csr_matrix(z),y)
    exact=np.linalg.solve(z.T@z+np.eye(7),z.T@y)
    np.testing.assert_allclose(b,exact,atol=1e-6)
    # Marginal-identical joint versus independent predictive distributions.
    rr=rng.multivariate_normal(np.zeros(3),c,40000)
    assert np.mean(logscore(rr,np.eye(3))-logscore(rr,c))>.1
    assert np.mean(logscore(rr,c))<np.mean(logscore(rr,np.array([[1,-.5,0],[-.5,1,0],[0,0,1]])))
    pp=conditional_cov_parts(y,np.broadcast_to(c,(len(y),3,3)),np.arange(len(y))%8,np.ones(len(y)))
    np.testing.assert_allclose(pp["total"],c+np.cov(y,rowvar=False,bias=True))
    assert np.all(np.isfinite(list(scores(y,z@b,c).values())))
    # Geometry: direct basis support is not a fitted range.
    geo=np.array([[0.,0.],[1.,1.],[45.,80.],[-45.,-80.]])
    for a in (F.field(geo),J.fine_field(geo)):
        np.testing.assert_allclose(np.asarray(a.power(2).sum(1)).ravel(),1)
        assert np.linalg.eigvalsh((a@a.T).toarray())[0]>=-1e-10
    print("PASS synthetic ridge, joint-dependence score, covariance identity, proper-score finiteness, and spherical basis checks",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    g,keys=pd.factorize(d.accepted_key,sort=True)
    sections=resolve(raw,list(keys),mp)
    geo=d[["latitude","longitude"]].to_numpy(float)
    # Fixed all-candidate covariate frame, no test outcomes used by design.
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    yraw=d[list(B.PHENOTYPE)].to_numpy(float)
    X0,X1,info=J.hierarchy_design(geo,g,x,sections)
    fold=F.folds(geo)
    assert len(np.unique(fold))==3
    pred={m:np.empty((len(d),3)) for m in MODELS}
    sigma={m:{} for m in MODELS}
    y=np.empty_like(yraw)
    centers=np.empty_like(yraw); scales=np.empty_like(yraw)
    diags=[]; coefs=[]
    for k in range(F.NFOLD):
        train=fold!=k;test=~train
        cy,sy=train_scale(yraw,g,train)
        yy=(yraw-cy)/sy
        y[test]=yy[test];centers[test]=cy;scales[test]=sy
        for m,X in zip(MODELS,(X0,X1)):
            e=[]
            # Outer test outcomes never used in calibration. Cross-predict
            # the two remaining spatial folds, then train on both.
            for j in range(F.NFOLD):
                if j==k:continue
                ca=fold==j;tr=train&~ca
                b,diag=fit(X[tr],yy[tr])
                diags.append(dict(model=m,outer_fold=k,role="calibration",calibration_fold=j,train_n=int(tr.sum()),**diag))
                e.append(yy[ca]-X[ca]@b)
            c=covariance(np.vstack(e))
            b,diag=fit(X[train],yy[train])
            diags.append(dict(model=m,outer_fold=k,role="final",calibration_fold=-1,train_n=int(train.sum()),**diag))
            pred[m][test]=X[test]@b;sigma[m][k]=c
            print("certified",m,"outer",k,"gap",diag["gap"],"test",int(test.sum()),flush=True)
            if m=="M1":
                for lev in range(2):
                    for j,axis in enumerate(B.AXES):
                        for h,trait in enumerate(B.TRAITS):
                            coefs.append(dict(fold=k,level=("within","among")[lev],axis=axis,trait=trait,
                                              population_coefficient=float(b[info["base"]+5*lev+j,h])))
    rows,covrows=aggregate_rows(g,sections,y,geo,pred,sigma,dict(fold=fold,sd=scales,center=centers,native_center=center[5:],native_sd=sd[5:]))
    # Outcome-blind scope; only aggregate tables and certificate.
    a.out.mkdir(parents=True,exist_ok=True)
    for name,rr in (("heldout_scores",rows),("predictive_covariance_partition",covrows),("fit_certificates",diags),("fold_population_coefficients",coefs)):
        pd.DataFrame(rr).to_csv(a.out/(name+".csv"),index=False)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    rec=dict(status="COMPLETE",records=len(d),taxa=len(keys),mapped_taxa=int(np.sum(sections!="unmapped")),
             mapped_records=int(info["known"].sum()),sections=int(info["sections"]),fits=len(diags),
             all_certified=True,source_identity="authenticated_original_S1",axes=list(B.AXES),traits=list(B.TRAITS),
             outcome_scale="outer training equal taxon",covariate_scale="fixed native candidate frame; transductive covariates",
             space="fixed shared and taxon spherical Wendland bases 900/2000 km",penalty="fixed unit ridge on scaled design",
             covariance="cross-fitted predictive residual second moment; NOT within-site biological covariance",
             inference="conditional evaluation resampling, no refit uncertainty",M2_M3="NOT FIT",part2="NOT FIT",aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
