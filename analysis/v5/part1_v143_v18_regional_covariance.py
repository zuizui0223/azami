"""Fixed V14.3 regional R2 point estimator, V18-style model covariance.

No new regional summaries, taxon eligibility, pair selection, scaling, or
mean-regression target. Fit covariance on regional responses themselves.
Propagate it through the exact historical linear projection. Conditional
model-based intervals, NOT replacement GLS slopes or spatial-null tests.
"""
import argparse
import gc
import hashlib
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve_triangular
from scipy.stats import norm
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_section_integration import resolve

EXTRA=("chelsa_bio04","chelsa_bio15")
TRAITS=("angle","chroma","outline")
REF=Path("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv")
THRESH=h.CLIMATE_ANALOG_Z*np.sqrt(5/3)
EXPECTED={1:(63,7117,153843),5:(31,814,132998)}

def climate_pair_indices(x,sector):
    """R2 needs climate-only eligibility and endpoint indices, not trait distances.

    Preserve the original cross-sector, climate-caliper, distinct-cell and
    minimum-support rules from h.matched_pairs. No phenotype enters this gate.
    """
    if x.ndim!=3 or x.shape[1]!=h.RAREFIED_CELLS or sector.shape!=(len(x),):
        raise ValueError("INVALID_MULTIVARIATE_SOURCE")
    ii=[];jj=[];types=set()
    for i in range(len(x)):
        for j in range(i+1,len(x)):
            if sector[i]==sector[j]:
                continue
            matched=np.linalg.norm(x[i,:,None,:]-x[j,None,:,:],axis=2)<=THRESH
            if (int(matched.sum())<h.MIN_ANALOG_CELL_PAIRS
                or np.flatnonzero(matched.any(axis=1)).size<h.MIN_DISTINCT_CELLS_PER_SIDE
                or np.flatnonzero(matched.any(axis=0)).size<h.MIN_DISTINCT_CELLS_PER_SIDE):
                continue
            ii.append(i);jj.append(j)
            types.add(tuple(sorted((int(sector[i]),int(sector[j])))))
    status=("no_analogous_pair_support" if not ii else
            "qualified" if len(ii)>=h.MIN_ELIGIBLE_TAXON_PAIRS
            and len(types)>=h.MIN_SECTOR_PAIR_TYPES else "insufficient_analogue_pairs")
    return np.asarray(ii,int),np.asarray(jj,int),status


def projection(taxa,check_direct=False):
    """Each taxon's 5 x n coefficient matrix; identical to legacy R2.

    With all Cartesian pairs, within-pair centering makes the covariance
    equal the sum of within-taxon sampled covariances at each endpoint.
    Pair-degree weights and shared 24 rarefactions are preserved exactly.
    """
    rng=np.random.default_rng(20261109)
    L=[np.zeros((5,len(t["x"]))) for t in taxa]
    sector=np.array([t["sector"] for t in taxa])
    directxx=np.zeros((5,5));directxy=np.zeros((5,3))
    success=0;pair_counts=[];represented=set()
    for _ in range(24):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        i,j,status=climate_pair_indices(x,sector)
        if check_direct:
            y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
            legacy,support=h.matched_pairs(x,y,sector,THRESH)
            assert status==support["status"]
            if legacy is not None:
                np.testing.assert_array_equal(i,legacy["i"])
                np.testing.assert_array_equal(j,legacy["j"])
            else:
                assert len(i)==len(j)==0
        if status!="qualified":continue
        count=len(i)
        degree=np.bincount(np.r_[i,j],minlength=len(taxa))
        success+=1;pair_counts.append(count)
        represented.update(np.flatnonzero(degree).tolist())
        for k,p in enumerate(ix):
            L[k][:,p]+=(x[k]-x[k].mean(0)).T*(degree[k]/(8*count))
        if check_direct:
            dx=(x[i,:,None,:]-x[j,None,:,:]).reshape(count,64,5)
            dy=(y[i,:,None,:]-y[j,None,:,:]).reshape(count,64,3)
            dx-=dx.mean(1,keepdims=True);dy-=dy.mean(1,keepdims=True)
            directxx+=np.einsum("nki,nkj->ij",dx,dx)/(64*count)
            directxy+=np.einsum("nki,nkj->ij",dx,dy)/(64*count)
    assert success>=h.MIN_SUCCESSFUL_DRAWS
    A=sum(s@t["x"] for s,t in zip(L,taxa,strict=True))/success
    A=(A+A.T)/2
    assert np.linalg.cond(A)<1e8
    L=[np.linalg.solve(A,s/success) for s in L]
    np.testing.assert_allclose(sum(s@t["x"] for s,t in zip(L,taxa,strict=True)),np.eye(5),atol=1e-10)
    for s in L:np.testing.assert_allclose(s.sum(1),0,atol=1e-10)
    beta=sum(s@t["y"] for s,t in zip(L,taxa,strict=True))
    if check_direct:
        np.testing.assert_allclose(beta,np.linalg.solve(directxx,directxy),atol=1e-10)
    return beta,L,dict(qualified_draws=success,mean_pairs_per_draw=float(np.mean(pair_counts)),represented_taxa=len(represented))

def projected_gp(t,L,ratio,scale):
    """L Cov_vecchia L' for regional response residuals; unit nugget.

    If U has rows e_i-alpha_i e_pred and D is innovation variance,
    Cov_vecchia=U^-1 D U^-T. Apply triangular solves, never invert dense
    covariance or treat repeated region-pair dyads as independent.
    """
    n=t["n"]
    rr=[np.arange(n)];cc=[np.arange(n)];vv=[np.ones(n)]
    D=np.empty(n)
    for start,end,idx,ok,d,dd in t["chunks"]:
        m=idx.shape[1]
        if not m:
            D[start:end]=1+ratio
            continue
        K=ratio*H.matern(dd,scale)*ok[:,:,None]*ok[:,None,:]
        K[:,np.arange(m),np.arange(m)]+=1.
        c=ratio*H.matern(d,scale)*ok
        alpha=np.linalg.solve(K,c[:,:,None])[:,:,0]
        D[start:end]=1+ratio-np.sum(alpha*c,axis=1)
        ii=np.broadcast_to(np.arange(start,end)[:,None],idx.shape)
        rr.append(ii[ok]);cc.append(idx[ok]);vv.append(-alpha[ok])
    assert np.isfinite(D).all() and (D>0).all()
    U=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(n,n)).tocsr()
    V=spsolve_triangular(U.T.tocsr(),L.T,lower=False,unit_diagonal=True)
    return (V.T*D)@V

def projection_cov(T,L,theta,nugget,seed):
    ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
    resid=np.zeros((5,5));taxon=np.zeros((5,5))
    sections=defaultdict(lambda:np.zeros((5,5)))
    for i,(t,s) in enumerate(zip(T,L,strict=True)):
        order=np.random.default_rng(seed+i).permutation(t["n"])
        so=s[:,order]
        # Intercepts are annihilated by original centering. Preserve slope
        # deviations; known sections share one random slope vector.
        np.testing.assert_allclose(so.sum(1),0,atol=1e-10)
        f=so@t["A"][:,6:11]
        resid+=projected_gp(t,so,ratio,scale)
        taxon+=ratios[1]*f@f.T
        if t["group"][0]=="known":sections[t["group"]]+=f
    section=sum((ratios[3]*f@f.T for f in sections.values()),np.zeros((5,5)))
    mats=[nugget*a for a in (resid,taxon,section)]
    out=sum(mats);out=(out+out.T)/2
    assert np.linalg.eigvalsh(out).min()>-1e-10
    return out,mats

def selftest():
    rng=np.random.default_rng(411)
    taxa=[dict(x=rng.normal(0,.1,(12,5)),y=rng.normal(size=(12,3)),sector=i%3) for i in range(12)]
    # Exercise dense support, heterogeneous cell counts and unequal degrees.
    sparse=[dict(x=rng.normal(0,.1,(8+i%7,5))+3*(i>=16),
                 y=rng.normal(size=(8+i%7,3)),sector=i%3) for i in range(24)]
    for panel in (taxa,sparse):
        b,L,s=projection(panel)
        b0,L0,s0=projection(panel,check_direct=True)
        np.testing.assert_array_equal(b,b0)
        for a,a0 in zip(L,L0,strict=True):
            np.testing.assert_array_equal(a,a0)
        assert s==s0
    # Compare empty, insufficient and qualified climate gates with the legacy
    # graph, including an outcome permutation that cannot change eligibility.
    for x,sector in ((rng.normal(0,.01,(3,8,5)),np.zeros(3,int)),
                     (rng.normal(0,.01,(3,8,5)),np.arange(3)),
                     (rng.normal(0,.01,(12,8,5)),np.arange(12)%3)):
        i,j,status=climate_pair_indices(x,sector)
        for y in (rng.normal(size=(len(x),8,3)),rng.normal(size=(len(x),8,3))*100):
            p,s=h.matched_pairs(x,y,sector,THRESH)
            assert status==s["status"]
            if p is None:
                assert len(i)==len(j)==0
            else:
                np.testing.assert_array_equal(i,p["i"])
                np.testing.assert_array_equal(j,p["j"])
    print("PASS reduced climate-only graph, weighted within-taxon projection and legacy dyad equivalence",flush=True)
    # Exact dense GP check for a full-predecessor Vecchia factor.
    raw=dict(z=rng.normal(size=(14,6)),geo=rng.uniform([-12,-50],[12,50],(14,2)))
    seed=29
    T=H.prepare([raw],np.array(["known"]),seed,13)[0]
    order=np.random.default_rng(seed).permutation(14)
    p=B.xyz(raw["geo"])[order]
    d=np.linalg.norm(p[:,None,:]-p[None,:,:],axis=2)*H.EARTH
    L=rng.normal(size=(5,14));L-=L.mean(1,keepdims=True)
    cov=np.eye(14)+.7*H.matern(d,800.)
    np.testing.assert_allclose(projected_gp(T,L,.7,800.),L@cov@L.T,atol=1e-9)
    print("PASS exact V14.3 linear projection and Vecchia full-predecessor covariance identity",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path)
    ap.add_argument("--frozen-covariance",type=Path,
                    help="Replay the old conditional covariance, no optimization")
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert a.source is not None and a.receipt is not None and a.out is not None
    d,prov=load_source(a.source,a.receipt,EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    ref=pd.read_csv(REF)
    ref=ref[(ref["sample"]=="all_cells")&(ref["scale"]=="within_pair")]
    assert len(ref)==30
    frozen=None
    if a.frozen_covariance is not None:
        frozen=pd.read_csv(a.frozen_covariance).set_index(["degrees","trait"],verify_integrity=True)
        assert set(frozen.index)=={(d,t) for d in (1,5) for t in TRAITS}
        assert frozen.converged.eq(True).all()
    allrows=[];diagnostics=[];support=[]
    for deg in (1,5):
        c,_=geo_aggregate(d,deg,EXTRA)
        z,_=standardise_cells(c,EXTRA)
        taxa=h.eligible_taxa(z);keys=[]
        for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
            assert t["taxon"]==str(k);keys.append(k)
            t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
            t["geo"]=g[["latitude","longitude"]].to_numpy()
        assert (len(taxa),len(z),int(c.n_photos.sum()))==EXPECTED[deg]
        # Production uses only the exact endpoint projection. The legacy
        # Cartesian implementation is retained exclusively in selftest().
        beta,L,sup=projection(taxa)
        lab=resolve(raw,keys,mp)
        assert int((lab!="unmapped").sum())=={1:53,5:29}[deg]
        support.append(dict(degrees=deg,taxa=len(taxa),cells=len(z),records=int(c.n_photos.sum()),mapped=int((lab!="unmapped").sum()),**sup))
        rr=ref[ref.degrees==deg]
        for j,axis in enumerate(B.AXES):
            for k,trait in enumerate(TRAITS):
                q=rr[(rr.axis==axis)&(rr.trait==trait)]
                assert len(q)==1
                np.testing.assert_allclose(beta[j,k],float(q.beta.iloc[0]),atol=1e-10,rtol=1e-9)
        print("PASS frozen original 15 regional R2 point estimates",deg,flush=True)
        for k,trait in enumerate(TRAITS):
            # Fit exactly one inherited covariance structure per trait/grain,
            # re-estimated on regional medians; NEVER transplant raw-photo GP
            # ranges or choose a model/scale based on the focal coefficients.
            seed=20261208+10000*k
            fit_taxa=[dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa]
            T=H.prepare(fit_taxa,lab,seed,H.M)
            if frozen is None:
                theta,det,diag,variances,scale=H.estimate(T,True)
            else:
                r=frozen.loc[(deg,trait)]
                assert int(r.regional_cells)==len(z)
                nug=float(r.estimated_nugget)
                variances=r[["taxon_intercept_variance","taxon_slope_variance",
                             "section_intercept_variance","section_slope_variance",
                             "spatial_gp_nominal_variance"]].to_numpy(float)
                scale=float(r.fitted_gp_scale_km)
                assert nug>0 and scale>0 and (variances>0).all()
                theta=np.log(np.r_[variances/nug,scale])
                det={"nugget":nug}
                diag={name:r[name] for name in ("converged","objective","iterations",
                    "evaluations","covariance_evaluations","clusters","start_objective_gap",
                    "both_starts_converged","boundaries")}
                print("FROZEN_COVARIANCE_REPLAY",deg,trait,flush=True)
            good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
            if good:
                cv,parts=projection_cov(T,L,theta,det["nugget"],seed)
                se=np.sqrt(np.maximum(np.diag(cv),0))
                lo=beta[:,k]-norm.ppf(.975)*se
                hi=beta[:,k]+norm.ppf(.975)*se
            else:
                se=lo=hi=np.full(5,np.nan)
                parts=[np.full((5,5),np.nan)]*3
            diagnostics.append(dict(degrees=deg,trait=trait,regional_cells=len(z),
                fitted_gp_scale_km=scale,estimated_nugget=det["nugget"],
                taxon_intercept_variance=variances[0],taxon_slope_variance=variances[1],
                section_intercept_variance=variances[2],section_slope_variance=variances[3],
                spatial_gp_nominal_variance=variances[4],**diag))
            for j,axis in enumerate(B.AXES):
                q=rr[(rr.axis==axis)&(rr.trait==trait)].iloc[0]
                allrows.append(dict(degrees=deg,trait=trait,axis=axis,
                    beta=float(beta[j,k]),original_bootstrap_lo=float(q.lo),original_bootstrap_hi=float(q.hi),
                    conditional_model_se=float(se[j]),conditional_model_lo=float(lo[j]),conditional_model_hi=float(hi[j]),
                    residual_spatial_variance=float(parts[0][j,j]),taxon_slope_variance=float(parts[1][j,j]),
                    section_slope_variance=float(parts[2][j,j]),converged=good))
            print("REGIONAL_COVARIANCE_FIT",deg,trait,"converged",good,"boundary_count",diag["boundaries"],flush=True)
            del T,fit_taxa;gc.collect()
    out=pd.DataFrame(allrows);dg=pd.DataFrame(diagnostics)
    assert len(out)==30 and len(dg)==6
    a.out.mkdir(parents=True,exist_ok=False)
    out.to_csv(a.out/"r2_regional_intervals.csv",index=False)
    dg.to_csv(a.out/"regional_covariance_diagnostics.csv",index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(
        status="FROZEN_REGIONAL_PROJECTION_COVARIANCE_COMPLETE",source=prov,
        original_estimates_replayed=30,regional_support=support,
        section_map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),
        method="original fixed linear projection with plug-in Gaussian covariance propagated via Vecchia triangular solves, taxon random slopes and shared known-section random slopes; model fitted to original regional medians",
        covariance_fits=int(dg.converged.sum()) if frozen is None else 0,
        covariance_models_verified=int(dg.converged.sum()),
        covariance_mode="refit" if frozen is None else "frozen_log_precision",
        original_bootstrap_preserved=True,
        production_explicit_trait_dyads=False,legacy_dyads_test_only=True,
        no_new_p_values=True,original_r2_estimand_unchanged=True,
        r1_unchanged=True,part2_unchanged=True,no_raw_export=True,
        limitations="Conditional on observed climate and regional support, fixed draws, chosen covariance family, fitted variance parameters and historical section mapping. Normal model-based pointwise intervals, not independent replication or calibrated spatial permutation null. No raw-record median sampling variance, shared cross-taxon spatial field, observer effect or phylogeny. Report convergence, boundaries and multistart differences, not select significant models."
    ),indent=2)+"\n")
    for name,df in (("REGIONAL_R2",out),("REGIONAL_COV_DIAGNOSTICS",dg),("REGIONAL_SUPPORT",pd.DataFrame(support))):
        print(name+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name+"_END",flush=True)

if __name__=="__main__":main()
