"""V16.9: direct observation mixed-model fixed-covariance geographic audit.
Prespecified single degree-2 spherical trend, decomposed within/between taxa.
No aggregation, outcome-selected scales, new image retrieval or raw exports.
"""
import argparse,json,gc
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from scipy.linalg import solve
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_hierarchical_multiscale as M
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_integration import resolve
from statsmodels.stats.multitest import multipletests

def spatial_basis(geo):
    x,y,z=B.xyz(geo).T
    return np.column_stack([x,y,z,x*y,x*z,y*z,x*x-y*y,3*z*z-1])

def whiten_gram(t,A,ratio,scale):
    p=A.shape[1];gm=np.zeros((p,p));ld=0.
    for start,end,idx,ok,d,dd in t["chunks"]:
        m=idx.shape[1];a=A[start:end]
        if m==0:
            v=np.full(len(a),1.+ratio);white=a/np.sqrt(v[:,None])
        else:
            K=ratio*H.matern(dd,scale)*ok[:,:,None]*ok[:,None,:]
            K[:,np.arange(m),np.arange(m)]+=1.
            c=ratio*H.matern(d,scale)*ok
            alpha=np.linalg.solve(K,c[:,:,None])[:,:,0]
            v=1.+ratio-np.sum(alpha*c,axis=1)
            assert np.isfinite(v).all() and (v>0).all()
            white=(a-np.einsum("nm,nmp->np",alpha,A[np.maximum(idx,0)]))/np.sqrt(v[:,None])
        gm+=white.T@white;ld+=float(np.log(v).sum())
    return (gm+gm.T)/2,ld

def blocks(T,grams,ratios):
    p=grams[0][0].shape[0];groups=defaultdict(lambda:np.zeros((p,p)));ld=0.
    for t,(A,l) in zip(T,grams,strict=True):
        U,inc=H.integrate_random(A,ratios[:2],H.Q);ld+=l+inc
        groups[t["group"]]+=U
    out=[]
    for key,A in groups.items():
        if key[0]=="known":
            A,inc=H.integrate_random(A,ratios[2:4],H.Q);ld+=inc
        out.append(A)
    return np.stack(out),ld

def fit(bl,ld,n):
    p=bl.shape[1]-1;A=bl.sum(0);I=A[:p,:p];r=A[:p,p]
    L=np.linalg.cholesky(I);bread=np.linalg.solve(L.T,np.linalg.solve(L,np.eye(p)))
    beta=bread@r;rss=float(A[p,p]-r@beta);assert rss>0
    score=bl[:,:p,p]-bl[:,:p,:p]@beta
    np.testing.assert_allclose(score.sum(0),0,atol=1e-5,rtol=0)
    g=len(bl);cov=(g/(g-1))*((n-1)/(n-p))*bread@(score.T@score)@bread
    jk=[]
    for block in bl:
        U=A-block;jk.append(np.linalg.solve(U[:p,:p],U[:p,p]))
    jk=np.stack(jk);C=jk-jk.mean(0);jcov=(g-1)/g*C.T@C
    corr=I/np.sqrt(np.outer(np.diag(I),np.diag(I)))
    return dict(beta=beta,cov=cov,jcov=jcov,g=g,n=n,condition=float(np.linalg.cond(corr)),
        nugget=float(rss/(n-p)),objective=float((n-p)*np.log(rss/(n-p))+ld+2*np.log(np.diag(L)).sum()+n-p))

def emit(det,trait,spec):
    b=det["beta"];p=len(b);rows=[]
    for j,axis in enumerate(B.AXES):
        for lev,u in (("among_taxa",np.eye(p)[j+1]),("within_taxon",np.eye(p)[j+6]),("among_minus_within",np.eye(p)[j+1]-np.eye(p)[j+6])):
            val=float(u@b)
            for uncertainty,C in (("block_score",det["cov"]),("delete_modeled_block",det["jcov"])):
                se=float(np.sqrt(max(0,u@C@u)));crit=student_t.ppf(.975,det["g"]-1)
                pv=float(2*student_t.sf(abs(val/se),det["g"]-1)) if se>0 else 1.
                rows.append(dict(trait=trait,spec=spec,level=lev,axis=axis,uncertainty=uncertainty,
                    beta=val,lo=val-crit*se,hi=val+crit*se,p=pv,clusters=det["g"],records=det["n"]))
    return rows

def selftest():
    rng=np.random.default_rng(19)
    # Dynamic dimensions match the existing baseline implementation exactly.
    taxa=[dict(z=rng.normal(size=(20,6)),geo=rng.uniform([-20,-100],[20,100],size=(20,2)))]
    T=H.prepare(taxa,np.array(["unmapped"]),11,4)
    t=T[0];a=t["A"]
    old=H.vecchia_gram(t,.2,20.)
    new=whiten_gram(t,a,.2,20.)
    np.testing.assert_allclose(old[0],new[0],atol=1e-11);np.testing.assert_allclose(old[1],new[1],atol=1e-11)
    geo=spatial_basis(taxa[0]["geo"]);order=np.random.default_rng(11).permutation(20)
    b=np.column_stack([a[:,:-1],geo[order],a[:,-1]])
    g,_=whiten_gram(t,b,.2,20.)
    ix=np.r_[np.arange(12),20]
    np.testing.assert_allclose(g[np.ix_(ix,ix)],old[0],atol=1e-11)
    # Shared fixed-effect and cluster inference match baseline helper on synthetic blocks.
    p=12;bl=[]
    for _ in range(20):
        x=rng.normal(size=(60,p));x[:,0]=1;y=rng.normal(size=60)
        m=np.column_stack([x,y]);bl.append(m.T@m)
    bl=np.stack(bl)
    f=fit(bl,0.,1200);h=H.reml_details(bl,0.,1200)
    np.testing.assert_allclose(f["beta"],h["beta"],atol=1e-10)
    np.testing.assert_allclose(f["cov"],h["cov_cluster"],atol=1e-10)
    print("PASS synthetic whitening and fixed-covariance inference",flush=True)

def partial_moments(bl,det,trait,spec):
    # Exact Schur complement of other fixed effects after random-effect integration.
    A=bl.sum(0);p=A.shape[0]-1;I=A[:p,:p]
    d=np.sqrt(np.diag(I));C=I/np.outer(d,d)
    # Independent normalized eigensolve verifies the same fixed-effect estimates.
    eig,V=np.linalg.eigh(C);assert eig.min()>0
    rhs=A[:p,p]/d
    beta=V@((V.T@rhs)/eig)/d
    np.testing.assert_allclose(beta,det["beta"],atol=1e-7,rtol=1e-6)
    rows=[]
    for j,axis in enumerate(B.AXES):
        for level,k in (("among_taxa",1+j),("within_taxon",6+j)):
            ix=np.delete(np.arange(p),k)
            D=A[np.ix_(ix,ix)]
            E=A[np.ix_(ix,[k,p])]
            resid=A[np.ix_([k,p],[k,p])]-E.T@np.linalg.solve(D,E)
            x,y,c=float(resid[0,0]),float(resid[1,1]),float(resid[0,1])
            assert x>0 and y>0
            np.testing.assert_allclose(c/x,det["beta"][k],atol=1e-7,rtol=1e-6)
            rows.append(dict(trait=trait,spec=spec,axis=axis,level=level,
                beta=c/x,partial_climate_information=x,partial_response_information=y,
                partial_crossproduct=c,partial_correlation=c/np.sqrt(x*y),
                normalized_min_eigenvalue=float(eig.min()),
                eigensolve_max_abs_error=float(np.max(np.abs(beta-det["beta"])))))
    return rows

def main():
    ap=argparse.ArgumentParser()
    for key in ("source","receipt","out"):ap.add_argument("--"+key,type=Path,required=True)
    a=ap.parse_args();selftest()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=set(d.accepted_key);_,mean,sd=B.prepare(d,"photo_equal")
    single,_=trait_cohorts(a.source)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    old_s,old_v=M.reference_tables()
    header=pd.read_csv(a.source,nrows=0).columns
    observer_candidates=[c for c in header if c.lower() in {"observer_id","observer_key","user_id","user_login","observer","observer_login","observer_name","recorded_by","recordedby","observer_identifier","inat_user_id","inat_observer_id","photographer_id","observer_hash","user_hash"}]
    obs_audit=dict(recognized_observer_identifier_columns=len(observer_candidates),observer_random_effect_fitted=False,
                   observer_identifier_available=bool(observer_candidates))
    rows=[];support=[];diagnostics=[];moments=[]
    for i,trait in enumerate(G.TRAITS):
        df=single[trait];taxa,_=G.prepare(df,trait,mean,sd)
        keys=list(df.groupby("accepted_key",sort=True).groups);lab=resolve(raw,keys,mp)
        T=H.prepare(taxa,lab,20261208+10000*i,H.M)
        theta=M.reference_theta(old_v,trait,"vecchia15")
        ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
        # One whitening pass per taxon for all fixed-effect specifications.
        full=[];adjusted=[];keep=[]
        for j,(t,g,k) in enumerate(zip(T,taxa,keys,strict=True)):
            s=spatial_basis(g["geo"]);mu=s.mean(0);order=np.random.default_rng(20261208+10000*i+j).permutation(len(s))
            z=np.column_stack([np.broadcast_to(mu,s.shape),s-mu])[order]
            A=np.column_stack([t["A"][:,:H.P],z,t["A"][:,H.P]])
            gm,ld=whiten_gram(t,A,ratio,scale)
            ix=np.r_[np.arange(H.P),A.shape[1]-1]
            full.append((gm[np.ix_(ix,ix)],ld));adjusted.append((gm,ld));keep.append(k in roster)
        keep=np.array(keep);n=np.array([t["n"] for t in T])
        assert keep.sum()==242 and n[keep].sum()==[170064,186436,176047][i]
        for spec,mask,grams in (("historical_maximum_replay",np.ones(len(T),bool),full),
                                ("common242_original",keep,full),
                                ("common242_shared_geographic_trend",keep,adjusted)):
            sel=[t for t,m in zip(T,mask) if m];gm=[g for g,m in zip(grams,mask) if m]
            bl,ld=blocks(sel,gm,ratios);det=fit(bl,ld,int(n[mask].sum()))
            err=M.verify_baseline(det,old_s,trait) if spec=="historical_maximum_replay" else None
            rows+=emit(det,trait,spec)
            moments+=partial_moments(bl,det,trait,spec)
            support.append(dict(trait=trait,spec=spec,taxa=len(sel),records=int(n[mask].sum()),clusters=det["g"],
                                singletons=sum(t["n"]==1 for t in sel)))
            diagnostics.append(dict(trait=trait,spec=spec,condition=det["condition"],objective=det["objective"],
                                    nugget=det["nugget"],fixed_gp_range_km=scale,replay_max_error=err))
            print("PASS",trait,spec,"records",int(n[mask].sum()),"taxa",len(sel),"condition",det["condition"],flush=True)
        del T,taxa,full,adjusted;gc.collect()
    f=pd.DataFrame(rows)
    # Two prespecified uncertainty summaries for each specification, 45 comparisons per family.
    for _,ix in f.groupby(["spec","uncertainty"]).groups.items():
        assert len(ix)==45;f.loc[ix,"holm_p"]=multipletests(f.loc[ix,"p"],method="holm")[1]
    a.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("signed",f),("support",pd.DataFrame(support)),("diagnostics",pd.DataFrame(diagnostics)),("partial_moments",pd.DataFrame(moments))):
        assert not set(df)&{"accepted_key","obs_id","latitude","longitude","taxon_name"}
        df.to_csv(a.out/(name+".csv"),index=False)
    receipt=dict(source=prov,observer_audit=obs_audit,models=9,rows=len(f),common242=True,no_geographic_aggregation=True,
                 covariance_fixed_from_archived_full_record_fit=True,shared_geography="degree2_spherical_within_between_fixed_trend",
                 not_spde=True,no_observer_effect_fit=True,conditional_intervals=True,part2_unchanged=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT",json.dumps(receipt),flush=True)
    focal=f[(f.axis.eq("annual_rain")&f.trait.eq("angle")|f.axis.eq("precipitation_seasonality")&f.trait.eq("chroma"))]
    print("FOCAL_BEGIN\n"+focal.to_csv(index=False,float_format="%.10g")+"FOCAL_END",flush=True)
    m=pd.DataFrame(moments)
    m=m[((m.trait=="angle")&(m.axis=="annual_rain"))|((m.trait=="chroma")&(m.axis=="precipitation_seasonality"))]
    print("MOMENTS_BEGIN\n"+m.to_csv(index=False,float_format="%.12g")+"MOMENTS_END",flush=True)
    print("SUPPORT_BEGIN\n"+pd.DataFrame(support).to_csv(index=False)+"SUPPORT_END",flush=True)
    print("DIAGNOSTICS_BEGIN\n"+pd.DataFrame(diagnostics).to_csv(index=False)+"DIAGNOSTICS_END",flush=True)
if __name__=="__main__":main()
