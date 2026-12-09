"""Fixed R1 covariance-refitting delete-block sensitivity; no model search."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from analysis.v5 import r1_dyadic_spatial_phylogenetic as A
D=A.D;N=A.N
REF=Path("analysis/v5/results/r1_dyadic_spatial_phylogenetic/associations_log.csv")

def full_deletion(X,y,i,j,k,names,blocks,K,point):
    groups=np.unique(blocks);rows=[];n=len(groups)
    for z,group in enumerate(groups):
        keep=blocks!=group;ids=np.flatnonzero(keep);h=len(ids)
        row=dict(deletion=z,retained_taxa=h,valid=False,beta=np.nan,fixed_variance_beta=np.nan,
                 boundary=False,iterations=0,objective_gap=np.nan,projected_gradient=np.nan)
        try:
            assert h>=5
            edge=keep[i]&keep[j];mapping=np.full(k,-1,int);mapping[ids]=np.arange(h)
            x,_,_=A.rank_design(X[edge],names)
            dat=A.compress(x,y[edge],mapping[i[edge]],mapping[j[edge]],h)
            kernels=[c[np.ix_(ids,ids)] for c in K]
            fixed=A.profile(dat,[A.transformed(dat,c) for c in kernels],point["logs"],True)
            row["fixed_variance_beta"]=float(fixed["beta"][-1])
            fit=A.fit(dat,kernels)
            row.update(valid=fit["gate"],beta=float(fit["beta"][-1]),boundary=fit["boundary"],
                iterations=fit["iterations"],objective_gap=fit["objective_gap"],projected_gradient=fit["projected_gradient"])
        except (ValueError,AssertionError,np.linalg.LinAlgError) as e:row["failure"]=type(e).__name__
        rows.append(row)
    return pd.DataFrame(rows)

def ci(point,v):
    a=np.asarray(v,float);n=len(a);se=float(np.sqrt((n-1)/n*np.sum((a-a.mean())**2)))
    c=float(student_t.ppf(.975,n-1)*se)
    return point-c,point+c,se

def run(source,receipt,out):
    A.selftest()
    d,prov=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mu,sd=D.B.prepare(d,"photo_equal");keys=list(d.groupby("accepted_key",sort=True).groups)
    z=[(t["z"]-mu)/sd for t in taxa];n=np.array([len(v) for v in z])
    raw=pd.read_csv(source,usecols=["accepted_key","taxon_name"],low_memory=False)
    names,stat=N.source_names(raw,keys);panels=N.panels(names)
    t=pd.read_csv(D.S.MAP);assert len(t)==174 and t.species.is_unique
    lab=D.resolve(raw,keys,dict(zip(t.species,t.scheme+":"+t.section)))
    assert int((lab!="unmapped").sum())==100
    clim=[v[:,:5] for v in z];g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C,_,_=D.normalized((g1+g2)/2);C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2)
    i,j=np.triu_indices(242,1)
    qa=D.validate_climate(clim,C);qa["bank_mean_abs"]=float(np.mean(abs(C1[i,j]-C2[i,j])))
    assert qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    hdr=[D.hdr(v[:,5:],.25) for v in z]
    V=np.array([D.trait_pair(hdr[a],hdr[b])[:2] for a,b in zip(i,j)])
    M=np.zeros((242,242,2));M[i,j]=V;M[j,i]=V
    replay=[]
    for m,metric in enumerate(N.METRICS):
        a=D.corr(C[i,j],V[:,m]);b,_=N.corrfit(C[i,j],V[:,m],N.nuisance(n,i,j,"count_adjusted"))
        np.testing.assert_allclose([a,b],N.REF[m],atol=1e-8,rtol=0)
        replay.append(dict(metric=metric,raw=a,count_partial=b))
    print("PASS four frozen V18 correlations",flush=True)
    G,rms=A.spatial_kernel(taxa)
    pp=[("global_section_spatial",np.arange(242),None)]+[(a,b,c) for a,b,c,*_ in panels]
    ref=pd.read_csv(REF)
    res=[];deletions=[]
    for panel,ix,pat in pp:
        k=len(ix);ii,jj=np.triu_indices(k,1);a,b=ix[ii],ix[jj]
        l=lab[ix];blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(l)])
        gg=A.norm_kernel(G[np.ix_(ix,ix)]);S=A.section_kernel(l);Pk=A.phy_kernel(pat) if pat is not None else None
        X,xnames,drop=A.design(n[ix],ii,jj,C[a,b],rms[a,b],l,None if pat is None else pat[ii,jj])
        K=[np.eye(k),gg]+([S] if S is not None else [])+([Pk] if Pk is not None else [])
        for m,metric in enumerate(N.METRICS):
            y=A.scale(M[a,b,m]);dat=A.compress(X,y,ii,jj,k);fit=A.fit(dat,K)
            old=ref[(ref.panel==panel)&(ref.metric==metric)&(ref.model=="full_covariance")].iloc[0]
            point=float(fit["beta"][-1])
            assert fit["gate"]
            np.testing.assert_allclose(point,old.beta,atol=2e-6,rtol=0)
            d=full_deletion(X,y,ii,jj,k,xnames,blocks,K,fit)
            n0=len(d);assert n0==int(old.planned_deletions)
            assert np.isfinite(d.fixed_variance_beta).all()
            fixed=ci(point,d.fixed_variance_beta)
            np.testing.assert_allclose(fixed[:2],[old.block_lo,old.block_hi],atol=2e-6,rtol=0)
            valid=int(d.valid.sum())
            v=ci(point,d.beta) if valid==n0 and n0>=A.MIN_BLOCKS else (np.nan,np.nan,np.nan)
            row=dict(panel=panel,metric=metric,beta=point,fixed_variance_lo=fixed[0],fixed_variance_hi=fixed[1],
                refit_lo=v[0],refit_hi=v[1],refit_se=v[2],valid_deletions=valid,planned_deletions=n0,
                boundary_deletions=int(d.boundary.sum()),gate=valid==n0 and n0>=A.MIN_BLOCKS)
            res.append(row)
            d.insert(0,"metric",metric);d.insert(0,"panel",panel);deletions.append(d)
            print("REFIT_PANEL",json.dumps(row),flush=True)
    out.mkdir(parents=True,exist_ok=False)
    t=pd.DataFrame(res);assert len(t)==6
    t.to_csv(out/"intervals.csv",index=False)
    pd.concat(deletions,ignore_index=True).to_csv(out/"deletions.csv",index=False)
    print("INTERVALS_BEGIN\n"+t.to_csv(index=False)+"INTERVALS_END",flush=True)
    (out/"receipt.json").write_text(json.dumps(dict(status="R1_REFIT_DELETE_BLOCK_COMPLETE",rows=6,
        planned_deletions=int(t.planned_deletions.sum()),valid_deletions=int(t.valid_deletions.sum()),
        original_full_points_replayed=True,original_fixed_variance_intervals_replayed=True,
        interpretation="same covariance components and fixed kernel submatrices, covariance ratios re-estimated per deletion; conditional sensitivity, not calibrated confidence or source-record uncertainty"),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:A.selftest()
    else:run(a.source,a.receipt,a.out)
