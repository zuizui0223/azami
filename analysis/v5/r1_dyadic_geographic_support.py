"""Fixed geographic record-support sensitivity of the verified global R1 model.

Delete each existing PR197 geographic fold. Rebuild the observed climate and
phenotype distributions, not merely their regression weights. Compare to a
matched-taxon baseline in common units. No new P values or selected folds.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import r1_dyadic_spatial_phylogenetic as A
D=A.D;N=A.N;F=A.F
REF=Path("analysis/v5/results/r1_dyadic_spatial_phylogenetic/associations_log.csv")

def distributions(taxa,mu,sd):
    z=[(t["z"]-mu)/sd for t in taxa]
    k=len(z);i,j=np.triu_indices(k,1)
    clim=[v[:,:5] for v in z]
    g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C,_,_=D.normalized((g1+g2)/2)
    C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2)
    qa=D.validate_climate(clim,C)
    qa["bank_mean_abs"]=float(np.mean(abs(C1[i,j]-C2[i,j])))
    assert qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    hdr=[D.hdr(v[:,5:],.25) for v in z]
    V=np.array([D.trait_pair(hdr[a],hdr[b])[:2] for a,b in zip(i,j)])
    M=np.zeros((k,k,2));M[i,j]=V;M[j,i]=V
    return C,M,qa

def model(taxa,lab,C,M,refC,refM,panel,fold):
    k=len(taxa);i,j=np.triu_indices(k,1)
    n=np.array([len(t["z"]) for t in taxa])
    G,rms=A.spatial_kernel(taxa)
    S=A.section_kernel(lab)
    K=[np.eye(k),A.norm_kernel(G)]+([S] if S is not None else [])
    if S is None:raise ValueError("no shared known-section support")
    aff=C[i,j];ref=refC[i,j]
    X,names,drop=A.design(n,i,j,aff,rms[i,j],lab)
    # A.design standardizes the focal column on its current panel. Replace
    # only this column by the matched baseline's reference units.
    assert ref.std()>1e-12 and aff.std()>1e-12
    X[:,-1]=(aff-ref.mean())/ref.std()
    rows=[]
    for m,metric in enumerate(N.METRICS):
        y0=refM[i,j,m];y1=M[i,j,m]
        assert y0.std()>1e-12
        y=(y1-y0.mean())/y0.std()
        dat=A.compress(X,y,i,j,k)
        o=A.fit(dat,K)
        row=dict(fold=fold,panel=panel,metric=metric,taxa=k,pairs=len(i),
            observations=int(n.sum()),singletons=int((n==1).sum()),mapped_taxa=int((lab!="unmapped").sum()),
            beta=float(o["beta"][-1]),gate=o["gate"],boundary=o["boundary"],
            objective_gap=o["objective_gap"],projected_gradient=o["projected_gradient"],
            covariance_components="taxon;space;section",dropped_fixed_nuisance=";".join(drop),
            climate_reference_sd=float(ref.std()),trait_reference_sd=float(y0.std()))
        rows.append(row)
        print("SPATIAL_SUPPORT_FIT",json.dumps(row),flush=True)
    return rows

def selftest():
    A.selftest()
    # Standardized regression under a change of focal units must preserve the
    # slope in the reference units, not the newly sampled panel's SD.
    rng=np.random.default_rng(19)
    x=rng.normal(size=80);z=2*x+3;y=.7*z+.2
    X=np.column_stack([np.ones(len(x)),(z-x.mean())/x.std()])
    b=np.linalg.lstsq(X,(y-y.mean())/x.std(),rcond=None)[0]
    np.testing.assert_allclose(b[-1],.7,atol=1e-12)
    print("PASS fixed reference-unit slope test",flush=True)

def run(source,receipt,out):
    selftest()
    d,prov=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mu,sd=D.B.prepare(d,"photo_equal")
    keys=list(d.groupby("accepted_key",sort=True).groups)
    assert len(keys)==len(taxa)==242
    raw=pd.read_csv(source,usecols=["accepted_key","taxon_name"],low_memory=False)
    t=pd.read_csv(D.S.MAP);assert len(t)==174 and t.species.is_unique
    lab=D.resolve(raw,keys,dict(zip(t.species,t.scheme+":"+t.section)))
    assert int((lab!="unmapped").sum())==100
    C,M,qa=distributions(taxa,mu,sd)
    i,j=np.triu_indices(242,1)
    n=np.array([len(t["z"]) for t in taxa])
    for m in range(2):
        x=D.corr(C[i,j],M[i,j,m])
        y,_=N.corrfit(C[i,j],M[i,j,m],N.nuisance(n,i,j,"count_adjusted"))
        np.testing.assert_allclose([x,y],N.REF[m],atol=1e-8,rtol=0)
    ref=pd.read_csv(REF)
    old=ref[(ref.panel=="global_section_spatial")&(ref.model=="full_covariance")].set_index("metric")
    rows=model(taxa,lab,C,M,C,M,"original",-1)
    for row in rows:
        assert row["gate"]
        np.testing.assert_allclose(row["beta"],old.loc[row["metric"],"beta"],atol=2e-6,rtol=0)
    fold=F.folds(d[["latitude","longitude"]].to_numpy(float))
    assert set(fold)=={0,1,2}
    support=[];qa_rows=[dict(fold=-1,**qa)]
    idx={k:i for i,k in enumerate(keys)}
    for f in range(3):
        sub=d.loc[fold!=f]
        subkeys=list(sub.groupby("accepted_key",sort=True).groups)
        ix=np.array([idx[k] for k in subkeys],int)
        sub_taxa,_,_=D.B.prepare(sub,"photo_equal")
        assert len(sub_taxa)==len(ix) and len(ix)>=10
        original_taxa=[taxa[a] for a in ix]
        C0=C[np.ix_(ix,ix)];M0=M[ix[:,None],ix[None,:],:]
        C1,M1,q=distributions(sub_taxa,mu,sd)
        qa_rows.append(dict(fold=f,**q))
        support.append(dict(deleted_fold=f,retained_records=len(sub),retained_taxa=len(ix),
            lost_taxa=242-len(ix),lost_records=len(d)-len(sub),retained_mapped_taxa=int((lab[ix]!="unmapped").sum()),
            retained_singletons=sum(len(t["z"])==1 for t in sub_taxa)))
        rows+=model(original_taxa,lab[ix],C0,M0,C0,M0,"matched_original",f)
        rows+=model(sub_taxa,lab[ix],C1,M1,C0,M0,"fold_deleted",f)
    assert len(rows)==14
    tab=pd.DataFrame(rows)
    comp=[]
    for f in range(3):
        for metric in N.METRICS:
            a=tab[(tab.fold==f)&(tab.metric==metric)&(tab.panel=="matched_original")].iloc[0]
            b=tab[(tab.fold==f)&(tab.metric==metric)&(tab.panel=="fold_deleted")].iloc[0]
            comp.append(dict(fold=f,metric=metric,matched_original_beta=a.beta,
                fold_deleted_beta=b.beta,difference=b.beta-a.beta if a.gate and b.gate else np.nan,
                both_gates=bool(a.gate and b.gate),same_sign=bool(np.sign(a.beta)==np.sign(b.beta))))
    out.mkdir(parents=True,exist_ok=False)
    for name,rr in (("fits",rows),("support",support),("climate_numerical",qa_rows),("comparison",comp)):
        table=pd.DataFrame(rr);table.to_csv(out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+table.to_csv(index=False)+name.upper()+"_END",flush=True)
    rec=dict(status="R1_SPATIAL_RECORD_SUPPORT_COMPLETE",records=157822,taxa=242,original_replay=True,
        folds=3,planned_fits=14,aggregate_only=True,
        interpretation="Descriptive geographic observation-deletion sensitivity; original scales and fixed covariance design; matched retained-taxon baseline, no calibrated CI, no new significance test. Not independent replication.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.receipt,a.out)
