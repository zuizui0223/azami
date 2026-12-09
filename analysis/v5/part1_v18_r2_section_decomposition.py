"""Supplemental V18 R2 section decomposition. No new covariance estimates.
Use the same source, full original taxon order, z scales and Vecchia graph.
Reproduce all 45 V18 fixed effects before fitting matched mapped baseline and
nested-climate decomposition. No change to the frozen global model.
"""
import argparse
import gc
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v169_observation_shared_geography as V
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_hierarchical_multiscale as M
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_integration import resolve

LOCK=Path("analysis/v5/V18_PART1_RESULTS_AND_R2_LOCK_20261209.md")
LOCK_BLOB="0f06eb2e33f685e176f65b158d2b0582a7887915"
SOURCE_BLOBS={
    "analysis/v5/part1_v169_observation_shared_geography.py":"38e2202df0ad515fa9da29dd535d1cded983b5e3",
    "analysis/v5/part1_grid_free_hierarchical_vecchia.py":"014a576e1a00bacbab47fa893434586f54e63d71",
    "analysis/v5/part1_grid_free_hierarchical_multiscale.py":"715c709dc3e8ef3d26af3eaf58da373b6371de33",
}
LEVELS=("among_taxa","within_taxon","among_minus_within")
PRIMARY=("among_taxa_within_section","within_section_minus_within_taxon")

def blob(path):
    b=Path(path).read_bytes()
    return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()

def frozen_reference():
    assert blob(LOCK)==LOCK_BLOB
    for path,h in SOURCE_BLOBS.items():assert blob(path)==h
    rows=[]
    for line in LOCK.read_text().splitlines():
        if not line.startswith("|"):continue
        s=[x.strip() for x in line.strip("|").split("|")]
        if len(s)!=5 or s[0] not in G.TRAITS or s[1] not in B.AXES:continue
        for level,cell in zip(LEVELS,s[2:],strict=True):
            b,p=map(float,cell.split("/"))
            rows.append(dict(trait=s[0],axis=s[1],level=level,beta_ref=b,holm_ref=p))
    assert len(rows)==45
    return pd.DataFrame(rows)

def projection(center=None):
    # Original A columns: 1, species mean x5, within x5, known flag, y.
    # Mapped only: known flag is constant 1, so remove that collinear column.
    # Split: section mean is equal-taxon mean of the sampled taxon means
    # within each original known section. Keep global z units, not new z scales.
    if center is None:
        T=np.eye(H.P+1)[:,np.r_[0:11,12]]
    else:
        center=np.asarray(center,float)
        assert center.shape==(5,)
        T=np.zeros((H.P+1,17))
        T[:11,:11]=np.eye(11)
        T[0,1:6]=-center
        T[0,11:16]=center
        T[12,16]=1.
    # Same random-effect design (intercept, original within-taxon slopes).
    np.testing.assert_array_equal(T[:,H.Q],np.eye(H.P+1)[:,H.Q])
    return T

def project_grams(T,grams,centers=None):
    out=[]
    for t,(A,ld) in zip(T,grams,strict=True):
        p=projection(None if centers is None else centers[t["label"]])
        g=p.T@A@p
        out.append(((g+g.T)/2,ld))
    return out

def mapped_fit(T,grams,ratios,centers=None):
    bl,ld=V.blocks(T,project_grams(T,grams,centers),ratios)
    n=sum(t["n"] for t in T)
    try:
        det=M.reml_details(bl,ld,n,uncertainty=True)
    except (np.linalg.LinAlgError,ValueError,FloatingPointError):
        # No alternate axes, regularization or subset selection after failure.
        p=bl.shape[1]-1
        det=dict(beta=np.full(p,np.nan),score_cov=np.full((p,p),np.nan),
            jack_cov=np.full((p,p),np.nan),loo=np.full((len(bl),p),np.nan),
            condition=np.nan,valid_delete_blocks=0,clusters=len(bl))
    return det,n

def coefficient(det,u,uncertainty,allow_test):
    val=float(u@det["beta"])
    loo=det["loo"]@u
    finite=loo[np.isfinite(loo)]
    C=det["score_cov"] if uncertainty=="block_score" else det["jack_cov"]
    var=float(u@C@u)
    if np.isfinite(var) and var>0 and np.isfinite(val):
        se=np.sqrt(var);crit=student_t.ppf(.975,det["clusters"]-1)
        lo,hi=val-crit*se,val+crit*se
        p=float(2*student_t.sf(abs(val/se),det["clusters"]-1)) if allow_test else np.nan
    else:
        lo=hi=p=np.nan
    return dict(beta=val,lo=lo,hi=hi,p=p,
        valid_delete_blocks=len(finite),delete_min=float(finite.min()) if len(finite) else np.nan,
        delete_max=float(finite.max()) if len(finite) else np.nan)

def emit(det,trait,spec,n):
    p=len(det["beta"])
    eye=np.eye(p);out=[]
    for j,axis in enumerate(B.AXES):
        if spec=="mapped_original":
            levels=((LEVELS[0],eye[j+1]),(LEVELS[1],eye[j+6]),(LEVELS[2],eye[j+1]-eye[j+6]))
        else:
            levels=(("among_taxa_within_section",eye[j+1]),("within_taxon",eye[j+6]),
                    ("among_sections",eye[j+11]),("within_section_minus_within_taxon",eye[j+1]-eye[j+6]),
                    ("among_sections_minus_within_section",eye[j+11]-eye[j+1]))
        for level,u in levels:
            primary=spec=="mapped_decomposed" and level in PRIMARY
            for uncertainty in ("block_score","delete_modeled_section"):
                # Only the 30 planned same-section slopes/contrasts enter
                # each exploratory family. Between-section inference is
                # descriptive: ten section means and five simultaneous axes.
                out.append(dict(trait=trait,spec=spec,axis=axis,level=level,uncertainty=uncertainty,
                    primary=primary,records=n,sections=det["clusters"],
                    **coefficient(det,u,uncertainty,primary)))
    return out

def selftest():
    V.selftest()
    rng=np.random.default_rng(19)
    n=25
    mu=rng.normal(size=5);center=rng.normal(size=5)
    w=rng.normal(size=(n,5));w-=w.mean(0)
    y=rng.normal(size=n)
    a=np.column_stack([np.ones(n),np.tile(mu,(n,1)),w,np.ones(n),y])
    t=projection(center);d=a@t
    np.testing.assert_allclose(d[:,1:6]+d[:,11:16],a[:,1:6])
    np.testing.assert_allclose(d[:,6:11],w)
    np.testing.assert_allclose(d[:,1:6]+d[:,6:11]+d[:,11:16],mu+w)
    np.testing.assert_allclose(t.T@(a.T@a)@t,d.T@d,atol=1e-10)
    # Marginalization is equivariant when the random-effect columns are retained.
    old,_=H.integrate_random(a.T@a,[.4,.2],H.Q)
    new,_=H.integrate_random(d.T@d,[.4,.2],H.Q)
    np.testing.assert_allclose(t.T@old@t,new,atol=1e-10)
    # Synthetic independent sections with known coefficients and heterogeneous
    # species means: recover exact three-level fixed effects after projection.
    taxa=[];grams=[];centers={}
    truth=rng.normal(size=16)
    for j in range(10):
        center=rng.normal(size=5);centers[str(j)]=center
        deviations=rng.normal(size=(4,5));deviations-=deviations.mean(0)
        for e in deviations:
            w=rng.normal(size=(40,5));w-=w.mean(0)
            mu=center+e
            d=np.column_stack([np.ones(40),np.tile(e,(40,1)),w,np.tile(center,(40,1))])
            yy=d@truth+rng.normal(scale=.001,size=40)
            a=np.column_stack([np.ones(40),np.tile(mu,(40,1)),w,np.ones(40),yy])
            taxa.append(dict(n=40,label=str(j),group=("known",str(j))))
            grams.append((a.T@a,0.))
    fit,_=mapped_fit(taxa,grams,[.4,.2,.5,.3],centers)
    np.testing.assert_allclose(fit["beta"],truth,atol=.002)
    assert fit["valid_delete_blocks"]==10
    print("PASS V18 projection, exact Gram identity and three-level synthetic recovery",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path)
    a=ap.parse_args()
    selftest()
    if a.self_test:return
    assert a.source is not None and a.receipt is not None and a.out is not None
    ref=frozen_reference()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=set(d.accepted_key);_,mean,sd=B.prepare(d,"photo_equal")
    single,_=trait_cohorts(a.source)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    old_s,old_v=M.reference_tables()
    replay=[];result=[];support=[];diag=[]
    for i,trait in enumerate(G.TRAITS):
        df=single[trait];taxa,_=G.prepare(df,trait,mean,sd)
        keys=list(df.groupby("accepted_key",sort=True).groups)
        lab=resolve(raw,keys,mp)
        # Preserve original maximal-endpoint indexing and random orders;
        # only filter after H.prepare, exactly as V16.9.
        T=H.prepare(taxa,lab,20261208+10000*i,H.M)
        theta=M.reference_theta(old_v,trait,"vecchia15")
        ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
        selected=[];grams=[]
        for t,k in zip(T,keys,strict=True):
            if k not in roster:continue
            selected.append(t);grams.append(H.vecchia_gram(t,ratio,scale))
        n=sum(t["n"] for t in selected)
        assert len(selected)==242 and n==[170064,186436,176047][i]
        bl,ld=V.blocks(selected,grams,ratios)
        global_det=V.fit(bl,ld,n)
        assert global_det["g"]==152
        replay+=V.emit(global_det,trait,"common242_original")
        mapped=[t for t in selected if t["label"]!="unmapped"]
        mg=[g for t,g in zip(selected,grams,strict=True) if t["label"]!="unmapped"]
        labels=np.array([t["label"] for t in mapped])
        assert len(mapped)==100 and len(set(labels))==10
        counts=pd.Series(labels).value_counts()
        centers={s:np.mean([t["A"][0,1:6] for t in mapped if t["label"]==s],axis=0) for s in sorted(counts.index)}
        for t in mapped:
            p=projection(centers[t["label"]])
            # Row-independent taxon means and exact observation identity.
            x=t["A"][:1]@p
            np.testing.assert_allclose(x[:,1:6]+x[:,11:16],t["A"][:1,1:6])
        mapped_n=sum(t["n"] for t in mapped)
        support.append(dict(trait=trait,global_taxa=242,global_records=n,
            mapped_taxa=len(mapped),mapped_records=mapped_n,known_sections=len(counts),
            multi_taxon_sections=int((counts>=2).sum()),single_taxon_sections=int((counts==1).sum()),
            unmapped_taxa=242-len(mapped),unmapped_records=n-mapped_n,
            section_center="equal_taxon_mean_of_sampled_taxon_means"))
        for spec,c in (("mapped_original",None),("mapped_decomposed",centers)):
            det,nn=mapped_fit(mapped,mg,ratios,c)
            assert nn==mapped_n and det["clusters"]==10
            result+=emit(det,trait,spec,nn)
            diag.append(dict(trait=trait,spec=spec,sections=det["clusters"],records=nn,
                fixed_design_condition=det["condition"],full_fit_finite=bool(np.isfinite(det["beta"]).all()),
                valid_delete_sections=det["valid_delete_blocks"],fixed_gp_range_km=scale))
        print("PASS",trait,"global replay design and mapped same-support models",flush=True)
        del T,taxa,selected,grams,mapped,mg;gc.collect()
    q=pd.DataFrame(replay)
    for _,ix in q.groupby("uncertainty").groups.items():
        assert len(ix)==45;q.loc[ix,"holm_p"]=multipletests(q.loc[ix,"p"],method="holm")[1]
    z=q[q.uncertainty=="block_score"].merge(ref,on=["trait","axis","level"],validate="one_to_one")
    assert len(z)==45
    np.testing.assert_allclose(z.beta,z.beta_ref,atol=5.1e-7,rtol=0)
    np.testing.assert_allclose(z.holm_p,z.holm_ref,rtol=2e-6,atol=1e-10)
    assert int((q[q.uncertainty=="block_score"].holm_p<.05).sum())==8
    assert int((q[q.uncertainty=="delete_modeled_block"].holm_p<.05).sum())==5
    print("PASS all 45 V18 points and adjusted block-score P values, original 8/5 support counts",flush=True)
    f=pd.DataFrame(result)
    assert len(f)==240
    f["holm30"]=np.nan
    for _,g in f[f.primary].groupby("uncertainty"):
        assert len(g)==30
        adj=multipletests(g.p.fillna(1),method="holm")[1]
        f.loc[g.index,"holm30"]=np.where(g.p.notna(),adj,np.nan)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,tab in (("v18_replay",q),("section_slopes",f),("section_support",pd.DataFrame(support)),("section_diagnostics",pd.DataFrame(diag))):
        assert not set(tab)&{"accepted_key","obs_id","latitude","longitude","taxon_name"}
        tab.to_csv(a.out/(name+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(
        status="V18_SECTION_AUDIT_COMPLETE",source=prov,
        source_blobs=SOURCE_BLOBS,lock_blob=LOCK_BLOB,
        map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),
        global_roster=242,mapped_roster=100,known_sections=10,
        replay_rows=90,section_rows=240,planned_primary_per_uncertainty=30,
        no_new_covariance_fit=True,no_new_geography_model=True,no_main_change=True,
        fixed_covariance_and_original_z_scales=True,
        comparison="same mapped taxa original vs explicit section mean and within-section centered taxon means, original within-taxon deviations",
        limitations="Small ten-section modeled-block inference is exploratory and not calibrated for few clusters. Between-section slopes and between-section minus within-section contrasts descriptive only. Singleton sections have no same-section taxon contrast. Historical regional classifications, incomplete coverage and geographical/phylogenetic confounding. No causal section mediation or independent replication."
        ),indent=2)+"\n")
    for name,tab in (("SUPPORT",pd.DataFrame(support)),("DIAGNOSTICS",pd.DataFrame(diag)),("SECTION_SLOPES",f)):
        print(name+"_BEGIN\n"+tab.to_csv(index=False,float_format="%.10g")+name+"_END",flush=True)

if __name__=="__main__":main()
