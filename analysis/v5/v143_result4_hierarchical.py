"""Result 4: fixed joint score tests of the original continuous six-term model.

No new predictor, matching, phenotype eligibility, or climate definition.
Complete-null sign enumeration and nuisance-adjusted conditional score sign
enumeration use the original geographical regions. The latter is approximate.
Only aggregate results are exported. The native-HDR sensitivity stays descriptive.
"""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5.v143_core95_boundary_profile import load_ref,read,check

ROOT=n.ROOT
OUT=ROOT/"result4_hierarchical"
REF=Path("work/continuous_reference.zip")
REF_SHA="4e82494de32ca775f24c5b443430cc3916f50cafdb73a3f622b062b032428bcd"


def quadratic_score(q,flips):
    """Self-normalized quadratic score, with a sign-invariant denominator.

    Projection onto the columns of the uncentered block-score matrix
    is numerically equivalent to S' (q'q)^-1 S when full rank. Column
    normalization only conditions the SVD; it does not change the statistic.
    No regularization or data-selected dimensionality.
    """
    q=np.asarray(q,float);flips=np.asarray(flips,float)
    check(q.ndim==2 and flips.shape[1]==len(q),"score shape mismatch")
    check(np.isfinite(q).all(),"nonfinite regional score")
    np.testing.assert_array_equal(flips[0],np.ones(len(q)))
    norms=np.linalg.norm(q,axis=0)
    scaled=np.divide(q,norms,out=np.zeros_like(q),where=norms>0)
    u,s,_=np.linalg.svd(scaled,full_matrices=False)
    rank=int(np.sum(s>(max(scaled.shape)*np.finfo(float).eps*s[0]))) if len(s) and s[0]>0 else 0
    meta=dict(score_rank=rank,df=q.shape[1],regions=len(q),patterns=len(flips))
    if rank!=q.shape[1]:
        return dict(**meta,status="rank_deficient",statistic=np.nan,p=1.)
    stat=np.sum((flips@u)**2,axis=1)
    check(np.isfinite(stat).all(),"nonfinite statistic")
    check(np.max(stat)<=len(q)+1e-8,"quadratic score exceeds region count")
    return dict(**meta,status="estimated",statistic=float(stat[0]),
                p=float(np.mean(stat>=stat[0]-1e-12)))


def joint_score(d,tested):
    tested=np.asarray(tested,int)
    nuisance=np.setdiff1d(np.arange(6),tested)
    beta,s,h=n.fit_raw(d,nuisance)
    np.testing.assert_array_equal(beta[tested],np.zeros(len(tested)))
    if len(nuisance):
        np.testing.assert_allclose(s[:,nuisance].sum(0),0,atol=1e-6,rtol=0)
        q=s[:,tested]-s[:,nuisance]@np.linalg.solve(
            h[np.ix_(nuisance,nuisance)],h[np.ix_(nuisance,tested)])
    else:
        # The complete null is the exact weighted pair-feature contrast.
        expected=np.zeros_like(s)
        np.add.at(expected,d["p"],(d["w"]*(d["y"]-.5))[:,None]*d["f"])
        np.testing.assert_allclose(s,expected,atol=1e-10,rtol=0)
        q=s[:,tested]
    g=d["blocks"]
    return quadratic_score(n.group_sums(q,g),n.sign_patterns(g))


def self_test():
    rng=np.random.default_rng(1457)
    q=rng.normal(size=(9,6))
    flips=n.sign_patterns(np.arange(9))
    a=quadratic_score(q,flips)
    explicit=flips@q
    v=np.einsum("ij,jk,ik->i",explicit,np.linalg.inv(q.T@q),explicit)
    np.testing.assert_allclose(a["statistic"],v[0],atol=1e-10)
    np.testing.assert_allclose(a["p"],np.mean(v>=v[0]-1e-12),atol=1e-14)
    for x in (-q,q*np.array([.001,8.,3.,.6,13.,.2])):
        aa=quadratic_score(x,flips)
        np.testing.assert_allclose([a["statistic"],a["p"]],[aa["statistic"],aa["p"]],atol=1e-10)
    v1=flips@q[:,0]
    aa=quadratic_score(q[:,:1],flips)
    np.testing.assert_allclose(aa["p"],np.mean(abs(v1)>=abs(v1[0])-1e-12))
    assert quadratic_score(np.column_stack([q[:,0],q[:,0]]),flips)["status"]=="rank_deficient"
    # Real profiled state/conditional fit smoke test, balanced arms per pair.
    z=rng.normal(size=(144,3))
    d=dict(z=z,f=n.features(z),p=np.repeat(np.arange(18),8),
           y=np.tile(np.repeat([0.,1.],4),18),w=np.full(144,.25),
           blocks=np.repeat(np.arange(9),2))
    for test in (np.arange(6),[0,3],[1,4],[2,5]):
        a=joint_score(d,test)
        assert a["status"]=="estimated" and 0<=a["p"]<=1
    print("Synthetic full/partial-null, rank, scale, sign and scalar equivalence checks passed.",flush=True)


def analyze(sp,definition,nn,c,pairs,fn,fi,reference,old_cohort,out):
    nv,ni,nw=n.joint_records(fn,nn,n.COLS,False)
    iv,ii,_=n.joint_records(fi,c,n.COLS,False)
    check(len(nv)==n.EXPECTED[sp][4],"native observation count drift")
    cuts,lo,hi=n.native_cuts(nv,nw)
    nc,nvalid=n.rank_codes(nv,cuts,lo,hi)
    check(nvalid.all(),"native reference invalid")
    support=np.bincount(nc,minlength=n.K)>0
    check(support.sum()==125,"native joint bins drift")
    hist,tot,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    codes,valid=n.rank_codes(iv,cuts,lo,hi)
    valid &= support[codes]
    np.testing.assert_array_equal(np.bincount(ii[valid],minlength=len(c)),kept)
    left=np.concatenate([l for l,r in pairs]);right=np.concatenate([r for l,r in pairs])
    g=c.iloc[left].block.to_numpy()
    np.testing.assert_array_equal(g,c.iloc[right].block.to_numpy())
    original=n.fit(hist[left],hist[right],n.X,np.arange(6))[0]
    np.testing.assert_allclose(original,n.EXPECTED_BETA[(sp,definition)],atol=1e-6,rtol=0)
    center,scale,_=n.native_reference(nv,ni,nw,len(nn))
    d=n.raw_pairs(iv,ii,valid,left,right,kept,center,scale,g)
    d_rank=n.raw_pairs(iv,ii,valid,left,right,kept,center,scale,g)
    d_rank["f"]=n.X[codes[valid&np.isin(ii,np.r_[left,right])]]
    _,score,_=n.state(d_rank,original)
    np.testing.assert_allclose(score.sum(0),0,atol=1e-6,rtol=0)
    meta=dict(species=sp,definition=definition,pairs=len(left),regions=len(np.unique(g)))
    cohort=dict(**meta,native_records=len(nv),native_cells=len(nn),
              analogous_records=int(kept[left].sum()),novel_records=int(kept[right].sum()),
              excluded_analogous=int((tot[left]-kept[left]).sum()),
              excluded_novel=int((tot[right]-kept[right]).sum()))
    oldc=old_cohort[(old_cohort.species==sp)&(old_cohort.definition==definition)]
    check(len(oldc)==1,"cohort reference missing")
    for k,v in cohort.items():
        check(oldc.iloc[0][k]==v,"original cohort drift: "+k)
    out["cohort"].append(cohort)
    # Verify every original single-coefficient fit and score p-value.
    beta,cov,crit,rows=n.inference(d)
    ref=reference[(reference.species==sp)&(reference.definition==definition)]
    check(len(ref)==6 and len(rows)==6,"coefficient reference drift")
    for row in rows:
        j=n.NAMES.index(row["trait"]);k=j+3*(row["term"]=="quadratic")
        row=dict(**meta,native_center=float(center[j]),native_sd=float(scale[j]),
                 old_rank_coefficient=float(original[k]),**row)
        old=ref[(ref.trait==row["trait"])&(ref.term==row["term"])].iloc[0]
        keys=["coefficient","se","lo","hi","native_center","native_sd","old_rank_coefficient"]
        np.testing.assert_allclose([row[k] for k in keys],[float(old[k]) for k in keys],rtol=1e-7,atol=1e-8)
        np.testing.assert_allclose(row["p_score"],float(old.p_score),rtol=0,atol=1e-12)
        row["original_holm24"]=float(old.holm_all24)
        row["original_holm_definition12"]=float(old.holm_definition12)
        out["coefficients"].append(row)
    for label,test in [("omnibus",np.arange(6))]+[(t,[j,j+3]) for j,t in enumerate(n.NAMES)]:
        try:
            a=joint_score(d,test)
        except (ValueError,np.linalg.LinAlgError,AssertionError) as e:
            a=dict(status="fit_failed",reason=str(e),statistic=np.nan,p=1.,
                   score_rank=np.nan,df=len(test),regions=len(np.unique(g)),
                   patterns=2**len(np.unique(g)))
        row=dict(**meta,test=label,**{k:v for k,v in a.items() if k!="regions"})
        row["test_family"]="omnibus" if label=="omnibus" else "trait_block"
        row["null_type"]="complete_null_region_label_exchange" if label=="omnibus" else "partial_null_nuisance_adjusted_score_sign"
        out["tests"].append(row)
    print(sp,definition,"original coefficients and p-values reproduced; joint tests completed.",flush=True)


def species(sp,sn,si,transform,edges,nat,inv,reference,old_cohort,out):
    fn,fi=n.eligible(sn),n.eligible(si)
    nn=n.make_cells(sn,True);full=n.make_cells(si,True)
    ex=n.EXPECTED[sp]
    check((len(nn),len(full))==ex[:2],"full cell cohort drift")
    coords=transform(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    labeled=si.loc[inside].copy()
    labeled["novel"]=(~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    c=n.make_cells(labeled);c=c.loc[c.novel!=.5].reset_index(drop=True)
    pairs=n.match_cells(c)
    check(sum(len(l) for l,r in pairs)==ex[2],"core95 pair count drift")
    analyze(sp,"native_core95",nn,c,pairs,fn,fi,reference,old_cohort,out)
    hc=n.head_cells(si,transform,edges)[["i","j","u","v"]]
    c=full.merge(hc,on=["i","j"],validate="one_to_one")
    u,v=c.u.to_numpy(),c.v.to_numpy()
    c=c.loc[inv[u,v]>0].reset_index(drop=True);u,v=c.u.to_numpy(),c.v.to_numpy()
    c["novel"]=(inv[u,v]>nat[u,v]).astype(int)
    pairs=n.match_cells(c)
    check(sum(len(l) for l,r in pairs)==ex[3],"density-surplus pair count drift")
    analyze(sp,"density_surplus",nn,c,pairs,fn,fi,reference,old_cohort,out)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with load_ref(REF,REF_SHA) as old:
        reference=read(old,"continuous_coefficients")
        old_cohort=read(old,"cohort")
        check(len(reference)==24 and len(old_cohort)==4,"archive shape drift")
        auth=n.authority_source((ROOT/"private/authority350.zip").read_bytes())
        wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
        check(len(wild)==297622,"wild roster drift")
        wild["_cell"]=n.angular_cells(wild.latitude,wild.longitude)
        wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
        check(len(wild)==144178,"dedup drift")
        land=n.background_mesh(auth)
        wild,land,_=n.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
        measured=n.load_three_axis(ROOT/"private/original-measured.csv.gz")
        wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
        frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
        out={"cohort":[],"coefficients":[],"tests":[]}
        for sp,rows in wild.groupby("taxon_name"):
            env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
            complete=rows.dropna(subset=list(n.VARIABLES))
            sn=complete.loc[complete.range_state=="native"];si=complete.loc[complete.range_state=="introduced"]
            tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
            check(abs(1-abs(nat-inv).sum()/2-frozen["species"][sp]["PCA_env_background_corrected_Schoener_D"])<1e-5,"climate overlap drift")
            species(sp,sn,si,tr,edges,nat,inv,reference,old_cohort,out)
        tests=pd.DataFrame(out["tests"]);coef=pd.DataFrame(out["coefficients"])
        check(len(tests)==16 and len(coef)==24 and len(out["cohort"])==4,"output family incomplete")
        check(not tests.duplicated(["species","definition","test"]).any(),"duplicate test")
        check(tests.test_family.value_counts().to_dict()=={"trait_block":12,"omnibus":4},"family size drift")
        tests["holm_full_family"]=tests.groupby("test_family").p.transform(lambda v:multipletests(v,method="holm")[1])
        tests["holm_definition_family"]=tests.groupby(["test_family","definition"]).p.transform(lambda v:multipletests(v,method="holm")[1])
        om=tests[tests.test=="omnibus"].set_index(["species","definition"])["holm_full_family"]
        tests["omnibus_holm4"]=[om.loc[(sp,de)] for sp,de in zip(tests.species,tests.definition)]
        tests["hierarchical_supported"]=(tests.status=="estimated")&(tests.holm_full_family<.05)&(tests.omnibus_holm4<.05)
        tests["primary_core95"]=tests.definition.eq("native_core95")
        np.testing.assert_allclose(multipletests(coef.p_score,method="holm")[1],coef.original_holm24,atol=1e-12,rtol=0)
        coef.to_csv(OUT/"original_coefficients_replay.csv",index=False)
        tests.to_csv(OUT/"joint_tests.csv",index=False)
        pd.DataFrame(out["cohort"]).to_csv(OUT/"cohort.csv",index=False)
        receipt=dict(status="RESULT4_HIERARCHICAL_TESTS_COMPLETE",reference_sha256=REF_SHA,
                     counts={k:len(v) for k,v in out.items()},
                     omnibus_family=4,trait_family=12,original_coefficients_replayed=True,
                     scope="Exploratory continuous six-feature omnibus and partial-null trait tests; no causal selection inference; Result 3 unchanged.",
                     inference="Complete null requires regional exchangeability; partial-null nuisance score sign enumeration approximate.",
                     gate="own-context Holm4 omnibus and Holm12 trait block both <0.05; no post-result family changes")
        (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("Hierarchical aggregate testing complete.",flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
