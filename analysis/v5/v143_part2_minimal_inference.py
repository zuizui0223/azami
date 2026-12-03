"""Verify and assemble only the locked Result 3 and Result 4 evidence.

Aggregate archives only, no protected inputs, refits, new hypothesis tests,
or change of multiplicity families. Original hierarchical failure remains
recorded; the trait-block family is an exploratory diagnostic.
"""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

SOURCES = {
    "candidate": (15610625405, "bb89879ab514ec1de03e3c67ca756c9de4430763e2c4250debe62264f68f8d1e"),
    "r_geometry": (15673654139, "e3d4b2b5b4c1a22f9f2f8fdd468892db3791b469d7cbb485600b84a97d2a2d1a"),
    "gaussian": (15673766967, "b0ad86832341e7d8f48b1be5e1c8c5b5abc54bc7eb36b88cea4a7e29032a875f"),
    "joint_tests": (15684451825, "2762a830cee2a17c5c51b282d238a25c426c6c4fd7950956e5fc99299b30d033"),
    "tails": (15669847386, "7871c0a76c1a6c0bc68b5750f9310165ffd205e5ec842d7cafee45e69d0a1a2e"),
    "shared_tails": (15675946639, "8e4f14e117ba2ff53141f0a87339679228a99057f7cd33ebd7d0cb1a658a64c8"),
    "shared_density": (15682118694, "67934f5563f196f8c7073108d13d8be371f372034ce36f0f10b144c40258ea4f"),
    "broad_scan": (15668372209, "f2048affd49cfced2bbd05cd2332ccef58f2233b1d68621ea447887f74e61f18"),
}
SPECIES = ("Cirsium arvense", "Cirsium vulgare")
TRAITS = ("chroma", "angle", "outline")


def check(x, message):
    if not x:
        raise ValueError(message)


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-8, atol=1e-10)


def load(directory, key):
    aid, sha = SOURCES[key]
    path = directory / ("github-actions-artifact-%d.zip" % aid)
    data = path.read_bytes()
    check(hashlib.sha256(data).hexdigest() == sha, key + " SHA256 mismatch")
    z = zipfile.ZipFile(io.BytesIO(data))
    check(z.testzip() is None, key + " CRC failure")
    return z


def table(z, name):
    return pd.read_csv(z.open(name + ".csv"))


def row(d, **filters):
    mask = np.ones(len(d), bool)
    for key, value in filters.items():
        mask &= d[key].eq(value).to_numpy()
    f = d.loc[mask]
    check(len(f) == 1, "ambiguous or missing row: " + repr(filters))
    return f.iloc[0]


def holm_check(d, p, adjusted):
    close(multipletests(d[p].to_numpy(), method="holm")[1], d[adjusted].to_numpy())


def main(directory, out):
    out.mkdir(parents=True, exist_ok=True)
    z = {k: load(directory, k) for k in SOURCES}
    with zipfile.ZipFile(io.BytesIO(z["candidate"].read("V14_3_aggregate_evidence_candidate.zip"))) as original:
        check(original.testzip() is None, "nested original CRC")
        occ = table(original, "tables/r3_climatic_occupancy")
        climate = pd.concat([table(original, "tables/r3_climate_volume_arvense"),
                             table(original, "tables/r3_climate_volume_vulgare")], ignore_index=True)
        trait = table(original, "tables/r3_trait_volume_intervals")
    rg = z["r_geometry"]
    receipt = json.loads(rg.read("original_geometry_replay_receipt.json"))
    check(receipt["max_absolute_difference"] == 0 and receipt["rows"] == 4, "original geometry not replayed")
    geometry = table(rg, "original_geometry_replay")
    core_r = table(rg, "core_membership")
    core_g = table(z["gaussian"], "core_membership")
    common = ["species", "category", "cells", "observed_cells", "fraction"]
    pd.testing.assert_frame_equal(core_r[common], core_g[common], check_exact=False, rtol=1e-8, atol=1e-10)
    joint_r = table(rg, "joint_membership")
    joint_g = table(z["gaussian"], "joint")
    rank = table(z["gaussian"], "rank").query("scope == 'geographic_32_splits'").copy()
    check(len(rank) == 2, "rank family incomplete")
    holm_check(rank, "p", "holm2_primary")

    result3 = []
    for sp, expected in zip(SPECIES, [(30,30,90,93,5689,5916), (177,190,445,473,19240,20645)]):
        o = row(occ, species=sp, coverage=.95)
        v = row(climate, species=sp)
        t = row(trait, species=sp, metric="shared_fraction")
        check(v.successful == v.attempted == t.successful == t.attempted == 199, "bootstrap cohort drift")
        cr = row(geometry, species=sp, space="climate_raw")
        tr = row(geometry, species=sp, space="trait")
        close(cr.volume_ratio, v.estimate)
        close(tr.intersection / tr.comparison_volume, t.estimate)
        c = row(core_r, species=sp, category="shared_native_novel_HDR")
        other = core_r[core_r.species == sp]
        check(other.observed_cells.sum() == c.cells, "core count mismatch")
        a = row(joint_r, species=sp, category="climate_novel_trait_familiar")
        n = row(joint_r, species=sp, category="both_novel")
        s = row(joint_g, species=sp, scope="geographic_32_splits", group="introduced",
                domain="inside", category="climate_novel_trait_familiar")
        close(c.fraction, c.observed_cells/c.cells)
        close(a.conditional_familiar_given_climate_novel,
              a.observed_cells/(a.observed_cells+n.observed_cells))
        close(s.conditional_familiar_given_climate_novel, s.category_cell_draws/s.climate_novel_cell_draws)
        check((c.observed_cells,c.cells,a.observed_cells,a.observed_cells+n.observed_cells,
               s.category_cell_draws,s.climate_novel_cell_draws) == expected, "frozen membership drift")
        q = row(rank, species=sp)
        result3.append(dict(species=sp, pca_env_outside_core95_density=o.outside_density,
                            pca_env_D=o.D, raw_climate_volume_ratio=v.estimate,
                            climate_q0125=v.q0125, climate_q9875=v.q9875,
                            expansion_interval_support=bool(v.q0125>1),
                            novel_trait_shared_volume=t.estimate, trait_q0125=t.q0125,
                            trait_q9875=t.q9875, majority_interval_support=bool(t.q0125>.5),
                            core95_trait_familiar_cells=int(c.observed_cells),
                            core95_novel_cells=int(c.cells),
                            core95_familiar_fraction=c.fraction,
                            raw_gaussian_trait_familiar_cells=int(a.observed_cells),
                            raw_gaussian_climate_novel_cells=int(a.observed_cells+n.observed_cells),
                            raw_gaussian_familiar_fraction=a.conditional_familiar_given_climate_novel,
                            heldout_split_pooled_familiar_draws=int(s.category_cell_draws),
                            heldout_split_pooled_climate_novel_draws=int(s.climate_novel_cell_draws),
                            pooled_familiar_fraction=s.conditional_familiar_given_climate_novel,
                            rho_within_region=q.rho_within_region, rarity_regions=int(q.blocks),
                            rarity_cells=int(q.cells), rarity_p=q.p, rarity_holm2=q.holm2_primary,
                            rarity_positive_support=bool(q.rho_within_region>0 and q.holm2_primary<.05)))
    r3 = pd.DataFrame(result3)

    # Historical families are checked intact; do not calculate narrower adjusted P values.
    tests = table(z["joint_tests"], "joint_tests")
    coeff = table(z["joint_tests"], "original_coefficients_replay")
    check(len(tests)==16 and len(coeff)==24 and tests.status.eq("estimated").all(), "original test family drift")
    for f, count in [("omnibus",4),("trait_block",12)]:
        u=tests[tests.test_family==f]
        check(len(u)==count, "joint family size drift")
        holm_check(u,"p","holm_full_family")
    holm_check(coeff,"p_score","original_holm24")
    check(not tests.hierarchical_supported.any(), "historical gate unexpectedly changed")
    block=tests[tests.test_family=="trait_block"].copy()
    block["reporting_scope"]="exploratory_trait_specific_not_hierarchical_confirmation"
    result4=[]
    for _, t in block.iterrows():
        vals=dict(species=t.species, definition=t.definition, trait=t.test,
                  pairs=int(t.pairs), regions=int(t.regions), joint_p=t.p,
                  joint_holm12=t.holm_full_family,
                  historical_omnibus_holm4=t.omnibus_holm4,
                  historical_hierarchical_supported=bool(t.hierarchical_supported),
                  interpretation=block.reporting_scope.iloc[0])
        for term, key in (("directional","linear"),("quadratic","quadratic")):
            c=row(coeff,species=t.species,definition=t.definition,trait=t.test,term=term)
            vals.update({key:c.coefficient,key+"_lo":c.lo,key+"_hi":c.hi,
                         key+"_p":c.p_score,key+"_holm24":c.original_holm24})
        result4.append(vals)
    r4=pd.DataFrame(result4)

    tails=table(z["tails"],"novel_tail_all_traits")
    check(len(tails)==12,"tail family incomplete")
    holm_check(tails,"p","holm12_tail_extension")
    close(tails.comparison-tails.reference,tails.difference)
    shared=table(z["shared_tails"],"tails")
    agreement=table(z["shared_tails"],"agreement")
    check((agreement.pairs==agreement.same_pair_membership).all(),"pair boundary agreement failed")
    dens=table(z["shared_density"],"curves")
    sc=table(z["shared_density"],"coefficients")
    shape=table(z["shared_density"],"shape")
    cohorts=table(z["shared_density"],"cohort")
    check(len(dens)==1212 and len(sc)==24 and len(shape)==12 and len(cohorts)==4,"curve grid family incomplete")
    check(dens[["density_analogous","density_novel"]].gt(0).all().all(),"nonpositive KDE")
    sensitivity=[]
    for sp, pair_counts in zip(SPECIES, [(30,27),(146,130)]):
        for subset, num in zip(("all_pairs","both_inside"),pair_counts):
            co=row(cohorts,species=sp,subset=subset)
            check(co.pairs==num,"shared cohort count drift")
            for tr in TRAITS:
                for tail in ("low","high"):
                    q=row(shared,species=sp,trait=tr,tail=tail,boundary="replayed_R",subset=subset)
                    alt=row(shared,species=sp,trait=tr,tail=tail,boundary="independent_Gaussian",subset=subset)
                    close(q[["analogous","novel","difference"]].astype(float),alt[["analogous","novel","difference"]].astype(float))
                    close(q.novel-q.analogous,q.difference)
                    check(q.pairs==num,"frequency pairing drift")
                    if subset=="all_pairs":
                        old=row(tails,species=sp,trait=tr,contrast="novel_"+tail)
                        close([q.analogous,q.novel,q.difference],[old.reference,old.comparison,old.difference])
                for term in ("directional","quadratic"):
                    c=row(sc,species=sp,subset=subset,trait=tr,term=term)
                    check(c.pairs==num,"curve pairing drift")
                    if subset=="all_pairs":
                        old=row(coeff,species=sp,definition="native_core95",trait=tr,term=term)
                        close(c[["coefficient","lo","hi","native_center","native_sd"]].astype(float),
                              old[["coefficient","lo","hi","native_center","native_sd"]].astype(float))
                a=row(sc,species=sp,subset=subset,trait=tr,term="directional")
                b=row(sc,species=sp,subset=subset,trait=tr,term="quadratic")
                g=dens[(dens.species==sp)&(dens.subset==subset)&(dens.trait==tr)]
                check(len(g)==101 and g.pairs.eq(num).all(),"curve grid drift")
                close(g.log_relative_enrichment,a.coefficient*g.native_z+b.coefficient*g.native_z**2)
                close(g.relative_enrichment,np.exp(g.log_relative_enrichment))
                qq=(g.density_novel/g.density_analogous)/g.relative_marginal_density_ratio
                close(qq,qq.iloc[0])
                sh=row(shape,species=sp,subset=subset,trait=tr)
                check(sh.supported_grid_points==g.support_status.eq("descriptive").sum(),"support flag drift")
                t=row(shared,species=sp,trait=tr,tail="low",boundary="replayed_R",subset=subset)
                sensitivity.append(dict(species=sp,subset=subset,trait=tr,pairs=num,regions=int(co.regions),
                    analogous_records=int(co.analogous_records),novel_records=int(co.novel_records),
                    low_tail_analogous=t.analogous,low_tail_novel=t.novel,low_tail_difference=t.difference,
                    low_tail_pointwise_lo=t.ci025,low_tail_pointwise_hi=t.ci975,
                    linear=a.coefficient,quadratic=b.coefficient,quadratic_pointwise_lo=b.lo,
                    quadratic_pointwise_hi=b.hi,supported_grid_points=int(sh.supported_grid_points),
                    inference="descriptive_conditional_sensitivity" if subset=="both_inside" else "original_all_pairs"))
    broad=table(z["broad_scan"],"unified_tests")
    check(len(broad)==144,"broad scan family incomplete")
    holm_check(broad,"p","holm144_all")
    check(not (broad.holm144_all<.05).any(),"historical broad scan changed")
    widths=table(z["tails"],"range_width_all_traits")
    check(len(widths)==6 and not widths.bonf6_interval_excludes_zero.any(),"historical expanded width decision changed")

    r3.to_csv(out/"result3_locked.csv",index=False)
    r4.to_csv(out/"result4_trait_tests.csv",index=False)
    tails.to_csv(out/"result4_tail_interpretation.csv",index=False)
    pd.DataFrame(sensitivity).to_csv(out/"result4_shared_support_sensitivity.csv",index=False)
    dens.to_csv(out/"result4_plotting_curves.csv",index=False)
    tests[tests.test_family=="omnibus"].to_csv(out/"historical_omnibus_retained.csv",index=False)
    receipt=dict(status="PART2_MINIMAL_INFERENCE_VERIFIED",sources={k:dict(artifact=v[0],sha256=v[1]) for k,v in SOURCES.items()},
                 counts={"result3_species":2,"trait_blocks":12,"original_coefficients":24,"tail_endpoints":12,
                         "curve_rows":1212,"sensitivity_rows":12,"historical_omnibus":4,"historical_broad_tests":144},
                 new_hypothesis_tests=0,original_hierarchical_discoveries=0,
                 primary_core95_trait_block_supported=[dict(species=a.species,trait=a.trait,holm12=a.joint_holm12)
                       for _,a in r4[(r4.definition=="native_core95")&(r4.joint_holm12<.05)].iterrows()],
                 interpretation="Separate exploratory trait-family evidence only. No change to prior gate or multiplicity. Inside-pair sensitivity is descriptive.",
                 limitations="Aggregate-only replay audit; not independent refitting or biological replication. Contemporary native phenotype support is not ancestral genetic variation or fitness.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("Verified all pinned evidence and exported minimal Part II tables; no new statistical tests.")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--inputs",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    main(args.inputs,args.output)
