"""Read-only R2 reporting from the two frozen coefficient tables, no source or fit."""
import argparse
import csv
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent/"results"
HANDOFF=Path(__file__).resolve().parents[2]/"manuscripts/v5_two_part_20261126/V143_R2_COMPACT_METHODS_RESULTS.md"
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
Z=1.959963984540054
TOL=1e-9

def read(path):
    with path.open(newline="",encoding="utf-8") as handle:
        return list(csv.DictReader(handle))

def key(row):
    return int(row["degrees"]),row["trait"],row["axis"]

def require(condition, message):
    if not condition:
        raise ValueError(message)

def indexed(rows):
    out={key(r):r for r in rows}
    expected={(d,t,a) for d in (1,5) for t in TRAITS for a in AXES}
    require(len(rows)==len(out)==30 and set(out)==expected,"R2 key inventory drift")
    return out

def main():
    original=indexed([r for r in read(ROOT/"native_seasonality/v5_signed_pairs_seasonal.csv")
                      if r["sample"]=="all_cells" and r["scale"]=="within_pair"])
    model=indexed(read(ROOT/"v143_regional_covariance_sensitivity/r2_regional_intervals_log_precision.csv"))
    diffs={"point":0.0,"bootstrap":0.0,"variance":0.0,"interval":0.0}
    positive=[]
    for k,r in model.items():
        o=original[k]
        b,se,lo,hi=(float(r[c]) for c in ("beta","conditional_model_se","conditional_model_lo","conditional_model_hi"))
        parts=[float(r[c]) for c in ("residual_spatial_variance","taxon_slope_variance","section_slope_variance")]
        require(r["converged"]=="True" and se>0 and all(v>=0 and math.isfinite(v) for v in parts),
                f"Invalid covariance at {k}")
        checks={"point":abs(b-float(o["beta"])),
                "bootstrap":max(abs(float(r["original_bootstrap_lo"])-float(o["lo"])),
                                abs(float(r["original_bootstrap_hi"])-float(o["hi"]))),
                "variance":abs(se*se-sum(parts)),
                "interval":max(abs(lo-(b-Z*se)),abs(hi-(b+Z*se)))}
        for label,value in checks.items():
            require(math.isfinite(value) and value<=TOL,f"Frozen {label} drift at {k}: {value}")
            diffs[label]=max(diffs[label],value)
        if lo>0 or hi<0:
            positive.append(k)
    require(set(positive)=={(1,"angle","annual_rain"),(5,"angle","annual_rain"),
                            (1,"chroma","precipitation_seasonality"),(5,"chroma","precipitation_seasonality"),
                            (1,"angle","radiation")},"Pointwise support inventory drift")
    return model,diffs


INTRO = "# Result 2 — climatic associations of capitulum orientation and chroma\n\nAuthor-approved R2 manuscript handoff (9 December 2026). The adopted regional estimator, 1° primary display, 5° coarser-support sensitivity and all 30 frozen coefficients and uncertainty summaries are unchanged. This update includes the existing radiation–angle result in the ecological interpretation without creating a new testing family. R1, R3 and R4 are outside this update.\n\n## Methods — regional trait–climate associations\n\nOf 157,822 native-range observations (242 accepted taxon keys) with complete measurements of three photographic traits and five climatic variables, we retained taxa with at least 40 observations and eight occupied cells per grain. We calculated taxon × cell medians of climate and phenotype at 1° (63 eligible taxa, 7,117 cells, 153,843 observations) and repeated the same workflow at 5° (31 taxa, 814 cells, 132,998 observations) as a coarse-support sensitivity. This design follows a precedent in plant functional biogeography (Swenson et al., 2012). A retrospective support-only comparison of 0.5°, 1°, 2° and 5° showed that 1° retained 90% of the taxa and 99.2% of observations eligible at 0.5°, while reducing singleton cells from 32.8% to 22.7%; 5° increased the median cell count from 5 to 20.5 observations but reduced taxon coverage and increased observed within-cell climatic heterogeneity. Neither grain is a demonstrated biological optimum; angular cell areas vary with latitude and the two eligible taxon sets differ.\n\nWe quantified standardized partial associations of three traits (image-referenced capitulum angle, photographic CIELAB chroma and outline aspect ratio) with five CHELSA climate variables: annual precipitation (BIO12), mean annual temperature (BIO1), mean surface downwelling shortwave radiation (RSDS), temperature seasonality (BIO4) and precipitation seasonality (BIO15). Larger image-referenced angles correspond to more downward presentation in the image plane. We retained the original climate-only cross-sector eligible taxon-pair design, grain-specific equal-taxon standardization and 24 draws of eight occupied cells per taxon. For R2, all Cartesian endpoint differences within eligible pairs are centered, removing differences in taxon means. The same coefficients are obtained by pooling the endpoint within-taxon covariances with the historical equal-pair/equal-draw weights. Thus all five predictors enter the same weighted within-taxon projection, and taxon contributions depend on their participation in eligible pairs, not simply on equal taxon weight.\n\nFor uncertainty, we propagated fitted taxon- and known-section-level random intercept/slope covariance and within-taxon Matérn (3/2) spatial residual covariance (Vecchia approximation with 15 predecessors) through the fixed linear estimator. Covariance parameters were fitted separately for each trait and grain; the reported 95% normal intervals are conditional and pointwise. The original bootstrap intervals and historical 30-comparison Holm assessment were retained, together with the existing shared geographic-block sensitivity. The Matérn calculation changes the uncertainty estimate, not the original regression coefficient.\n\n## Results — contrasting climatic associations of orientation and chroma\n\nWithin the regional analysis, image-referenced capitulum angle increased with annual precipitation at both grains (1°: β = 0.117, conditional pointwise 95% interval [0.005, 0.229]; 5°: 0.183 [0.001, 0.365]). In contrast, the partial association with mean shortwave radiation was negative at both grains, but its interval excluded zero only at 1° (−0.190 [−0.343, −0.037]; 5°: −0.045 [−0.266, 0.175]). Thus wetter conditions corresponded to more downward image-referenced presentation, while the finer-support estimate suggested an opposing association under greater radiation. Both coefficients are adjusted for the other four climate variables in the same model; their opposition is descriptive, not a direct test of a rain–radiation interaction, a difference in effect sizes or a fitness trade-off.\n\nChroma increased with precipitation seasonality at both grains (1°: 0.206 [0.090, 0.322]; 5°: 0.226 [0.063, 0.389]), whereas the radiation–chroma intervals included zero. All other Matérn pointwise intervals included zero (5/30 intervals excluded zero overall). None of the historical 30 tests survived Holm correction. In the existing geographic-block sensitivity, the precipitation–angle intervals included zero at both grains, while the precipitation-seasonality–chroma intervals remained positive. Alternative spatial supports and observation-level analyses weakened these associations. We therefore interpret them as exploratory regional tendencies, with stronger cross-support evidence for precipitation seasonality–chroma than for the orientation associations; the two grains are not independent replicates.\n\n## Discussion — floral protection, presentation and climate-associated colour variation\n\nThe opposite directional associations of precipitation and radiation with capitulum angle suggest a possible balance between protecting reproductive structures and presenting flowers to pollinators. Downward floral presentation has been associated with wetter environments in a regional floristic comparison (Aizen, 2003). In the asteraceous Cremanthodium campanulatum, experimentally holding nodding capitula erect reduced achene set, while pollen was vulnerable to water and UV-B; pollinator preference did not differ clearly and head inclination did not measurably alter internal temperature (Chen et al., 2013). Protection can therefore be important without an accompanying visitation benefit. However, the rain-protection hypothesis has not been supported in every species, and floral architecture and pollen properties offer alternative ways to reduce damage (Lawson & Rands, 2019). These studies motivate a protection mechanism for the positive rain–angle tendency rather than establish it in Cirsium.\n\nThe negative radiation–angle tendency at the finer support is consistent with a complementary presentation hypothesis. In Arabidopsis halleri, weather-responsive floral movement promotes pollination during sunny conditions and pollen protection during rainfall (Shibata et al., 2025). In sunflower, changing capitulum azimuth altered floral temperature, the timing of pollen presentation and insect visits, and reproductive success (Creux et al., 2021). The latter concerns east–west azimuth rather than up–down inclination, and the former concerns within-individual weather responses rather than long-term geographic differentiation. They nevertheless demonstrate pathways through which orientation can mediate both abiotic exposure and pollination. A more exposed capitulum could improve display or access during favourable weather, but greater exposure is not necessarily thermally advantageous. Summer-flowering Cardueae can maintain capitulum interiors substantially cooler than ambient air at high temperatures; experiments with dried heads are consistent with evaporative cooling (Herrera, 2025). Such thermoregulation suggests a possible additional means of balancing exposure and heat stress, potentially at a water cost, not evidence that upward presentation in Cirsium causes cooling or increases fitness. This protection–presentation framework remains a hypothesis: the radiation–angle relationship was imprecise at 5°, the rain–angle relationship was sensitive to geographic resampling, and neither is multiplicity-adjusted confirmation.\n\nThe positive chroma–precipitation seasonality relationship points to a different dimension of climatic variation. Flower-colour polymorphisms can be associated with differential performance under contrasting water availability (Warren & Mackenzie, 2001), and floral colour patterns at macroecological scales have been linked to both abiotic conditions and insect diversity (Dalrymple et al., 2020). These findings make a water-related colour hypothesis plausible but do not establish why photographic chroma increases with BIO15. BIO15 measures variability in monthly precipitation, not drought intensity or floral water stress; photographic CIELAB chroma is not a calibrated pigment concentration or a measure of pollinator-perceived colour. Water-related physiological responses and pollinator-mediated processes are alternative or interacting mechanisms, not demonstrated causal pathways. Image-plane angles have not been independently validated against gravity-referenced three-dimensional orientation, and annual climatic normals do not measure weather or light exposure at anthesis. Phenological stage, plasticity, genetic differentiation and the observation process remain unresolved. Consequently, the regional evidence identifies candidate trait-specific environmental associations, not local adaptation, a shared mechanism of all floral traits, or a demonstrated selection gradient. The native-range associations should not be assumed to explain introduced-range phenotype redistribution without direct evidence.\n\n## References for the R2 revision\n\n- Swenson et al. (2012). The biogeography and filtering of woody plant functional diversity in North and South America. *Global Ecology and Biogeography*. [DOI](https://doi.org/10.1111/j.1466-8238.2011.00727.x)\n- Aizen (2003). Down-facing flowers, hummingbirds and rain. *Taxon*. [DOI](https://doi.org/10.2307/3647342)\n- Chen et al. (2013). A nodding capitulum enhances the reproductive success of Cremanthodium campanulatum (Asteraceae) at high elevations in the Sino–Himalayan Mountains. *Plant Ecology & Diversity*. [DOI](https://doi.org/10.1080/17550874.2012.702793)\n- Lawson & Rands (2019). The effects of rainfall on plant–pollinator interactions. *Arthropod-Plant Interactions*. [DOI](https://doi.org/10.1007/s11829-019-09686-z)\n- Shibata et al. (2025). Flower movement induced by weather-dependent tropism satisfies attraction and protection. *Nature Communications*. [DOI](https://doi.org/10.1038/s41467-025-59337-6)\n- Creux et al. (2021). Flower orientation influences floral temperature, pollinator visits and plant fitness. *New Phytologist*. [DOI](https://doi.org/10.1111/nph.17627)\n- Herrera (2025). Flowers that cool themselves: Thermal ecology of summer-blooming thistles in hot Mediterranean environments. *Ecological Monographs*. [DOI](https://doi.org/10.1002/ecm.70007)\n- Warren & Mackenzie (2001). Why are all colour combinations not equally represented as flower-colour polymorphisms? *New Phytologist*. [DOI](https://doi.org/10.1046/j.1469-8137.2001.00159.x)\n- Dalrymple et al. (2020). Macroecological patterns in flower colour are shaped by both biotic and abiotic factors. *New Phytologist*. [DOI](https://doi.org/10.1111/nph.16737)\n\n## Figure 3 caption — proposed replacement\n\nRegional partial associations of five climatic variables with three photographic capitulum traits in native Cirsium. Points denote frozen standardized coefficients from the historical within-pair-centered regional estimator; bars are conditional pointwise 95% intervals propagated from taxonomic and Matérn spatial covariance. Display 1° as the primary support and 5° as a coarser-support sensitivity for all 15 trait–climate combinations. Positive angle coefficients indicate more downward image-referenced presentation. The grains differ in eligible taxa and overlap in observations; none of the historical 30 tests survived Holm correction. The coefficients are exploratory and do not establish selection or causal mechanisms.\n\n## Complete R2 coefficient table\n\nValues are standardized estimates with conditional Matérn pointwise 95% intervals and the historical bootstrap intervals, rounded to six decimal places. The full-precision source tables remain unchanged.\n\n| Trait | Climate axis | 1° estimate [Matérn 95%] | 5° estimate [Matérn 95%] | 1° historical bootstrap 95% | 5° historical bootstrap 95% |\n|---|---|---:|---:|---:|---:|\n"
FOOTER = "\nNo new fitting, resampling or testing was used to generate this table. All 15 trait–climate combinations, both historical grains and both uncertainty summaries are retained. The two grains share observations and are not independent replicates. The full refit did not pass the prespecified numerical-equivalence tolerance; conditional replay using the original fitted covariance did pass. Original coefficients and uncertainty tables are controlling. See the [R2 workflow lock](../../analysis/v5/V143_R2_FINAL_WORKFLOW_LOCK_20261209_JA.md) for implementation and limitations.\n"


def render(model):
    def model_cell(r):
        return (f'{float(r["beta"]):+.6f} '
                f'[{float(r["conditional_model_lo"]):+.6f}, {float(r["conditional_model_hi"]):+.6f}]')
    def bootstrap_cell(r):
        return f'[{float(r["original_bootstrap_lo"]):+.6f}, {float(r["original_bootstrap_hi"]):+.6f}]'
    lines=[]
    for t in TRAITS:
        for a in AXES:
            fine,coarse=model[1,t,a],model[5,t,a]
            lines.append(f"| {t} | {a} | {model_cell(fine)} | {model_cell(coarse)} | {bootstrap_cell(fine)} | {bootstrap_cell(coarse)} |")
    require(len(lines)==15,"Paired display row inventory drift")
    return INTRO+"\n".join(lines)+"\n"+FOOTER


def cli():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--write",action="store_true",help="Regenerate manuscript handoff from immutable aggregate tables.")
    group.add_argument("--check",action="store_true",help="Verify committed manuscript handoff, without writing.")
    a=p.parse_args()
    model,diffs=main()
    doc=render(model)
    if a.write:
        HANDOFF.write_text(doc,encoding="utf-8",newline="\n")
    elif a.check:
        require(HANDOFF.read_text(encoding="utf-8")==doc,"Manuscript handoff drift")
    else:
        print(doc,end="")
    if a.write or a.check:
        print("FROZEN_R2_REPORT_VERIFIED 30 coefficients, 15 paired rows; maximum errors:",diffs)
        print("No new inference, data restore, bootstrap or covariance fit.")


if __name__=="__main__":
    cli()
