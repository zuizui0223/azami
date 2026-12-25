"""Scope-locked prose expansion of GEB v41; preserve estimates, results, figures and SI."""
from pathlib import Path
from copy import deepcopy
import argparse, re, hashlib, json, zipfile
from docx import Document
from docx.text.paragraph import Paragraph

def words(ps):
    return len(re.findall(r"\S+", " ".join(p.text for p in ps)))
def paragraph_after(anchor, text):
    new = deepcopy(anchor._p)
    # Reuse paragraph and character formatting, not drawings or embedded fields.
    for child in list(new):
        if child.tag.endswith('}pPr'): continue
        new.remove(child)
    anchor._p.addnext(new)
    p = Paragraph(new, anchor._parent)
    proto = anchor.runs[0] if anchor.runs else None
    for j, segment in enumerate(re.split(r'(\*Milium effusum\*)', text)):
        if not segment: continue
        r = p.add_run(segment.strip('*') if j%2 else segment)
        if proto is not None and proto._r.rPr is not None:
            r._r.insert(0,deepcopy(proto._r.rPr))
        r.italic = bool(j%2)
    return p

ADD = {
15: ["Complementing image-based predictions of plant traits from existing measurements (Schiller et al. 2021), we quantify visible traits directly in repeated observations. Measuring orientation, colour and outline on the same head preserves their covariation rather than assigning a single predicted phenotype to each taxon."],
26: ["The detector supplied a region of interest rather than a trait prediction. We used machine-generated candidate boxes from Grounding DINO to train a lightweight YOLO11n detector at 640-pixel training resolution. At inference we enlarged each detected box by 12% on each side and used a wider context crop to resolve orientation. Foreground segmentation compared pixel colours with the crop border, combining adaptive thresholds with the selection of a central connected component. Floral colour was then restricted to pixels passing colour and foreground criteria, reducing the contribution of green or background tissue. The directed principal axis was determined using the location of the floral pixels relative to the foreground; outline was measured after rotating the mask into its principal-axis frame.",
      "Mirroring provided an internal check on the stability of the measurement algorithm under a transformation that should preserve the three traits. Usable angle estimates from the two views had to agree within 20°; the permitted chroma and aspect-ratio discrepancies were 12 C* units and 0.14, respectively. Separate confidence and foreground-support criteria were applied to each trait (Appendix S1). This procedure does not require every visible head to be detected: the ecological unit is an observation with usable measurements, not the number of heads per photograph."],
31: ["To assess whether the automated measurements recover biological differences rather than solely image-processing variation, we used three complementary checks. First, independently compiled botanical descriptions provided directional comparisons between taxa described as nodding or upright and between pigmented and white or cream flowers. Second, repeated photographs allowed us to compare variation among taxa, among observations and among photographs within an observation. The last component can include different heads and stages of development as well as camera position. Third, reflection, crop displacement and resolution perturbations tested the stability of the image-derived metrics under known changes in image processing (Appendix S1). These checks characterize the traits at the resolution used for distributional and regional comparisons, rather than calibrating every head against a physical specimen."],
33: ["Floral overlap is bounded by zero and one; unlike distance between taxon means, it is sensitive to the spread and relative frequency of phenotypes. We use the joint phenotype rather than three unrelated trait means."],
34: ["The cross-continental sensitivity analysis retained only taxa sampled entirely within conservatively defined North American or Old World native regions and formed pairs between those two groups. We refitted the same dyadic model on this restricted comparison, with the constant same-section term omitted (Appendix S3). This design assesses whether the climate-associated resemblance extends beyond taxa sampled in geographical proximity, while retaining distance, sampling support and dependence among repeated taxa in the model."],
36: ["In each draw, the climate and trait vectors of the eight cells were centred within their taxon, so differences in average phenotypes among taxa do not drive the regional coefficients. The climate-based pair design weights within-taxon regional contrasts. We express focal slopes in degrees or C* using equal-taxon cell standard deviations (Appendix S3). The focal relationships were selected retrospectively on ecological grounds."],
39: ["Whole-range overlap weights relative frequencies, whereas exterior-core coverage compares the occupied 95% floral regions. To benchmark ordinary geographic heterogeneity, we compared each 20° native holdout with remaining native observations. We also used equal-depth random native splits to characterize overlap without geographical separation. Holdout sample sizes varied; these are descriptive benchmarks (Appendix S2)."],
55: ["The methodological contribution is not simply a larger sample of taxon means. The probability distribution approach makes rare and common forms part of the same analysis, addressing a central problem in trait-based ecology: environmental sorting operates on variable phenotypes, not necessarily on a single representative value per species (Laughlin et al. 2012, Carmona et al. 2016). For example, two taxa can have similar mean head angles while differing in the prevalence of upward- and downward-facing forms, or they can have different means but extensive overlap. A single mean cannot distinguish these alternatives.",
      "Field photographs also retain information that is difficult to reconstruct after collection, especially the presentation of a flower head relative to its surroundings and the colour of fresh floral tissue. The combination of automated localization, explicit geometric and colour measurements, mirror-based checks and multiple detections per observation makes it possible to quantify these features consistently at a broad spatial extent. Chroma was more stable across photographs than angle or outline (Appendix S1). Although camera orientation and viewpoint remain relevant for image-referenced angles, aggregating measurements and comparing regional distributions provides a different ecological use of photographs from estimating the exact angle of an individual head."],
56: ["The magnitude of the R1 association is modest relative to total shared floral variation, but that is ecologically informative. A substantial repertoire of forms is common to taxa even across climatic differences, and climate still explains a detectable shift in the degree of overlap after sampling, distance and taxonomic adjustment. Convergence in this context need not imply that all species approach the same mean phenotype; rather, similar environments may repeatedly favour overlapping sets of functionally viable floral forms. This distributional view is particularly pertinent in a rapidly diversified genus, where phenotypic variability may persist across speciation events."],
58: ["The combination of among-taxon resemblance and within-taxon gradients also links two levels of environmental association. Climate-dependent changes in the relative frequencies of forms within taxa can move regional centres of trait distributions without eliminating their shared ranges. Thus, extensive within-taxon variation is compatible with, rather than contrary to, climate-associated resemblance among taxa. The two analyses establish complementary patterns, not a direct decomposition of the among-taxon coefficient into individual selective processes."],
62: ["The opposing angle slopes are notable because both climatic variables entered the same regional model. Rainfall is associated with a downward tendency even after accounting for radiation, whereas radiation is associated with a more upward tendency after accounting for precipitation. One plausible interpretation concerns the exposure of pollen and other floral structures: downward presentation can reduce direct interception of rain, while greater exposure in bright conditions could improve floral visibility or thermal conditions for visitors. The compact capitulum places numerous florets in a single display, so changing its orientation could modify the exposure and presentation of many reproductive units at once.",
      "These associations are pooled across taxa rather than common slopes of the same magnitude in every species. Different pollinator assemblages, head architectures and flowering seasons could modify the balance of these functions. Short-term movements and developmental or inherited differences could all influence presentation. Functional experiments would test how these processes influence the observed gradients."],
66: ["Precipitation seasonality differs biologically from mean rainfall: sites with similar annual totals may experience very different periods of water limitation. Pigment formation during development and the relative performance of differently coloured forms can therefore produce similar geographical patterns by distinct routes. The observed chroma gradient suggests that the timing of water availability deserves consideration alongside radiation and pollinator communities in floral colour biogeography. Chroma summarizes visible colour intensity, so pigment chemistry and the spectral sensitivity of visitors would be useful complementary measurements rather than quantities inferred directly from photographs."],
68: ["Introductions provide an unusual contrast in scale. The first part of our study encompasses a radiation of related taxa across their environmentally diverse native ranges; the second holds species identity constant while comparing conspecific flowers in climates encountered following transcontinental dispersal. Unlike a small-scale transplant confined to neighbouring populations, this comparison spans large climatic differences and thousands of observations within each range. It thereby tests whether exposure to unfamiliar climates is accompanied by a wholesale displacement of the distribution of floral forms. It does not treat introduction as a randomized manipulation or imply that the introduced plants have had no time to evolve.",
      "The exterior-core analysis demonstrates that climatic novelty need not entail floral novelty: existing forms can persist even if their relative frequencies change. Retention across the distribution is more informative than equality of range means alone."],
70: ["Cross-continental common-garden work on the forest grass *Milium effusum* identified both parallel and contrasting trait clines across European and North American source populations (Møller et al. 2026). That study illustrates the value of comparing gradients across continents while controlling the developmental environment. Our approach instead uses introduction history and naturally realized floral distributions to assess the geographical scope of a phenotypic response. The two designs are complementary: broad photographic sampling identifies persistent repertoires and candidate functional gradients, while controlled experiments can determine the inherited and plastic components underlying them."],
}
REFS = [
    (95, 'Laughlin et al. (2012)  ', 'A predictive model of community assembly that incorporates intraspecific trait variation. ', 'Ecology Letters 15, 1291–1299.', '10.1111/j.1461-0248.2012.01852.x'),
    (103, 'Møller et al. (2026)  ', 'Cross-continental ecological drivers behind trait clines in the forest grass Milium effusum. ', 'Global Ecology and Biogeography 35, e70200.', '10.1111/geb.70200'),
    (107, 'Schiller et al. (2021)  ', 'Deep learning and citizen science enable automated plant trait predictions from photographs. ', 'Scientific Reports 11, 16395.', '10.1038/s41598-021-95616-0'),
]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    doc=Document(a.input); original=list(doc.paragraphs)
    assert original[12].text=='Introduction' and original[40].text=='Results' and original[52].text=='Discussion' and original[73].text=='References'
    baseline=words(original[12:73])
    for idx, texts in ADD.items():
        p=original[idx]
        for t in texts: p=paragraph_after(p,t)
    # Correct wording of the existing regional-centering description without changing estimator or result.
    r=original[36].runs[0]
    old='Centring differences within pairs removed taxon means.'
    assert old in r.text
    r.text=r.text.replace(old,'Centring the sampled cells within each taxon removed taxon means.')
    # Retain the v41 reference style and use exact verified bibliographic records.
    for i,author,title,journal,doi in REFS:
        p=paragraph_after(original[i],"")
        for txt,bold,italic in [(author,True,False),(title,False,False),(journal,False,True),('\ndoi.org/'+doi,False,False)]:
            r=p.add_run(txt); r.bold=bold;r.italic=italic;r.font.size=original[i].runs[0].font.size
    # Original results and all figure captions must remain exactly the same.
    preserved=[p.text for p in original[40:52]]
    after=list(doc.paragraphs); start=next(i for i,p in enumerate(after) if p.text=='Results');end=next(i for i,p in enumerate(after) if p.text=='Discussion')
    assert [p.text for p in after[start:end]]==preserved
    endref=next(i for i,p in enumerate(after) if p.text=='References')
    assert words(after[12:endref])>baseline
    a.output.parent.mkdir(exist_ok=True,parents=True);doc.save(a.output)
    with zipfile.ZipFile(a.input) as x,zipfile.ZipFile(a.output) as y:
        xx={n:x.read(n) for n in x.namelist() if n.startswith('word/media/')}
        yy={n:y.read(n) for n in y.namelist() if n.startswith('word/media/')}
        assert xx==yy
    new=Document(a.output);ps=new.paragraphs
    assert [p.text for p in ps if p.text.startswith('Figure ') and not p.text.strip() in ['Figure 1','Figure 2','Figure 3','Figure 4']]==[p.text for p in original if p.text.startswith('Figure ') and not p.text.strip() in ['Figure 1','Figure 2','Figure 3','Figure 4']]
    print(json.dumps({'v41_body_words':baseline,'v42_body_words':words(after[12:endref]),'added_references':len(REFS),'unchanged_embedded_images':len(xx),'unchanged_results':True,'unchanged_captions':True},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
