"""Integrate photographic methods and ecological interpretation in the v42 manuscript.
Preserve all adopted estimates, figure files/captions, and existing SI; add two
archived checks to SI. No analysis performed.
"""
import argparse, json, re, zipfile
from copy import deepcopy
from pathlib import Path
from docx import Document
from docx.text.paragraph import Paragraph

def wc(s): return len(re.findall(r"\S+",s))
def section_words(doc,start,end):
    ps=list(doc.paragraphs); a=next(i for i,p in enumerate(ps) if p.text==start); b=next(i for i,p in enumerate(ps) if p.text==end)
    return wc(" ".join(p.text for p in ps[a:b]))
def delete(p): p._p.getparent().remove(p._p)
def reset(p,text,proto=None):
    # Only for amended prose; preserve paragraph formatting and explicit run styling.
    props=deepcopy((proto or p.runs[0])._r.rPr)
    for c in list(p._p):
        if not c.tag.endswith('}pPr'): p._p.remove(c)
    for i,s in enumerate(re.split(r'(<i>.*?</i>)',text)):
        if not s: continue
        r=p.add_run(s[3:-4] if s.startswith('<i>') else s)
        if props is not None: r._r.insert(0,deepcopy(props))
        if s.startswith('<i>'): r.italic=True
        elif r.italic: r.italic=False
def add_after(anchor,text,template=None):
    t=template or anchor
    e=deepcopy(t._p)
    anchor._p.addnext(e)
    p=Paragraph(e,anchor._parent)
    reset(p,text)
    return p
def change_run(p,i,old,new):
    assert old in p.runs[i].text,(p.text,old)
    p.runs[i].text=p.runs[i].text.replace(old,new)
def images(path):
    with zipfile.ZipFile(path) as z: return {n:z.read(n) for n in z.namelist() if n.startswith("word/media/")}
DISC=[
("Photographic trait distributions and convergence",[
"Repeated field photographs retain information on the colour of living flowers and the presentation of heads that is difficult to recover from preserved material. By extracting continuous traits from 242 taxa, we could compare distributions rather than assigning a representative phenotype to each species. Two taxa with similar mean chroma, for example, may differ in the frequency of pale and vivid flowers, while taxa with different means may nevertheless share much of their colour variation. Such differences matter when ecological sorting acts on variable phenotypes (Laughlin et al. 2012, Carmona et al. 2016). Our joint distributions extend this principle to colour, orientation and outline. In this way, citizen-science photographs make observed within-taxon diversity an explicit component of large-scale comparisons.",
"The resulting floral distributions were more similar between taxa occupying similar climates, including pairs drawn from North America and the Old World (Fig. 2; Appendix S3). The increase in overlap was modest relative to the total shared floral diversity, yet persisted after accounting for geographical distance, record counts and section membership. This is consistent with repeated convergence towards overlapping repertoires of floral forms rather than convergence towards a single species mean. Similar morphologies have evolved repeatedly within <i>Cirsium</i> (Ackerfield et al. 2020); retention of ancestral variation and ecological sorting also provide plausible explanations in a rapidly diversified genus. Changes in the frequency of existing forms could shift regional trait medians without eliminating shared trait ranges, linking the among-taxon pattern to the within-taxon gradients below.",
"Visible variation within taxa can itself have ecological consequences. Flower-colour polymorphism and pollinator preferences in <i>C. palustre</i> illustrate how multiple forms can coexist (Mogford 1974a, 1974b), while natural hybridization in European thistles provides another potential source of variation (Bureš et al. 2010). The photographic distributions bring these possibilities into a common geographical framework, allowing us to ask which environmental axes are associated with particular floral traits."
]),
("Functional gradients in orientation and colour",[
"Single-species experiments reveal how floral orientation and pigmentation function; repeated photographs show corresponding climatic gradients across a genus. Within taxa, head angle varied in opposite directions with annual precipitation and radiation after accounting for the other climatic variables (Fig. 3). In wetter climates, more downward-facing heads could reduce exposure of pollen and other reproductive structures to rain, consistent with observations of down-facing flowers in wet environments (Aizen 2003) and reduced reproductive success when nodding heads of <i>Cremanthodium campanulatum</i> were held upright (Chen et al. 2013). Floral architecture and pollen properties also influence vulnerability to rain (Lawson & Rands 2019). In thistles, the capitulum groups many florets into one display, so a shift in head presentation may simultaneously affect protection of numerous reproductive units.",
"Conversely, our measurements associated higher radiation with a tendency towards upward presentation. Upward-facing <i>Arabidopsis halleri</i> flowers attracted more visitors under sunny conditions, whereas downward movement protected flowers during rain (Shibata et al. 2025). Orientation also influenced floral temperature, pollen presentation and reproductive success in sunflower (Creux et al. 2021). Summer-flowering Cardueae can cool heads through evaporation (Herrera 2025), illustrating the importance of thermal conditions within the capitulum. Together, these studies suggest that orientation may balance protection, display and floral microclimate. The opposing gradients in our joint climate model are particularly informative because rainfall and radiation need not act through the same function. Their modest and variable associations among taxa are consistent with differences in architecture, phenology and pollinator communities rather than a universal change in head angle.",
"Colour presented a distinct pattern: chroma increased with precipitation seasonality, the most consistent of the three regional gradients. Photographic colour measurements were also more stable across repeated photographs than angle or outline (Appendix S1). Precipitation seasonality captures differences in the timing of water availability even at similar annual totals. Water stress can alter petal anthocyanin accumulation, as demonstrated in <i>Chaenomeles speciosa</i> and roses (Zhang et al. 2024, Ma et al. 2025), and can also alter the relative performance of pigmented and non-pigmented morphs (Warren & Mackenzie 2001). Thus the observed gradient could reflect both developmental responses and ecological sorting of existing colour variation.",
"Floral pigmentation has changed over decades in response to environmental change (Koski et al. 2020), and floral colour is geographically associated with both climate and insect diversity (Dalrymple et al. 2020). Our genus-wide comparison highlights precipitation seasonality as an axis worth considering alongside radiation and pollinator communities. Visible chroma is not equivalent to pigment concentration or colour as perceived by insect visitors; linking the measured gradients to pigment chemistry and pollination would connect these macroecological patterns to their functional mechanisms."
]),
("Introductions as a cross-continental natural experiment",[
"The same photographic measurements could be applied to flowers in introduced ranges, allowing us to contrast a radiation of related taxa with two widespread species that colonized other continents over centuries rather than evolutionary diversification timescales. In both species, floral distributions remained similar despite marked differences in climatic occupancy (Fig. 4). Even outside the native climatic core, flowers occupied much of the native floral repertoire. Thus climatic novelty need not entail floral novelty: existing diversity can occupy unfamiliar climates without a comparably large displacement of the phenotypic distribution.",
"The native geographical benchmark places this persistence in context. Introduced populations were not identical to random native samples, but the whole-range floral differences fell within the variation among native geographic regions. This is more informative than a comparison of range means alone: it suggests that introductions can redistribute the frequencies of familiar forms while retaining the breadth of available variation. More generally, studies of climatic niche shifts in alien plants (Petitpierre et al. 2012, Atwater et al. 2018, Liu et al. 2020, Rönnfeldt et al. 2026) could benefit from estimating how phenotypic distributions accompany those shifts.",
"The contrasting timescales raise the possibility that differentiation accumulated over generations contributes to genus-wide floral gradients. However, persistence is not evidence of genetic differentiation by itself: heterogeneous plasticity, selection on standing variation (Barrett & Schluter 2008) and multiple introduction histories (Dlugosch & Parker 2008) could all contribute. Our natural experiment concerns realized distributions, not the response of individually transplanted genotypes. Broad-scale photographic comparisons therefore complement common gardens, which revealed genetically based trait differentiation in native and introduced <i>C. arvense</i> (Hodgins et al. 2020) and both parallel and contrasting clines in cross-continental <i>Milium effusum</i> populations (Møller et al. 2026). Similarly, thermal optima of introduced <i>Mimulus guttatus</i> remained similar after more than two centuries (Querns et al. 2022)."
]),
("Conclusion",[
"Photographs identify continuous trait variation across a genus; the climatic gradients connect that variation to hypotheses about floral protection, display and pigmentation; and introductions show that unfamiliar climates can be occupied without a comparably large shift in floral diversity. Variation between photographs, incomplete global phylogenetic coverage and the two introduced-species case studies define the scope of these observations. Reciprocal common gardens and targeted manipulations of rain, light and watering can test the mechanisms suggested by this geographical survey. Together, field images and experiments offer complementary routes to understanding the evolution and ecological functions of flowers."
])
]
def main():
    a=argparse.ArgumentParser()
    for n in ['main_in','si_in','main_out','si_out']: a.add_argument(n,type=Path)
    a=a.parse_args()
    m=Document(a.main_in); s=Document(a.si_in); pp=list(m.paragraphs); ss=list(s.paragraphs)
    assert pp[60].text=='Discussion' and pp[89].text=='Conclusion' and pp[91].text=='References'
    assert ss[41].text=='R1 sensitivity and geographical comparison'
    old_disc=section_words(m,'Discussion','References'); old_body=section_words(m,'Introduction','References')
    captions=[p.text for p in pp if re.match(r'Figure [1-4]\.',p.text)]
    # Abstract, introduction: lead with distributional questions, not plasticity as a causal test.
    change_run(pp[4],1,'We use introductions across continents as a natural experiment to test a prediction of strong developmental plasticity.','We use introductions across continents as a natural experiment to ask whether unfamiliar climates reshape floral distributions.')
    reset(pp[10], 'Main conclusions: Climate-associated resemblance is consistent with floral convergence, and regional gradients suggest roles for pigmentation, protection and display. Large shifts in climatic occupancy after introduction were not accompanied by comparable shifts in floral distributions.',proto=pp[10].runs[1])
    # Match structural abstract label bold, preserve body style.
    p=pp[10]; current=p.runs[0].text; assert current.startswith('Main conclusions: ')
    rest=current[len('Main conclusions: '):]; p.runs[0].text='Main conclusions: '; p.runs[0].bold=True
    r=p.add_run(rest);r.bold=False
    change_run(pp[13],0,'How can we distinguish a pattern accumulated over evolutionary time from a direct response to local climate at the scale of an entire genus?','Does floral variation within a genus show the same climatic relationships over evolutionary timescales and after relatively recent colonization of unfamiliar climates?')
    reset(pp[16],'Complementing image-based predictions of plant traits from existing measurements (Schiller et al. 2021), we quantify visible head traits directly in repeated observations. Combining orientation, colour and outline at the observation level preserves their joint distribution rather than assigning a single predicted phenotype to each taxon.')
    change_run(pp[18],0,'The first two predictions reflect','The first two relationships reflect')
    reset(pp[22],'We therefore ask whether introductions into unfamiliar climates are accompanied by a shift in floral distributions. We compare floral and climatic overlap across ranges and assess how much native floral diversity is represented beyond the native climatic core (R3). This natural experiment concerns realized floral distributions rather than genotype-specific reaction norms.')
    # Methods: keep R2 eligibility separate from R1 sample-size sensitivity, remove repeated descriptions.
    reset(pp[34],'We evaluated observed within-taxon variation and photographic measurement consistency (Appendix S1; Fig. S1.1; Table S1.1).')
    reset(pp[35],'Three complementary checks characterized the measurements: independent botanical descriptions (nodding versus upright heads, pigmented versus white or cream flowers); variance among taxa, among observations and among photographs within an observation; and changes under reflection, crop displacement and resolution perturbations. Between-photograph variation includes different heads or developmental stages as well as photographic variation (Appendix S1).')
    reset(pp[40], 'We also refitted the same whole-range dyadic model on pairs between taxa sampled exclusively in North America and exclusively in the Old World, omitting the constant same-section term. We checked sensitivity to omission of outline and to sparse taxon sampling (Appendix S3).')
    reset(pp[42],'We calculated taxon-by-cell medians at 1° (63 taxa, 7,117 taxon–cell combinations from 153,843 observations), requiring ≥40 observations and ≥8 cells per taxon for the regional estimator. Within each of 24 draws, eight sampled cells were centred within their taxon and weighted using eligible cross-sector taxon pairs. All five climate predictors entered the regional model simultaneously. Pointwise intervals for all 15 coefficients account for Matérn spatial covariance and taxonomic dependence. We express focal slopes in degrees or C* using equal-taxon cell standard deviations. The three focal associations were selected retrospectively on ecological grounds (Appendix S3).')
    delete(pp[43])
    change_run(pp[45],0,', and compared 20° native geographic holdouts with their remaining native records (Appendix S2).',' (Appendix S2).')
    reset(pp[47],'To benchmark geographical heterogeneity and sampling variation, we compared each 20° native holdout with the remaining native observations and compared equal-depth random native splits with matched-depth native–introduced samples. Holdout sizes varied; these are descriptive benchmarks (Appendix S2).')
    # Results: retain core point estimates; place variance in SI and 40-observation R1 restriction only in SI.
    change_run(pp[50],0,'Within-taxon variation accounted for 70.5% of standardized observed floral variance (95% taxon-resampling interval 66.6–74.2%).','Between-photograph variation accounted for 26.8% of nested chroma variance, compared with 48.0% for angle and 52.2% for outline. Independent botanical comparisons showed directionally consistent differences in angle (nodding versus upright) and chroma (pigmented versus white or cream; Appendix S1).')
    change_run(pp[52],0,'Despite extensive within-taxon variation, adjusted overlap','Adjusted overlap')
    reset(pp[54],'Within taxa, heads faced farther down with annual rainfall (+0.57° per 100 mm; β = +0.117, 95% pointwise interval 0.005–0.229) and farther up with radiation (−5.79° per SD; β = −0.190, interval −0.343 to −0.037), accounting for the other climate variables (Fig. 3a,b). Spatial checks weakened the rainfall association.')
    reset(pp[55],'Chroma increased with precipitation seasonality (+2.02 C* per SD; β = +0.206, 95% pointwise interval 0.090–0.322), the most consistent association across spatial checks (Fig. 3c). Figure 3d shows the full set of coefficients. Chroma was the only focal contrast supported after adjustment across all 15 combinations (Appendix S3). The slopes varied among taxa (Appendix S3).')
    reset(pp[56],'We next asked whether introductions into unfamiliar climates were accompanied by shifts in these floral distributions.')
    # Preserve the current R3 paragraph, with a concise benchmark from existing S2.
    add_after(pp[58],'Equal-depth native–native overlaps were 0.980–0.985 and 0.976–0.983, compared with matched-depth native–introduced overlaps of 0.948–0.958 and 0.928–0.939, respectively (Appendix S2). Range differences were therefore small but discernible.')
    # Entire discussion rewritten, preserve actual heading and body styles.
    head=pp[62]; body=pp[63]; anchor=pp[60]
    for title,paras in DISC:
        anchor=add_after(anchor,title,head)
        for t in paras: anchor=add_after(anchor,t,body)
    for p in pp[61:91]: delete(p)
    # SI: retain all existing tables and existing prose, append exact archived estimates.
    add_after(ss[24],'In the full native analytical cohort (157,822 observations, 242 taxa), we partitioned the trace of the standardized observation-level phenotype covariance into within- and among-taxon components, with equal taxon weight and 9,999 taxon resamples. Within-taxon observed variation accounted for 70.5% (95% taxon-resampling interval 66.6–74.2%). This is an observed phenotypic variance fraction, not a genetic variance component.')
    add_after(ss[43],'Sampling-support sensitivity. Restricting the whole-range three-trait model to 81 taxa with at least 40 observations retained 156,114 observations, 3,240 taxon pairs and 27 modeled blocks. The standardized climate-affinity coefficient in the full-cohort reference units was 0.03407 (95% deletion interval −0.00723 to 0.07537), compared with 0.03718 (0.01975–0.05462) for the full 242-taxon comparison. All 27 deletions were valid. The estimate was similar, but the interval included zero; the restriction changed both taxonomic composition and precision. The full cohort remains the primary analysis.')
    a.main_out.parent.mkdir(parents=True,exist_ok=True)
    m.save(a.main_out); s.save(a.si_out)
    assert images(a.main_in)==images(a.main_out) and images(a.si_in)==images(a.si_out)
    new=Document(a.main_out); si=Document(a.si_out)
    assert captions==[p.text for p in new.paragraphs if re.match(r'Figure [1-4]\.',p.text)]
    # Validate original SI paragraphs in order (after two inserted paragraphs).
    original_si=list(Document(a.si_in).paragraphs); new_si=list(si.paragraphs)
    it=iter(new_si)
    assert all(any(q.text==p.text for q in it) for p in original_si)
    assert len(new_si)==len(original_si)+2
    assert len(new.inline_shapes)==4
    print(json.dumps({'v42_body':old_body,'v43_body':section_words(new,'Introduction','References'),'v42_discussion':old_disc,'v43_discussion':section_words(new,'Discussion','References'),'abstract_words':wc(' '.join(p.text for p in new.paragraphs[4:11])),'figures':4,'unchanged_captions':True,'SI_inserted_paragraphs':2},indent=2))
if __name__=='__main__':main()
