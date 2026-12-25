"""GEB v44 narrative revision; unchanged estimates, figures and SI."""
import argparse, re, zipfile, json
from copy import deepcopy
from pathlib import Path
from docx import Document
from docx.text.paragraph import Paragraph

def reset(p, text, prototype=None):
    props=deepcopy((prototype or p.runs[0])._r.rPr)
    for c in list(p._p):
        if not c.tag.endswith('}pPr'): p._p.remove(c)
    for s in re.split(r'(<i>.*?</i>)',text):
        if not s: continue
        r=p.add_run(s[3:-4] if s.startswith('<i>') else s)
        if props is not None: r._r.insert(0,deepcopy(props))
        if s.startswith('<i>'): r.italic=True
        elif r.italic: r.italic=False

def abstract(p, label, body):
    reset(p, label + ' ' + body, p.runs[1])
    first=p.runs[0]
    assert first.text.startswith(label+' ')
    remainder=first.text[len(label)+1:]
    first.text=label+' ';first.bold=True
    if remainder:
        r=p.add_run(remainder)
        r._r.getparent().remove(r._r)
        first._r.addnext(r._r)
        r.bold=False

def add_ref(anchor, label, title, journal, doi):
    new=deepcopy(anchor._p); anchor._p.addnext(new);p=Paragraph(new,anchor._parent)
    for c in list(p._p):
        if not c.tag.endswith('}pPr'): p._p.remove(c)
    p.add_run(label+'  ').bold=True
    p.add_run(title+' ')
    p.add_run(journal).italic=True
    p.add_run('\n'+'doi.org/'+doi)
    return p

def wc(text): return len(text.split())
def sec(d,a,b):
    pp=list(d.paragraphs);i=next(i for i,p in enumerate(pp) if p.text==a);j=next(i for i,p in enumerate(pp) if p.text==b)
    return wc(' '.join(p.text for p in pp[i:j]))
def images(path):
    with zipfile.ZipFile(path) as z: return {n:z.read(n) for n in z.namelist() if n.startswith('word/media/')}
def main():
    ap=argparse.ArgumentParser()
    for x in ('source','output'):ap.add_argument(x,type=Path)
    a=ap.parse_args();d=Document(a.source);p=list(d.paragraphs)
    assert p[12].text=='Introduction' and p[60].text=='Discussion' and p[76].text=='References'
    old={k:sec(d,*v) for k,v in {'body':('Introduction','References'),'discussion':('Discussion','References')}.items()}
    captions=[x.text for x in p if re.match(r'Figure [1-4]\.',x.text)]
    abstract(p[4],'Aim:', 'How does climate structure floral diversity across a genus, and does colonization of unfamiliar climates generate new floral phenotypes within species? We contrast evolutionary diversification with cross-continental introductions as a natural experiment in range expansion.')
    abstract(p[8],'Methods:', 'We developed a photographic pipeline to quantify joint distributions of head angle, chroma and outline in 157,822 native observations. We tested climatic resemblance among taxa and pooled regional trait gradients centred within taxa, then compared native and introduced distributions in 161,089 observations of two widespread species.')
    abstract(p[9],'Results:', 'Across 29,161 taxon pairs, adjusted floral overlap increased by 4.7 percentage points across a 0.9 climatic affinity contrast. Regional gradients linked downward head presentation to rainfall, upward presentation to radiation and greater chroma to precipitation seasonality, with the strongest support for chroma. Between-range floral overlap was 95.5% and 93.8% in <i>C. arvense</i> and <i>C. vulgare</i>, respectively, against annual climate overlap of 8.4% and 10.9%. Outside native climatic cores, 99.98% and 98.58% of introduced floral volume lay within native floral space, spanning 88.0% and 92.6% of native floral volume, respectively.')
    abstract(p[10],'Main conclusions:', 'Climate-associated floral resemblance is consistent with convergence, and trait-specific gradients link climate to floral protection, display and pigmentation. Yet recent cross-continental range expansion involved little floral novelty despite dramatic climatic differences. Existing floral diversity thus spans climates beyond the native range.')
    # Five paragraphs: phenomenon, two scales, system, method, questions.
    reset(p[13], 'Flowers must attract pollinators while withstanding the physical environment. A downward-facing flower can shelter pollen from rain but may limit floral display; floral pigments can contribute to both attraction and responses to environmental stress (Aizen 2003, Lawson & Rands 2019, Dalrymple et al. 2020). If similar climates repeatedly favour similar balances among these functions, floral forms may converge across lineages. Functional studies have elucidated these mechanisms in individual species, but whether they organize floral diversity across an entire radiation remains less well understood.')
    reset(p[14], 'Climate-associated resemblance among species can arise through evolutionary differentiation, ecological sorting or developmental responses. A complementary question is whether entry into unfamiliar climates is sufficient to generate unfamiliar phenotypes within the same species. Human-mediated introductions provide a large-scale natural experiment in which plants cross oceans and climatic zones, retaining their species identity over timescales much shorter than genus diversification. Introduced plants often occupy climates unlike those in their native ranges (Petitpierre et al. 2012, Atwater et al. 2018, Liu et al. 2020, Rönnfeldt et al. 2026), and trait change can accompany these shifts (Turner et al. 2015, Irimia et al. 2025). Alternatively, existing phenotypic repertoires may accommodate new environments through ecological fitting (Agosta & Klemens 2008). Comparing across species and within introduced species thus addresses complementary aspects of trait–environment matching (Velásquez-Puentes et al. 2023): the pattern of floral diversity across evolutionary diversification and the extent of floral novelty after range expansion.')
    reset(p[15], 'Thistles bring both comparisons into a single genus. Across <i>Cirsium</i>, florets cluster into conspicuous heads with comparable orientation, colour and outline. The genus underwent rapid Pleistocene diversification (Moreyra et al. 2025); precipitation has been implicated in North American diversification (Siniscalchi et al. 2023), and similar floral morphologies may have evolved repeatedly (Ackerfield et al. 2020). Two widespread species, <i>C. arvense</i> and <i>C. vulgare</i>, have also colonized different climates across continents. Historical records place <i>C. arvense</i> in North America as early as the seventeenth century and document <i>C. vulgare</i> there by the nineteenth century (Winston et al. 2017). This historical interval is short relative to diversification, although selection can act within it (Colautti & Barrett 2013). Climatic shifts are documented in <i>C. vulgare</i> (Cruz Román et al. 2021), and intraspecific variation is relevant to invasion dynamics (Cao Pinna et al. 2025).')
    reset(p[16], 'Comparing both scales requires measurements that retain the diversity of floral forms rather than reducing each taxon to a representative phenotype. Species means can conceal phenotypes shared across taxa and differences in their frequencies (Messier et al. 2010, Violle et al. 2012, Siefert et al. 2015, Carmona et al. 2016, 2019). Field photographs preserve information on living flowers and enable geographic sampling at a scale difficult to reach through conventional measurements (McKenzie et al. 2025, 2026). Complementing image-based trait prediction (Schiller et al. 2021), we developed a pipeline that measures visible head traits directly and reconstructs continuous multivariate floral distributions from repeated public photographs (Fig. 1). The same measurement system can be used across taxa and continents.')
    reset(p[17], 'We ask three linked questions. First, do taxa occupying similar climates share more of their floral distributions, as expected under climatic convergence (R1)? Second, which climatic gradients correspond to floral functions across the genus (R2)? We focus on more downward head presentation in wetter climates, more upward presentation under higher radiation, and greater chroma with increasing precipitation seasonality, linking protection, display and seasonal water stress. These regional relationships, estimated after centring within taxa, complement the among-taxon comparison. Third, does occupation of unfamiliar climates following introduction involve floral phenotypes outside the native repertoire (R3)? By switching from comparisons among taxa to comparisons between native and introduced populations of the same species, we assess the magnitude of phenotypic novelty associated with recent range expansion using the same trait space.')
    for x in p[18:23]: x._p.getparent().remove(x._p)
    reset(p[24], 'We treated each observation as a point in the joint distribution of floral traits and local climate. R1 compares among-taxon floral resemblance with climatic affinity; R2 identifies the pooled regional climatic gradients in individual traits from measurements centred within taxa. R3 holds species identity fixed and compares native and introduced climatic and floral distributions, including floral space beyond the native climatic core.')
    reset(p[43], 'R3   Floral novelty after introduction')
    # R2 results: preserve values and uncertainty, keep main findings together, detail checks in SI.
    reset(p[53], 'Across taxa, the pooled regional association based on within-taxon-centred cell medians linked more downward head presentation to annual rainfall (+0.57° per 100 mm; β = +0.117, 95% pointwise interval 0.005–0.229) and more upward presentation to radiation (−5.79° per SD; β = −0.190, interval −0.343 to −0.037), accounting for the other climate variables (Fig. 3a,b).')
    reset(p[54], 'Chroma increased with precipitation seasonality (+2.02 C* per SD; β = +0.206, 95% pointwise interval 0.090–0.322), the most consistent of the three gradients (Fig. 3c). Figure 3d shows all 15 trait–climate estimates. Chroma remained supported under full-family multiplicity adjustment; taxon-level slopes and spatial sensitivities, including the weaker rainfall result, are reported in Appendix S3.')
    reset(p[55], 'The genus-wide results link floral diversity to climate. To examine whether occupation of new climates also produces new floral phenotypes over the shorter timescale of introductions, we next compared native and introduced distributions within each focal species.')
    reset(p[56], 'R3   Climatic novelty without substantial floral novelty')
    # Keep numerical result paragraphs 57–59 exactly unchanged.
    reset(p[61], 'Climatic resemblance and floral convergence')
    reset(p[62], 'Climate-associated floral resemblance emerged from continuous trait distributions of 242 thistle taxa, rather than species means alone. Repeated field photographs preserve the colour of living flowers and the presentation of heads that are difficult to recover from preserved material. Two taxa with similar mean chroma may differ in the frequency of pale and vivid flowers, while taxa with different means may share much of their colour variation. Such variation matters when ecological sorting acts on variable phenotypes (Laughlin et al. 2012, Carmona et al. 2016). Our photographic pipeline allows these distributions of colour, orientation and outline to be compared consistently across a genus and between continents.')
    reset(p[63], 'Taxa occupying similar climates shared more of their floral distributions, including North America–Old World pairs (Fig. 2; Appendix S3). The 4.7-percentage-point contrast represents roughly 12% of mean overlap and persists after accounting for geographical distance, record counts and section membership. This is consistent with repeated convergence towards overlapping repertoires of floral form, rather than a single characteristic phenotype. Similar morphologies have evolved repeatedly within <i>Cirsium</i> (Ackerfield et al. 2020), and ecological sorting and shared ancestry may also contribute to the distribution of floral forms. Changes in the frequency of familiar forms can shift regional medians without eliminating shared trait ranges, linking convergence-consistent resemblance to the regional gradients in individual traits.')
    reset(p[70], 'Climatic novelty and floral conservatism after introduction')
    reset(p[71], 'The genus-wide results show how floral forms are organized along climatic gradients; introductions offer a different comparison, holding species identity fixed while populations occupy climates on other continents. The same photographic method makes these two perspectives comparable without substituting one representative value for each species. The striking contrast in both introduced thistles was between climatic novelty and floral novelty (Fig. 4). Even beyond the native climatic core, almost all introduced floral volume fell within native floral space. Thus large shifts in realized climatic occupancy can occur with little corresponding novelty in floral phenotypes.')
    reset(p[72], 'Floral differences between ranges fell within geographical variation in the native ranges, although matched-depth comparisons resolved small differences relative to random native splits. This suggests that unfamiliar climates can be occupied by a broad repertoire of familiar floral forms. In contrast, introduced Japanese knotweed displays distinct multivariate leaf and chemical phenotypes (Irimia et al. 2025). Together, these examples illustrate why climatic niche shifts alone (Petitpierre et al. 2012, Atwater et al. 2018, Liu et al. 2020, Rönnfeldt et al. 2026) do not establish the extent of phenotypic novelty. Our results accord with ecological fitting: existing phenotypic diversity may facilitate occupancy of new environments, including through plasticity or sorting among existing forms (Agosta & Klemens 2008).')
    reset(p[73], 'The contrast between genus-wide climatic resemblance and within-species floral persistence after introduction also motivates a temporal interpretation: differentiation accumulated over generations may contribute to the climatic organization of floral diversity. Strong uniform plastic displacement of whole floral distributions is not evident, although localized plasticity, selection on standing variation (Barrett & Schluter 2008) and introduction history (Dlugosch & Parker 2008) can contribute within existing trait space. Common-garden studies revealed genetically based trait differentiation in native and introduced <i>C. arvense</i> (Hodgins et al. 2020) and both parallel and contrasting continental clines in <i>Milium effusum</i> (Møller et al. 2026); introduced <i>Mimulus guttatus</i> retained similar thermal optima after more than two centuries (Querns et al. 2022). Photographs capture realized distributions across climates, complementing experiments that distinguish plasticity from heritable differentiation.')
    reset(p[75], 'Climate-associated floral resemblance across thistles, together with gradients corresponding to protection, display and pigmentation, provides a macroecological perspective on floral function and convergence. Yet the two introduced thistles occupied markedly different climates with little floral novelty. Combining among-taxon and within-species comparisons therefore reveals complementary patterns across evolutionary diversification and recent range expansion. With photographic trait proxies and incomplete phylogenetic coverage, targeted manipulations and common gardens remain complementary approaches to identifying the mechanisms of these patterns. Large-scale field photographs make the distributions of living floral phenotypes accessible to evolutionary biogeography.')
    # Add three verified, directly relevant papers in alphabetical position, preserving existing citations.
    add_ref(p[77],'Agosta & Klemens (2008)','Ecological fitting by phenotypically flexible genotypes: implications for species associations, community assembly and evolution.','Ecology Letters 11, 1123–1134.','10.1111/j.1461-0248.2008.01237.x')
    add_ref(p[96],'Irimia et al. (2025)','Cross-continental shifts of ecological strategy in a global plant invader.','Global Ecology and Biogeography 34, e70001.','10.1111/geb.70001')
    anchor=next(x for x in p if x.text.startswith('Violle et al.'))
    # Insert before Violle in alphabetical order.
    prev=Paragraph(anchor._p.getprevious(),anchor._parent)
    add_ref(prev,'Velásquez-Puentes et al. (2023)','Pre-adaptation and adaptation shape trait-environment matching in the Neotropics.','Global Ecology and Biogeography 32, 1760–1772.','10.1111/geb.13730')
    d.save(a.output)
    dd=Document(a.output)
    assert images(a.source)==images(a.output) and len(dd.inline_shapes)==4
    assert captions==[x.text for x in dd.paragraphs if re.match(r'Figure [1-4]\.',x.text)]
    for i in (26,27,28,29,31,32,34,35,37,38,39,40,42,44,45,46,49,51,57,58,59,66,67,68,69):
        assert p[i].text in [x.text for x in dd.paragraphs],i
    print(json.dumps({'old':old,'body':sec(dd,'Introduction','References'),'discussion':sec(dd,'Discussion','References'),'abstract':wc(' '.join(x.text for x in dd.paragraphs[4:11])),'refs_added':3,'figures_unchanged':True,'captions_unchanged':True,'R3_numeric_paragraphs_unchanged':True},indent=2))
if __name__=='__main__':main()
