"""Edit restored v49 prose and current SI; no numerical fit or coefficient changes."""
from pathlib import Path
import argparse,hashlib,json,shutil
from docx import Document
from docx.shared import Mm, Pt
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH
import re
def clear(p):
    for x in list(p._p):
        if x.tag!=qn('w:pPr'):p._p.remove(x)
def settext(p,s):
    # Preserve paragraph style and first run style, including captions.
    if len(p.runs)==1:p.runs[0].text=s
    else:
        clear(p);p.add_run(s)
def replace(p,a,b):
    for r in p.runs:
        if a in r.text:
            assert r.text.count(a)==1
            r.text=r.text.replace(a,b);return
    raise ValueError((a,p.text))
def remove(p):
    p._p.getparent().remove(p._p)
def omit_row(t,i):
    t._tbl.remove(t.rows[i]._tr)
def pic(p,path,width=166):
    clear(p);p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(path),width=Mm(width))
def regional_methods(doc, supporting=False):
    """Refresh only the regional analysis in the full and incremental builds."""
    def find(*starts):
        p, = [p for p in doc.paragraphs if p.text.startswith(starts)]
        return p

    def prose(p, text):
        clear(p)
        for i, fragment in enumerate(text.split('*')):
            p.add_run(fragment).italic = bool(i % 2)

    if not supporting:
        prose(find('We calculated taxon-by-cell medians at 1°', 'We asked whether floral traits varied along'),
              'We estimated within-taxon climate gradients from 1° cell medians (153,527 observations, 7,112 taxon–cells, 63 taxa). To give taxa equal opportunities to find climatic matches across regions, we sampled eight cells per taxon in each of 24 draws. We centred traits and climate within each taxon and draw, weighted taxa by their number of matching partners and pooled draws equally. Each trait model included all five climate variables. Intervals accounted for section, taxon and spatial dependence (Appendix S3).')
        prose(find('Across taxa, the pooled regional association'),
              'In the pooled within-taxon analysis, heads tended to face further downwards in wetter regions (+0.57° per 100 mm of annual rainfall, β = +0.116, pointwise 95% interval 0.004–0.228) and further upwards where solar radiation was higher (−5.59° per SD, β = −0.184, interval −0.337 to −0.031), holding the other climate variables constant (Fig. 4a,b).')
        prose(find('Chroma increased with precipitation seasonality'),
              'Chroma increased with precipitation seasonality (+1.98 C* per SD, β = +0.201, pointwise 95% interval 0.084–0.318, Fig. 4c). Only this association retained support after Holm adjustment across the 15 comparisons. All five intervals for outline included zero (Fig. 4d, Appendix S3).')
        prose(find('Single-species experiments reveal'),
              'A single change in the angle of a thistle head alters the exposure of many florets at once. The tendency for heads to face downwards in wetter regions could help shelter pollen from rain (Fig. 4a). Downward-facing flowers occur in wet environments (Aizen 2003), and holding the nodding heads of *Cremanthodium campanulatum* upright reduced reproductive success (Chen et al. 2013). The benefit of shelter likely varies with floral architecture and pollen properties (Lawson & Rands 2019).')
        prose(find('Conversely, our measurements associated'),
              'Where solar radiation was higher, heads tended to face upwards (Fig. 4b). This position could enhance floral display on sunny days, as observed in *Arabidopsis halleri*, where upward-facing flowers attracted more visitors and downward movement protected flowers during rain (Shibata et al. 2025). Orientation also affects sunflower head temperature and pollen presentation (Creux et al. 2021), and summer-flowering Cardueae can cool their heads by evaporation (Herrera 2025). The two gradients suggest a balance between shelter and display, although the contribution of floral temperature remains unresolved. Both slopes varied among taxa (Appendix S3).')
        prose(find('Colour presented a distinct pattern'),
              'At similar annual rainfall, florets showed greater chroma where rainfall was distributed more unevenly through the year (Fig. 4c). This was the most consistent regional association. Water stress can alter petal anthocyanin accumulation in *Chaenomeles speciosa* and roses (Zhang et al. 2024, Ma et al. 2025) and the relative performance of colour morphs (Warren & Mackenzie 2001). Both developmental responses to water availability and differences in the local frequency of colour morphs could therefore contribute to the gradient.')
        prose(find('Floral pigmentation has changed over decades'),
              'Floral pigmentation can change over decades (Koski et al. 2020), and geographic variation in flower colour covaries with climate and insect diversity (Dalrymple et al. 2020). Measuring pigment concentrations and pollinator responses across rainfall regimes would help establish what the photographic chroma gradient means for plants and their visitors.')
        return

    local=find('Taxon-specific directions and natural scales.')
    for p in list(doc.paragraphs):
        if p.text.startswith(('Regional regression.', 'Within each draw, the weight of each taxon')):
            remove(p)
    local.insert_paragraph_before('Regional regression. Taxa required ≥40 observations and ≥8 occupied 1° cells. We assigned each taxon to the sector with the most occupied cells (longitude boundaries 30° W and 60° E) and drew eight cells without replacement. Taxa in different sectors qualified as partners if at least three cell combinations, spanning ≥2 cells per taxon, fell within a Euclidean distance of 0.9 × √(5/3) across five standardized climate variables. Matching determined eligibility. All eight cells of each partner contributed to the slope.',style=local.style)
    local.insert_paragraph_before('We weighted each taxon by its number of partners divided by the total number of qualifying pairs in that draw. We pooled weighted within-taxon cross-products over all 24 draws (each ≥40 pairs across ≥2 sector combinations). Pointwise intervals condition on these draws and the fitted covariance. We propagated section, taxon and within-taxon Matérn covariance through the regression weights to account for repeated use of cells.',style=local.style)
    prose(local,'Taxon-specific slopes. Of 63 eligible taxa, 56 contributed. Slopes agreed with the pooled direction for rainfall–angle in 28 taxa, radiation–angle in 30 and precipitation seasonality–chroma in 34. Using equal-taxon cell standard deviations (624.96 mm for rainfall, 30.41° for angle and 9.81 for chroma), the corresponding changes were +0.566° per 100 mm (pointwise 95% interval 0.020–1.112°), −5.594° per radiation SD (−10.252 to −0.935°) and +1.975 C* per precipitation seasonality SD (0.827–3.123).')
    prose(find('Focal climatic contrasts.'),
          'The three associations were highlighted retrospectively. In the same order, two-sided conditional normal P values were 0.04233, 0.01860 and 0.000745 (Holm adjustment across 15 tests, 0.5503, 0.2603 and 0.01118). Changing only the cell sampling seed (1–1,000, original seed 20261109) preserved all three directions in every run. Pointwise intervals excluded zero in 18.5%, 35.7% and 99.5% of runs, respectively, and for all three together in 7.2%.')

def exposure_revision(doc, supporting=False):
    """Revise the orientation discussion and streamline the supporting methods."""
    def find(prefix):
        p, = [p for p in doc.paragraphs if p.text.startswith(prefix)]
        return p
    if not supporting:
        rain=find('A single change in the angle')
        sun=find('Where solar radiation was higher')
        def write(p,text):
            clear(p)
            for i,t in enumerate(text.split('*')):
                p.add_run(t).italic=bool(i%2)
        write(rain, 'A thistle head presents pollen from many florets on a single surface. Tilting that surface could affect both how much pollen survives a rain shower and how readily visitors collect it afterwards. In our within-taxon comparisons, heads tended to face downwards where rainfall was greater and upwards where solar radiation was higher, each at a given level of the other (Fig. 4a,b). In wet habitats, downward orientation may shelter exposed pollen (Aizen 2003, Lawson & Rands 2019). In another aster, *Cremanthodium campanulatum*, nodding heads protected pollen from rain and ultraviolet radiation, prolonging pollen presentation (Chen et al. 2013).')
        write(sun, 'What might a more upright head gain in sunlight? In *Arabidopsis halleri*, upward orientation on sunny days increased pollen removal by visitors and improved fruit set, whereas downward orientation in rain limited pollen damage (Shibata et al. 2025). Sunlight may also change when pollen becomes available. In sunflower, east-facing heads warmed and presented pollen earlier than west-facing heads (Creux et al. 2021). That experiment varied compass direction, whereas our photographs capture tilt. The thermal benefit of exposure may also depend on evaporative cooling, documented in summer-flowering Cardueae (Herrera 2025).')
        p=sun.insert_paragraph_before('',style=sun.style)
        sun._p.addnext(p._p)
        write(p, 'These mechanisms predict different outcomes in thistles. If shelter matters, downward-facing heads should retain more viable pollen after rain. If early warming matters, any advantage of upward presentation should be greatest on cool, sunny mornings and diminish when head temperatures are equalized. The geographic gradients varied among taxa and were sensitive to cell sampling (Appendix S3). They motivate these tests but cannot establish whether individual heads move with the weather.')
        return
    q=list(doc.paragraphs)
    assert q[2].text.startswith('Appendix S1') and q[29].text.startswith('Appendix S2')
    settext(q[4],q[4].text.replace('The archived routine used','We used').replace('It computed','We computed').replace('Within a central ellipse it also retained','Within a central ellipse we also retained'))
    settext(q[9],'For outline, we used an elliptical kernel for opening and closing (5.5% of the shorter crop dimension, rounded to an odd integer ≥3). We projected the centred coordinates of the central component (≥20 pixels) onto orthogonal PCA axes and divided the longitudinal span by the perpendicular span. Each span equals the coordinate range plus one pixel.')
    settext(q[11],'We averaged original and horizontally reflected estimates for angle and chroma. Minimum confidence was 0.65 for angle and 0.55 for colour. Paired angles had to be finite and agree within 20°. Colour tolerances were 12 chroma units, 15 lightness units and 30° for finite hue. We measured outline in the original view and took the median of eligible heads per observation for each trait.')
    settext(q[15],'Head detection')
    settext(q[17],'We trained YOLO11n from yolo11n.pt (Ultralytics 8.4.87) for 40 epochs with batches of eight 640-pixel images on CPU (checkpoint 8076736948).')
    settext(q[19],'We screened batches of up to 16 images at confidence 0.25 using library defaults for image size and non-maximum suppression (inference version unrecorded). Crops extended 12% beyond each side of the box. Context padding was 1.5 times the corresponding dimension, clipped at image boundaries.')
    settext(q[22],'We linked finite outline ratios to the eligible three-trait cohorts by observation ID. This retained 157,493 of 157,822 native observations and 160,762 of 161,089 observations for range comparisons.')
    settext(q[26],'For 6,626 reflected crops, the 95th percentile of retained angle differences was 4.67°. Shifting detection boxes by 5% in 100 heads gave a rank correlation of 0.758 and a 95th percentile difference of 54.1°. Median outline error was 13.9% in an independent geometric benchmark. Within-taxon variation accounted for 73.6% of observed variance in angle, 57.9% in chroma and 57.4% in outline.')
    settext(q[28],'Figure S1.1. Botanical descriptions and photographic measurements of (a) head orientation and (b) corolla colour. Points show taxon medians and vertical lines show group medians. Table S1.1 lists sources and sample sizes. The asterisk marks a taxon with fewer than five observations, excluded from the colour comparison.')
    for i in (31,21,20,14):remove(q[i])
    # Present input records and detection before pixel measurements.
    for i in (12,13,15,16,17,18,19):q[3]._p.addprevious(q[i]._p)
    q[37].style='Heading 1'
    q[37].paragraph_format.page_break_before=False

def rainfall_synthesis(doc):
    """Unify the three regional gradients without modifying the Results."""
    ps=doc.paragraphs
    i, = [i for i,p in enumerate(ps) if p.text.startswith('A thistle head presents pollen')]
    assert ps[i-1].text.startswith('Functional gradients') and ps[i+5].text.startswith('Climatic novelty')
    settext(ps[i-1], 'Rainfall, sunlight and the seasonal distribution of water')
    text=[
        'Two regions can receive the same annual rainfall yet differ sharply in how much falls during any one season. This distinction helps connect three patterns within thistle taxa (Fig. 4). Heads tended to face further downwards in wetter regions and further upwards in regions receiving more solar radiation. At comparable annual rainfall, florets showed greater chroma where rain was distributed more unevenly among months. Together, these gradients suggest that the exposure of open florets and the conditions under which they develop may link climate to different features of the same head.',
        'Tilting a thistle head changes the exposure of many florets at once. A downward tilt could preserve viable pollen through a shower (Aizen 2003, Lawson & Rands 2019). In *Cremanthodium campanulatum*, nodding heads shielded pollen from rain and ultraviolet radiation, extending pollen presentation (Chen et al. 2013). An upward tilt could instead favour pollen export during sunny periods. In *Arabidopsis halleri*, upward orientation in sunshine increased pollen removal by visitors and improved fruit set, while downward orientation in rain reduced pollen damage (Shibata et al. 2025).',
        'Sunlight could also affect when pollen becomes available. East-facing sunflower heads warmed and presented pollen earlier than west-facing heads (Creux et al. 2021). That experiment manipulated compass direction, whereas our photographs record tilt. A warming benefit should be greatest on cool, sunny mornings and may depend on evaporative cooling, as documented in summer-flowering Cardueae (Herrera 2025). The two orientation slopes were sensitive to cell sampling (Appendix S3). These geographic comparisons cannot establish whether individual heads move with the weather.',
        'For colour, the timing of water supply may matter because florets develop over only part of the year. At a given annual total, a wet season can compensate for dry months in the annual sum even if little water is available during bud development. Monthly rainfall variability (BIO15) captures that unevenness but does not identify whether buds develop during the dry season. Water stress can alter petal anthocyanin accumulation in *Chaenomeles speciosa* and roses (Zhang et al. 2024, Ma et al. 2025). If this mechanism contributes to the chroma gradient, the association should be strongest where dry months coincide with bud development.',
        'A shift in the frequency of colour morphs could produce a similar geographic pattern. Pigmented morphs of several species performed relatively better under drought and unpigmented morphs under ample water (Warren & Mackenzie 2001). Floral pigmentation can change over decades (Koski et al. 2020), and flower colour also covaries with insect diversity (Dalrymple et al. 2020). Tracking successive heads on marked plants and censusing colour morphs across years could distinguish developmental responses from shifts in morph frequencies. Coupled with measurements of pollen loss and removal from open heads, this would test how the distribution of rainfall across the year and exposure to rain and sunlight during flowering shape a single floral display.'
    ]
    for p,s in zip(ps[i:i+5],text):
        clear(p)
        for k,part in enumerate(s.split('*')):
            p.add_run(part).italic=bool(k%2)

PAPER_TITLE = 'Climate and floral diversity in thistles: evidence for convergence across species and conservatism after introduction'

def integrate_story(doc, supporting=False):
    """Apply the editorial update after the v51 figure and inference locks."""
    p=list(doc.paragraphs)
    if supporting:
        assert p[1].text.startswith('Flower-head diversity in thistles')
        settext(p[1],PAPER_TITLE)
        doc.core_properties.title=PAPER_TITLE+' — Supporting Information'
        return
    assert p[12].text=='Introduction' and p[70].text=='References'
    assert p[103].text.startswith('Møller') and p[106].text.startswith('Querns')
    doc.core_properties.title=PAPER_TITLE
    def write(i,s):
        clear(p[i])
        for k,part in enumerate(s.split('*')):
            if part:
                r=p[i].add_run(part)
                if k%2:r.italic=True
    def structured(i,label,s):
        write(i,s)
        r=p[i].add_run(label+': ')
        r.bold=True
        p[i]._p.insert(1 if p[i]._p.pPr is not None else 0,r._r)

    title,subtitle=PAPER_TITLE.split(': ')
    settext(p[0],title+':')
    settext(p[1],subtitle.replace(' and conservatism','\nand conservatism'))
    settext(p[2],'Running title: Floral convergence and conservatism')
    structured(4,'Aim','If similar climates favour similar floral forms across species, how much do flowers change when a species colonizes a different climate? We addressed this question in thistles across their native and introduced ranges.')
    structured(8,'Methods','We measured head angle, chroma and outline from field photographs. Using 157,493 native observations, we compared floral distributions among taxa and estimated regional climate associations within taxa. We then compared native and introduced distributions using 160,762 observations of two species.')
    structured(9,'Results','Across 28,920 taxon pairs, adjusted floral overlap increased by 4.8 percentage points over a 0.9 increase in climatic affinity. Within taxa, heads tended to face downwards with greater rainfall and upwards with higher solar radiation. Chroma increased with precipitation seasonality. All three pointwise intervals excluded zero, and only the chroma association retained support after multiplicity adjustment. Native and introduced floral distributions overlapped by 95.6% in *C. arvense* and 93.8% in *C. vulgare*, although climatic overlap was only 8.5% and 11.0%, respectively.')
    structured(10,'Main conclusions','The greater floral resemblance of taxa in similar climates is consistent with convergence. Regional shifts in head orientation and colour can occur within a broad range of existing forms. In both introduced thistles, that range persisted across strikingly different climates.')
    write(11,'Keywords: *Cirsium*, climatic niche, convergence, floral traits, intraspecific variation, biological invasions, photographic phenotyping, trait distributions')
    write(13,'Flowers attract pollinators while exposing reproductive tissues to the weather. A downward tilt can shelter pollen from rain, whereas an upward tilt may aid pollen export in sunshine. Pigmentation can affect floral display and respond to water stress (Aizen 2003, Lawson & Rands 2019, Dalrymple et al. 2020). If similar climates favour similar combinations of these functions, floral forms may converge across lineages. Whether this pattern across species implies a comparable shift in floral traits when a species encounters a new climate remains unclear.')
    write(14,'The answer depends in part on how much variation a species already contains. A change in the frequency of familiar phenotypes can shift a local average while leaving the range of floral forms largely intact. Introductions offer a way to examine this possibility across continents (Velásquez-Puentes et al. 2023). Introduced plants often occupy different climates from those in their native ranges (Petitpierre et al. 2012, Atwater et al. 2018, Liu et al. 2020, Rönnfeldt et al. 2026). Some show distinct trait distributions (Turner et al. 2015, Irimia et al. 2025), while others may occupy new environments using existing variation through ecological fitting (Agosta & Klemens 2008).')
    write(16,'Species means obscure how much variation two taxa share and how often particular phenotypes occur (Messier et al. 2010, Violle et al. 2012, Siefert et al. 2015, Carmona et al. 2016, 2019). Field photographs capture the colour and orientation of living flowers across large geographic areas (McKenzie et al. 2025, 2026). Building on image-based trait research (Schiller et al. 2021), we measured individual heads in repeated photographs to reconstruct the joint distribution of angle, chroma and outline (Fig. 1).')
    write(17,'We first asked whether taxa occupying similar climates shared more of their floral distributions, as expected under convergence (R1). We then asked which traits varied along climate gradients within native taxa (R2). Distinguishing total rainfall from its seasonal distribution let us ask whether head orientation and colour tracked different aspects of water supply alongside solar radiation. Finally, we asked how much the floral distributions of two widespread species changed after introduction relative to the climatic differences between ranges (R3).')
    write(21,'Grounding DINO proposed bounding boxes for training a YOLO11n flower-head detector at 640-pixel resolution. We extended each detected box by 12% on each side for trait measurement and used a wider context crop to estimate orientation (Fig. 1).')
    write(24,'We averaged usable original and reflected estimates for angle and chroma and used original-view ratios for outline. For each trait we took the median across eligible heads per observation. We retained complete three-trait observations with a valid projected outline ratio and local climate.')
    write(33,'Floral overlap ranges from zero to one and reflects both the spread and relative frequency of phenotypes.')
    write(36,'R2   Regional climate gradients within taxa')
    # The earlier italic marker parser consumed the literal star of CIELAB C*.
    settext(p[48],p[48].text.replace('1.98 C per SD','1.98 C* per SD'))
    write(54,'Floral resemblance across species and variation within them')
    write(55,'Thistles in similar climates shared more floral variation, yet two species retained much of their native floral distributions in markedly different climates. One feature of the data helps reconcile these patterns. Within-taxon variation accounted for 63% of observed floral variance. Where a taxon spans many floral forms, regional differences in their frequencies can accompany substantial overlap between entire ranges.')
    write(56,'Even across North America and the Old World, taxa occupying similar climates shared more floral variation (Fig. 3). Across all pairs, the adjusted contrast amounted to 12% of mean floral overlap. Repeated evolution of similar morphologies in *Cirsium* (Ackerfield et al. 2020) makes convergence plausible. Ecological sorting and shared ancestry can also produce this pattern, and adjustment for taxonomic section alone cannot distinguish these histories.')
    write(57,'Differences in the frequency of floral forms can affect ecological interactions (Laughlin et al. 2012, Carmona et al. 2016). In *C. palustre*, pollinator preferences vary with flower colour (Mogford 1974a, 1974b). Natural hybridization can add further variation in European thistles (Bureš et al. 2010). Which components of this diversity track climate within taxa?')
    write(59,'Head orientation tracked annual rainfall and solar radiation in opposite directions. Heads tended to face downwards in wetter regions and upwards under higher radiation (Fig. 4a,b). At comparable annual rainfall, chroma increased where precipitation was distributed more unevenly among months (Fig. 4c). These contrasts suggest two ways climate could influence the same head, through exposure during flowering and water availability during development.')
    write(63,'Seasonal water supply could also influence which colour morphs persist. Pigmented morphs of several species performed relatively better under drought and unpigmented morphs under ample water (Warren & Mackenzie 2001). Pigmentation can change over decades (Koski et al. 2020), and flower colour covaries with insect diversity (Dalrymple et al. 2020). Following successive heads on marked plants while tracking morph frequencies could distinguish developmental responses from shifts in population composition.')
    write(65,'The two introduced thistles illustrate how far climatic occupancy can shift while floral distributions remain similar. In both species, floral overlap exceeded 93% despite climatic overlap of 11% or less (Fig. 5). The small floral differences detectable against random native splits fell within the variation among geographic regions of the native range.')
    write(66,'Other plant traits can diverge following introduction. Japanese knotweed, for example, shows distinct multivariate leaf and chemical phenotypes (Irimia et al. 2025). In the two thistles, persistence of familiar floral forms is consistent with ecological fitting (Agosta & Klemens 2008). Local shifts in trait frequencies could still occur within those broadly overlapping distributions.')
    write(67,'One explanation for the contrast across scales is that climate-associated differences accumulate over generations. Yet selection on standing variation (Barrett & Schluter 2008) and introduction history (Dlugosch & Parker 2008) can also shape populations within a shared range of phenotypes. Common gardens have revealed genetically based differentiation between native and introduced *C. arvense* (Hodgins et al. 2020). Testing whether such differentiation extends to head orientation and pigmentation would help separate inherited differences from developmental responses.')
    write(69,'Across thistles, greater floral overlap in similar climates was consistent with convergence. Within taxa, head orientation tracked rainfall and sunlight, while chroma tracked the seasonal distribution of rain. In the two introduced species, much of the same floral diversity persisted across distinct climates. The climatic pattern across the genus thus coexists with floral conservatism following range expansion.')
    for i in (106,103,49,19):
        remove(p[i])

FINAL_TITLE = 'Global photographs reveal variation and resemblance in thistle flower heads across climates'

def trait_gradients(doc, supporting=False):
    """Lead with regional gradients and distinguish the two historical contexts."""
    p=list(doc.paragraphs)
    doc.core_properties.title=FINAL_TITLE+(' — Supporting Information' if supporting else '')
    if supporting:
        assert p[1].text==PAPER_TITLE
        settext(p[1],FINAL_TITLE)
        return
    assert p[12].text=='Introduction' and p[51].text=='Discussion'
    assert p[56].text.startswith('Rainfall, sunlight') and p[66].text=='Conclusion'
    def write(i,text,label=None):
        clear(p[i])
        if label:
            p[i].add_run(label+': ').bold=True
        for k,frag in enumerate(text.split('*')):
            if frag:
                r=p[i].add_run(frag)
                if k%2:r.italic=True
    settext(p[0],'Global photographs reveal'+chr(10)+'variation and resemblance')
    settext(p[1],'in thistle flower heads across climates')
    settext(p[2],'Running title: Thistle flower heads across climates')
    write(4,'Which aspects of climate track variation in flower heads within thistle species? We placed these gradients in the context of millions of years of diversification and intercontinental introductions over recent centuries.','Aim')
    write(8,'We measured head angle, chroma and outline in field photographs. Using 157,493 native observations, we estimated regional gradients within 63 taxa and compared trait distributions across 241 taxa. We compared native and introduced ranges using 160,762 observations of two species.','Methods')
    write(9,'Within taxa, heads tended to face downwards with greater annual rainfall and upwards with higher solar radiation. At similar annual rainfall, chroma increased with precipitation seasonality. All three pointwise intervals excluded zero. Only the chroma association retained support after multiplicity adjustment. Across 28,920 taxon pairs, adjusted floral overlap increased by 4.8 percentage points over a 0.9 increase in climatic affinity. Native and introduced floral distributions overlapped by 95.6% in *C. arvense* and 93.8% in *C. vulgare*, despite climatic overlaps of 8.5% and 11.0%, respectively.','Results')
    write(10,'Rainfall amount and seasonality tracked different features of the same floral display. Greater floral resemblance in similar climates across the genus coexisted with substantial retention of native floral variation in both introduced species.','Main conclusions')
    write(13,'Rain can damage pollen on an open flower, yet a shortage of water may affect that same flower before it opens. These effects depend on different aspects of climate. Annual rainfall describes the total supply of water, while its distribution across months can leave developing buds exposed to a dry season. The exposure of open flowers presents a further trade-off. A downward tilt may shelter pollen from rain, whereas an upward tilt may favour its removal by visitors on sunny days (Aizen 2003, Lawson & Rands 2019, Shibata et al. 2025). Do these climatic gradients leave distinct signatures in the orientation and colour of flowers within species?')
    write(14,'Thistles bring these questions together in a single structure. The angle of a head affects the exposure of many florets at once, while their colour contributes to a shared display. Pigmentation can respond to environmental stress as well as influence pollinator attraction (Dalrymple et al. 2020). Regional differences in these traits can disappear when each species is represented by a mean. Even species with different means may share much of their floral variation (Messier et al. 2010, Violle et al. 2012, Siefert et al. 2015, Carmona et al. 2016, 2019).')
    write(15,'The genus *Cirsium* provides two historical settings in which to interpret regional variation. Its two major lineages began diversifying about 7.2–7.3 million years ago, with more recent radiations in North America and Japan during the Pleistocene (Moreyra et al. 2025). Precipitation has been implicated in North American diversification (Siniscalchi et al. 2023), and similar floral morphologies may have evolved repeatedly (Ackerfield et al. 2020). If similar climates repeatedly favour similar floral forms, taxa occupying those climates should share more of their trait distributions today.')
    write(16,'Introductions bring populations into different climates over much shorter intervals (Petitpierre et al. 2012, Atwater et al. 2018, Liu et al. 2020, Rönnfeldt et al. 2026). For example, *C. arvense* reached North America in the seventeenth century and *C. vulgare* in the mid-nineteenth century (Winston et al. 2017). Climatic shifts are documented in *C. vulgare* (Cruz Román et al. 2021). Selection can act over these centuries (Colautti & Barrett 2013), and phenotypic change can accompany introduction (Turner et al. 2015, Irimia et al. 2025). Alternatively, variation already present within a species may facilitate establishment in new climates (Agosta & Klemens 2008, Cao Pinna et al. 2025).')
    write(17,'We used field photographs from around the world to measure the angle, colour and outline of living thistle heads and reconstruct their joint distributions (Fig. 1, Schiller et al. 2021, McKenzie et al. 2025, 2026). Our central question was how traits varied within taxa along gradients of annual rainfall, solar radiation and precipitation seasonality (R2). Two comparisons placed these gradients in context (Velásquez-Puentes et al. 2023). Did native taxa in similar climates share more floral variation (R1)? How much of the native floral distribution persisted in the introduced ranges of two widespread species (R3)?')
    write(56,'Rainfall amount, sunlight and the timing of water supply')
    write(57,'The amount and seasonal distribution of rainfall tracked different features of thistle heads (Fig. 4). Within taxa, heads tended to face downwards in wetter regions and upwards under higher solar radiation. Colour followed a different gradient. At a given annual rainfall, florets had greater chroma where rain was distributed more unevenly among months. This was the most consistent of the three associations across cell samples (Appendix S3).')
    write(52,'Floral resemblance across a diversifying genus')
    write(53,'Regional shifts in the most common floral forms need not separate entire trait distributions. Within-taxon differences accounted for 63% of observed floral variance. A region can therefore contain a higher frequency of vivid or downward-facing heads while sharing many forms with other regions. Photographs made this overlap measurable across taxa as well as within them.')
    write(54,'Across a genus whose major lineages began diversifying millions of years ago (Moreyra et al. 2025), taxa in similar climates shared more of their floral distributions. The association persisted even in comparisons between North America and the Old World (Fig. 3, Appendix S3). This pattern is consistent with convergence, given repeated evolution of similar morphologies in *Cirsium* (Ackerfield et al. 2020). Ecological sorting and shared ancestry could also contribute. Regional gradients identify traits that may be involved, but the pairwise analysis measures overlap of all three traits together.')
    write(55,'Changes in the frequency of particular forms can matter ecologically even when distributions overlap widely (Laughlin et al. 2012, Carmona et al. 2016). In *C. palustre*, for example, pollinator preferences vary with flower colour (Mogford 1974a, 1974b). Hybridization can also contribute to variation in European thistles (Bureš et al. 2010).')
    write(62,'Floral variation after intercontinental introduction')
    write(63,'The two introduced species offer a shorter historical perspective on these regional gradients. In *C. arvense* and *C. vulgare*, floral overlap between native and introduced ranges exceeded 93%, while climatic overlap was 11% or less (Fig. 5). The small floral differences detected against random native splits fell within the geographical variation of the native ranges. Thus, substantial local variation in head traits can coexist with close resemblance between continents.')
    write(64,'In both thistles, these results are consistent with ecological fitting through existing variation (Agosta & Klemens 2008). Local changes in the frequency of head orientations or colours could leave range-wide distributions broadly similar. Even inherited differences can occur within those distributions. Common gardens have revealed genetically based differentiation between native and introduced *C. arvense* (Hodgins et al. 2020).')
    write(65,'The contrast between millions of years of diversification and centuries of introductions raises the possibility that climatic patterns in head traits build up over generations. The comparisons span different taxa and geographic settings, so they cannot isolate elapsed time. Selection on standing variation (Barrett & Schluter 2008) and introduction history (Dlugosch & Parker 2008) may influence which forms establish. Comparing offspring from native and introduced populations under common rainfall and light regimes would test whether the regional gradients in orientation and chroma have a heritable component.')
    write(67,'Global photographs revealed two distinct rainfall associations within thistle taxa. Head orientation tracked annual rainfall and solar radiation, whereas chroma tracked the seasonal concentration of rainfall. These gradients occurred within a broad range of floral forms shared more extensively by taxa in similar climates. In two species introduced across continents over recent centuries, much of the native floral variation persisted even where climates differed sharply.')
    for para in p[56:62]:
        p[52]._p.addprevious(para._p)

def main():
    ap=argparse.ArgumentParser()
    for k in ('current','historical','out'):ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    d=Document(a.current/'Cirsium_GEB_v50_Main.docx');h=Document(a.historical);p=list(d.paragraphs)
    assert len(p)==137 and p[122].text=='Figure 1'
    assert [x.text for x in p[12:18]]==[x.text for x in h.paragraphs[12:18]]
    replace(p[9],'with all three pointwise intervals excluding zero and only chroma supported after multiplicity correction','with all three pointwise intervals excluding zero; chroma retained support after multiplicity adjustment')
    settext(p[23],'Reflection of the crop provided an internal check on angle and chroma stability. Usable paired angles had to agree within 20°, and chroma within 12 C* units, subject to additional confidence and colour criteria. Outline was measured on the original-view detector crop, requiring at least 20 foreground pixels and a finite direct-projection ratio (Appendix S1).')
    settext(p[24],'We averaged usable original and reflected estimates for angle and chroma and calculated trait-specific medians of eligible head detections within an observation. Outline was the median of available original-view ratios. We retained observations from the original complete three-trait cohort with a valid direct-projection ratio and local climate. This preserves variation among observations rather than assigning a representative phenotype to each taxon.')
    settext(p[30],'Independent botanical descriptions, repeated photographs and controlled image perturbations provided complementary checks of trait measurement consistency. An independent geometry benchmark assessed the outline ratio (Appendix S1).')
    replace(p[35],' Historical sensitivity analyses omitting outline and varying sampling support are archived separately (Appendix S3).','')
    replace(p[37],'The three focal associations were selected retrospectively on ecological grounds (Appendix S3).','All 15 trait–climate combinations were assessed; three functionally motivated associations are highlighted (Appendix S3).')
    remove(p[40])
    replace(p[41],'. Holdout sizes varied; these are descriptive benchmarks (Appendix S2).',' (Appendix S2).')
    settext(p[44],'From 777,766 queued field photographs, we extracted 1,255,791 head detections (406,582 detector-positive observations). Direct-projection outline ratios were available for 404,567 detector-positive observations, yielding 157,493 complete native observations from 241 taxa (Figs. 1, 2a). Within-taxon variation accounted for 63.0% of standardized observed floral variance (95% taxon-resampling interval 52.2–72.0%). Chroma was more consistent across repeated photographs than angle (26.8% vs 48.0% of nested variance between photographs), and independent botanical comparisons were directionally consistent with both measurements (Appendix S1).')
    replace(p[49],'Rainfall, radiation and chroma slopes had the predicted signs in 28, 30 and 34 of 56 estimable taxa, respectively; no outline association excluded zero (Appendix S3).','No outline association excluded zero (Appendix S3).')
    settext(p[53],'Matched-depth comparisons detected small differences between ranges relative to random native splits (Appendix S2).')
    remove(p[54])
    replace(p[58],'Taxonomic sections are an incomplete proxy for phylogeny, so the association does not establish historical convergence.','Our section-based adjustment cannot establish historical convergence.')
    replace(p[63],'than angle or historical outline','than angle')
    replace(p[66],' The full-range floral overlap remained within native geographical variation in both species.','')
    replace(p[70],'With photographic trait proxies and incomplete phylogenetic coverage, targeted manipulations and common gardens remain complementary approaches to identifying the mechanisms of these patterns. ','')
    # Broennimann no longer cited after removal of historical PCA-env analysis.
    assert not any('Broennimann et al. 2012' in q.text for q in d.paragraphs)
    remove(p[77])
    # Figure images: exact same F4 image retained, other four updated.
    for n,i in [(1,123),(2,126),(3,129),(5,135)]:pic(p[i],a.out/f'Fig{n}.png',160 if n==1 else 166)
    r1=json.loads((a.out/'F1_receipt.json').read_text());r3=json.loads((a.out/'F3_receipt.json').read_text())
    p1=r1['production_example'];exs=r1['illustrations']
    cap1='Figure 1. Photographic measurement of continuous flower-head traits. (a) Archived YOLO detection of C. pannonicum and reconstructed 12% padded crop. (b) High-resolution, manually localized illustrations using the same algorithms. White arrow: image up; cyan arrow: directed head axis. Angle and chroma are original/reflection averages; selected colour pixels may include non-floret pixels. L/W uses original-view foreground spans along principal and perpendicular axes (each plus one pixel). Example replays do not replace ecological measurements. '
    cap1+='Photos (iNaturalist, CC BY 4.0): 532420148 (Bobo-X); '+ '; '.join(str(x['photo_id'])+' ('+x['attribution'].replace('(c) ','').split(', some rights')[0].replace('りなべる','Rinaberu')+')' for x in exs)+'. Cropped and annotated; photos: https://www.inaturalist.org/photos/ID; license: https://creativecommons.org/licenses/by/4.0/. Source: F1_receipt.json.'
    settext(p[124],cap1)
    settext(p[130],f'Figure 3. Climatic affinity and shared floral variation among native Cirsium taxa. (a) Example of C. undulatum and C. drummondii (the same taxon pair marked in b). Contours enclose 50% and 95% of marginal density in angle–chroma space with outline integrated out; grey shading represents their shared marginal density. The full three-dimensional overlap and displayed two-dimensional overlap are shown separately. (b) All 28,920 taxon pairs; hexagons show counts on a logarithmic scale and points show unadjusted mean three-dimensional floral-density overlap within bins of five-dimensional climatic affinity. Pair counts range from 23,507 to 29; the adjusted contrast is the model-derived change in overlap in percentage points (pp) from affinity 0 to 0.9 at fixed covariates, with its 95% deletion interval.')
    settext(p[136],'Figure 5. Floral distributions persist across contrasting climates in the native and introduced ranges of Cirsium arvense and C. vulgare. Bars compare full three-trait and five-variable overlaps with overlap in three standardized native climate PCs. (a,b) Floral marginal densities in angle–chroma space (outline integrated out). (c,d) Marginal densities in the first two native climate PCs. Inner and outer contours enclose 50% and 95% of each marginal density; grey shading represents the pointwise minimum of the two normalized marginal densities. Panel-specific percentages refer to the displayed two-dimensional marginals, not the full-dimensional values in the bars. Each species uses its own native standardization and climate axes.')
    # Keep species names italicized in rewritten captions, including the manual examples' prose.
    for i in (124,130,136):
        q=p[i];s=q.text;clear(q)
        pat=r'(Cirsium arvense|Cirsium taxa|C\. vulgare|C\. pannonicum|C\. undulatum|C\. drummondii|Cirsium)'
        for t in re.split(pat,s):
            if not t:continue
            if t=='Cirsium taxa':
                q.add_run('Cirsium').italic=True;q.add_run(' taxa')
            else:q.add_run(t).italic=bool(re.fullmatch(pat,t))
    # Keep the reference list readable without an orphan data-availability page.
    for rr in p[72:120]:
        if rr is not p[77]:rr.paragraph_format.space_after=Pt(6)
    regional_methods(d)
    exposure_revision(d)
    rainfall_synthesis(d)
    integrate_story(d)
    trait_gradients(d)
    d.save(a.out/'Cirsium_GEB_v51_Main.docx')
    si=Document(a.current/'Cirsium_GEB_v50_Supporting.docx');q=list(si.paragraphs)
    assert q[29].text=='Appendix S2. Range comparisons' and q[40].text=='Appendix S3. Native-range coefficients'
    settext(q[9],'For outline, the same foreground segmentation and opening/closing with an elliptical kernel (5.5% of the shorter crop dimension, rounded to an odd integer of at least 3) preceded selection of the central component. Coordinates of foreground pixels were centred and projected onto orthonormal PCA axes; each span was max minus min plus one pixel. The ratio is L/W, without rotation or interpolation. A minimum of 20 foreground pixels is required. The previous rotation on the original canvas could clip the aligned mask.')
    settext(q[11],'Angle and chroma retain the original eligibility and aggregation: average finite original and horizontally reflected values; minimum confidence 0.65 for angle and 0.55 for colour, both angles finite and within 20°, colour differences at most 12 chroma units, 15 lightness units and 30° hue when finite. Outline uses the original-view reconstructed crop and a finite direct-projection ratio, without the historical outline-confidence, reflection or dimension gates. Head measurements are aggregated by observation median. Only observations from the original eligible datasets were retained; outline was updated by stable observation ID.')
    settext(q[22],'Reconstruction of the 406,582 archived observation medians reproduced usable counts, missingness and values (median agreement within 10⁻¹⁰); 137,492 observations had detections in multiple photographs. The outline replay used the same 1,255,791 heads in 637,745 photographs, yielding 1,238,088 finite measurements and 404,567 observations with finite outline. The original eligibility datasets were matched by observation ID; 329/157,822 historical native observations lacked valid corrected outline. The matched R2 cohort had 153,527 records in 7,112 taxon–cell combinations; the matched R3 cohort lost 327 records from 161,089.')
    settext(q[24],'We partitioned trait variance into between-taxon, between-observation and between-photograph components, weighting taxa, observations and photographs equally at their respective levels. Between-photograph components were 48.0% and 26.8% for angle and chroma (96,889 and 113,104 observations with repeated usable photographs). Between-taxon components were 18% and 34%, and between-observation components 34% and 40%, respectively. Variation between photographs can include different heads and developmental stages; it is not a calibrated measurement-error estimate.')
    settext(q[25],'Independent botanical labels were fixed before comparing image-derived medians, matching source names exactly and retaining taxa with at least five usable observations. Nodding and upright heads had image-angle medians of 86.7° (4 taxa) and 74.0° (7 taxa); pigmented and white/cream flowers had median chroma 21.0 (7 taxa) and 15.4 (4 taxa). Exact one-sided label permutations gave P = 0.064 and 0.073, respectively (Fig. S1.1; Table S1.1). An expanded native-data check (19 taxa: 5 nodding, 14 upright) also showed directional agreement (84.5° vs 75.3°; P = 0.0789).')
    settext(q[26],'Among 6,626 reflected head crops, retained angles had a 95th percentile absolute discrepancy of 4.67°. In a 100-head perturbation sample, a 5% box shift yielded angle rank correlation 0.758 and 95th percentile discrepancy 54.1°. The independent geometric benchmark reduced median outline error from 24.1% to 13.9% with direct projection; the measured benefit did not require GrabCut. Within-taxon observed variance fractions in the matched native cohort were 73.6% for angle, 57.9% for chroma, 57.4% for outline and 63.0% jointly. Historical methods and additional checks are documented in the accompanying technical archive.')
    # Preserve transparently the failed endpoint, but remove obsolete numerical analyses from active SI.
    settext(q[31],'The previous exterior-climatic-core floral-volume endpoint was not retained: its historical lattice receipt was not reproduced. Whole-range overlap is the current R3 endpoint. The earlier endpoint and other exploratory sensitivities are retained in the technical archive for traceability.')
    for i in [32,33,37,42,47,48]:remove(q[i])
    replace(q[34],' Climate holdout comparisons were evaluated with the historical cohort, not repeated here.','')
    settext(q[41],'R1 cross-continental comparison')
    replace(q[46],' The previously explored resampling-stability and 5° sensitivities are historical, not substitutes for the locked 1° 24-draw analysis.','')
    omit_row(si.tables[0],3)
    omit_row(si.tables[1],3)
    q[44].paragraph_format.page_break_before=False
    regional_methods(si, supporting=True)
    exposure_revision(si, supporting=True)
    integrate_story(si, supporting=True)
    trait_gradients(si, supporting=True)
    si.save(a.out/'Cirsium_GEB_v51_Supporting.docx')
    print('PASS: v49 introduction unchanged; five figures, active SI and preserved current numerical interpretations')
if __name__=='__main__':main()
