from pathlib import Path
from copy import deepcopy
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
from docx import Document
from docx.shared import Inches

here=Path(__file__).resolve().parent
src=here.parent/'v36'
if not src.exists():src=here.parent/'GEB_v36'
# Use archived full-range primary estimates and same geographic holdout rows from v36.
data=pd.read_csv(src/'results/overlap_reference_climate.csv')
fig,ax=plt.subplots(figsize=(7.4,3.7))
fig.subplots_adjust(left=.26,right=.93,top=.84,bottom=.23)
teal='#386b72';orange='#b35d27'
for j,(species,clim,floral) in enumerate([('Cirsium arvense',.084,.955),('Cirsium vulgare',.109,.938)]):
    h=data[(data.species==species)&(data.kind=='native_geographic_holdout')]
    assert len(h)==[18,11][j]
    for k,(col,val) in enumerate([('annual_climate_overlap',clim),('native_native_overlap',floral)]):
        y=3.4-j*2.2-k*.80
        x=h[col].to_numpy()*100
        jitter=np.linspace(-.095,.095,len(x))
        ax.plot([x.min(),x.max()],[y,y],lw=3,color='#b9d0d0',zorder=1,solid_capstyle='round')
        ax.scatter(x,y+jitter,s=17,facecolor='white',edgecolor=teal,linewidth=.75,zorder=2)
        ax.vlines(np.median(x),y-.18,y+.18,color=teal,lw=2,zorder=3)
        ax.scatter([100*val],[y],s=76,marker='D',facecolor=orange,edgecolor='white',lw=.8,zorder=5)
        ax.text(100*val, y+.30,f'{100*val:.1f}%',ha='center',va='bottom',fontsize=11,color=orange,fontweight='bold',clip_on=False)
    ax.text(-.37,3.95-j*2.2, species, transform=ax.get_yaxis_transform(),fontsize=11,fontstyle='italic',fontweight='bold',va='center')
    for k,label in enumerate(['Annual climate','Flower-head traits']):
        ax.text(-.025,3.4-j*2.2-k*.80,label,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=10)
ax.axhline(2.0,color='#d8d8d8',lw=.8)
ax.set(xlim=(-2,102),ylim=(-.05,4.2),yticks=[],xticks=[0,20,40,60,80,100],xlabel='Distribution overlap (%)')
ax.grid(axis='x',color='#e4e4e4',linewidth=.7); ax.set_axisbelow(True)
for spine in ['left','right','top']:ax.spines[spine].set_visible(False)
ax.spines['bottom'].set_color('#888')
ax.tick_params(axis='x',labelsize=10,length=3)
ax.legend(handles=[Line2D([0],[0],marker='o',color='#b9d0d0',markeredgecolor=teal,markerfacecolor='white',label='Native geographic holdouts',markersize=5,lw=2),
                   Line2D([0],[0],marker='|',color=teal,label='Native median',markersize=11,lw=0,markeredgewidth=2),
                   Line2D([0],[0],marker='D',color=orange,label='Native vs introduced',markersize=7,lw=0)],
          loc='upper center',bbox_to_anchor=(.5,-.24),frameon=False,ncol=3,fontsize=9,columnspacing=1.2,handletextpad=.35)
fig.savefig(here/'Fig4.png',dpi=450,bbox_inches='tight',pad_inches=.1)
fig.savefig(here/'Fig4.pdf',bbox_inches='tight',pad_inches=.1)
plt.close(fig)

d=Document(src/'Cirsium_GEB_v36_Main.docx');p=d.paragraphs
def setp(i,text,label=None,paras=p):
    a=paras[i];start=1 if label else 0
    fmt=deepcopy(a.runs[start]._r.rPr)
    if label:assert a.runs[0].text==label
    for r in a.runs[start:]:r._r.getparent().remove(r._r)
    for part in re.split(r'(C\. arvense|C\. vulgare|Cirsium|C\. palustre|Cremanthodium campanulatum|Arabidopsis halleri|Chaenomeles speciosa|Mimulus guttatus|Lythrum salicaria|Centaurea diffusa)',text):
        if part:
            r=a.add_run(part)
            if fmt is not None:r._r.insert(0,deepcopy(fmt))
            if re.fullmatch(r'C\. arvense|C\. vulgare|Cirsium|C\. palustre|Cremanthodium campanulatum|Arabidopsis halleri|Chaenomeles speciosa|Mimulus guttatus|Lythrum salicaria|Centaurea diffusa',part):r.italic=True
def remove(a):
    e=a._element;e.getparent().remove(e)
def nwords(paras):return sum(len(a.text.split()) for a in paras)
old=nwords(p[:88])
setp(3,'Do thistles in similar climates converge in floral form, and which ecological functions might explain regional floral gradients? We use introductions across continents as a natural experiment to test a prediction of strong developmental plasticity.','Aim: ')
setp(7,'We developed a photographic pipeline to quantify head angle, chroma and outline in 157,822 native observations. We compared floral distributions among taxa and climatic gradients within taxa, then compared native and introduced distributions in 161,089 observations of two widespread species.','Methods: ')
setp(8,'Within-taxon variation accounted for 70.5% of observed floral variance. Adjusted floral overlap increased by 4.7 percentage points across a 0.9 climatic affinity contrast. Within taxa, heads faced farther down with rainfall and farther up with radiation, whereas chroma increased with precipitation seasonality. Floral overlap between ranges far exceeded annual climate overlap (0.955 versus 0.084 in C. arvense; 0.938 versus 0.109 in C. vulgare) and was within native geographical variation. Flowers beyond the native climatic core covered 88.0% and 92.6% of native floral volume.','Results: ')
setp(9,'Climate-associated resemblance is consistent with floral convergence, and regional gradients suggest contrasting roles of protection, display and pigmentation. Persistence of floral distributions across unfamiliar climates argues against strong, uniform developmental plasticity alone and is consistent with longer-term differentiation.','Main conclusions: ')
setp(14,'Species means can conceal different distributions of floral forms. Retaining intraspecific variation changes how functional diversity is understood (Messier et al. 2010, Violle et al. 2012, Siefert et al. 2015, Carmona et al. 2016, 2019). Photographs enable continuous measurements of floral variation at continental scales (McKenzie et al. 2025, 2026); we developed and evaluated a pipeline to recover these distributions (Fig. 1).')
setp(18,'Introduced plants frequently occupy climates that differ from those in their native ranges, though the extent of niche shifts depends on climatic availability and comparison methods (Petitpierre et al. 2012, Atwater et al. 2018, Liu et al. 2020, Rönnfeldt et al. 2026).')
setp(19,'Climatic occupancy shifts have been documented in C. vulgare (Cruz Román et al. 2021), and intraspecific variation has been linked to invasion dynamics (Cao Pinna et al. 2025). Common-garden research on Centaurea diffusa further links invasion history to morphology and life history (Turner et al. 2015). Yet niche shifts do not reveal whether flowers in unfamiliar climates are novel forms or part of native diversity.')
setp(20,'A strong, broadly directional developmental response to climate should displace floral distributions after introduction. We test this prediction by comparing floral and climate distributions and assessing how much native floral diversity occurs beyond the native climatic core (R3). This natural experiment tests net phenotypic outcomes, not genotype-specific reaction norms.')
setp(23,'Photographic phenotyping')
setp(24,'We located visible flower heads in iNaturalist photographs using YOLO11n trained on Grounding DINO bounding-box labels. Crops were segmented by colour contrast and centrality; floral masks used hue, saturation and brightness. We extracted three continuous traits (Fig. 1a). Image-referenced head angle was the orientation of the principal foreground axis towards the florets, from 0° (upward) to 180° (downward) after available EXIF orientation correction. Corolla chroma was the median CIELAB C* = √(a*² + b*²) of selected floral pixels, and outline was the height-to-width ratio of the principal-axis-aligned foreground bounding rectangle.')
setp(31,'We averaged usable measurements from original and horizontally reflected crops, then took trait-specific medians of all usable head detections within each observation. Only observations with all three traits entered the ecological analyses. Photo-level medians were retained for repeatability checks. Detection thresholds, segmentation, colour selection, quality filters and aggregation are documented in Appendix S1.')
setp(38,'We partitioned trait variance into between-taxon, between-observation and between-photograph components across observations with repeated usable images, weighting each level equally. Independent botanical descriptions provided external orientation and colour comparisons. We also partitioned the trace of the standardized observation-level phenotype covariance into within- and among-taxon components (equal taxon weight; 9,999 taxon resamples; Appendix S1).')
setp(46,'For each species we standardized the three floral traits and five annual climate variables to its native observations and estimated Gaussian KDEs (bandwidth 0.5 native SD). Overlap is the integral of the pointwise minimum of two densities, ranging from zero (no overlap) to one (identical). Climate overlap used mixture importance sampling (three batches of 32,768 points); floral overlap used lattice integration (spacing 0.25). We repeated comparisons using three annual climate PCs and three seasonal variables (precipitation and radiation in the observation month, maximum temperature in the preceding month), and compared 20° native geographic holdouts with their remaining native records (Appendix S2).')
setp(48,'We classified introduced observations outside the background-corrected native 95% climate core using PCA-env (Broennimann et al. 2012, Petitpierre et al. 2012). We compared the 95% floral density volumes of all native observations and introduced observations outside this core on a standardized lattice. Dividing the shared volume by each of the two volumes quantified exterior flowers within native space and native diversity represented outside the climatic core, respectively (Appendix S2).')
setp(52,'Photographic phenotyping')
setp(53,'From 777,766 field photographs, we extracted 1,255,791 head detections (406,582 detector-positive observations), yielding 157,822 complete native observations from 242 taxa (Fig. 1a,b). Within-taxon variation accounted for 70.5% of standardized observed floral variance (95% taxon-resampling interval 66.6–74.2%).')
setp(54,'Chroma was the most repeatable trait across photographs (Fig. 1c; 26.8% photo-level variance versus 48.0% for angle). Image-referenced orientation and outline were more sensitive to framing and resolution. Independent botanical descriptions distinguished orientation and colour in the expected directions (Fig. 1d,e); in an expanded native-data comparison of 19 taxa, nodding heads had a median angle 9.2° greater than upright heads. Technical perturbations, variance components and reference comparisons are reported in Appendix S1.')
setp(57,'Across 29,161 taxon pairs, mean floral overlap was 38.3%. Despite extensive within-taxon variation, adjusted overlap increased by 4.7 percentage points (95% deletion interval 2.5–6.8) across climatic affinity from 0 to 0.9, equivalent to 12% of mean overlap (Fig. 2). The association persisted without outline and in 13,635 North America–Old World pairs (β = 0.033, deletion interval 0.009–0.056; Appendix S3).')
setp(59,'Within taxa, heads faced farther down with annual rainfall (+0.57° per 100 mm) and farther up with radiation (−5.79° per SD), after accounting for the other climate variables (Fig. 3a,b). The standardized coefficients were +0.117 and −0.190 at 1°. Both retained their directions at 5°, although the radiation interval included zero and spatial checks weakened the rainfall association.')
setp(60,'Chroma increased with precipitation seasonality (+2.02 C* per SD; β = +0.206), the most consistent of the three associations across spatial checks (Fig. 3c). At 1°, the three focal pointwise intervals excluded zero (Fig. 3d). The rainfall, radiation and chroma slopes had the predicted signs in 27, 29 and 34 of 56 taxa, respectively; these are pooled rather than universal responses (Appendix S3).')
setp(61,'Regional gradients identify climates in which typical flowers differ. We next test whether introductions into unfamiliar climates displace the floral distributions.')
setp(63,'Native and introduced floral distributions overlapped by 95.5% in C. arvense and 93.8% in C. vulgare, despite only 8.4% and 10.9% annual climate overlap (Fig. 4). Between-range floral overlap fell within the native geographical holdout range and exceeded its median in both species. Between-range climate overlap was near the native median in C. arvense and lower in C. vulgare. Seasonal climate overlap was intermediate (50.4% and 49.6%). Floral overlap exceeded annual and seasonal climate overlap in all 124 supported introduced regions when compared at equal dimensionality (Appendix S2).')
setp(64,'Beyond the native climatic core, 99.98% and 98.58% of introduced floral volume fell within native floral space, representing 88.0% and 92.6% of native diversity, respectively (Table S2.1).')
setp(66,'The climatic resemblance among thistle taxa and the contrasting regional gradients in head orientation and chroma connect floral form to ecological function. The persistence of floral distributions across introductions provides a complementary test of the origin of these gradients.')
setp(68,'By preserving individual observations rather than replacing them with species means, photographic phenotyping captures the distribution of floral forms available to occupy different climates (Fig. 1).')
setp(69,'The association between climate and floral resemblance persisted across North America–Old World pairs, reducing the likelihood that proximity alone explains it. Repeated origins of similar morphologies in Cirsium (Ackerfield et al. 2020) make convergence a plausible explanation.')
setp(70,'Retention of ancestral variation during rapid radiation and ecological sorting may also contribute to overlap. Taxonomic sections and available regional molecular trees provide incomplete control of ancestry, so the association does not establish historical convergence.')
setp(73,'Opposing rainfall and radiation gradients are consistent with contrasting demands of protection and display. Down-facing flowers have been associated with wetter environments (Aizen 2003); experimentally holding nodding Cremanthodium campanulatum heads upright reduced achene set (Chen et al. 2013). Floral architecture and pollen properties also modify vulnerability to rain (Lawson & Rands 2019).')
setp(74,'Conversely, upward-facing Arabidopsis halleri flowers attracted more visits in sunshine, while downward movement protected flowers during rain (Shibata et al. 2025). In sunflower, orientation affected temperature, pollen presentation and reproductive success (Creux et al. 2021).')
setp(75,'Exposure can also impose thermal costs: summer-flowering Cardueae cool heads through evaporation (Herrera 2025). Together, these studies provide functional interpretations of the opposing gradients.')
setp(77,'Corollas were more vivid in climates with seasonal rainfall, where water availability during bud development may differ despite similar annual rainfall.')
setp(78,'Water stress altered anthocyanin accumulation in petals of Chaenomeles speciosa (Zhang et al. 2024) and roses (Ma et al. 2025). Water availability may also sort existing colour morphs: pigmented morphs of five polymorphic species performed relatively better under drought, and unpigmented morphs under ample water (Warren & Mackenzie 2001).')
setp(79,'Floral UV pigmentation has changed over decades (Koski et al. 2020), and both climate and insect diversity are associated with geographic variation in floral colour (Dalrymple et al. 2020). Visible chroma is not a direct measure of pigment concentration or pollinator perception.')
setp(81,'If regional gradients arose predominantly through strong, uniform developmental plasticity, unfamiliar climates should displace floral distributions. Yet introduced thistles retained much of their native floral repertoire, with differences comparable to native geographical variation (Fig. 4). This weighs against strong uniform plasticity alone and is consistent with differentiation accumulated over generations.')
setp(82,'Heterogeneous plasticity, selection on standing variation (Barrett & Schluter 2008) and multiple introduction histories (Dlugosch & Parker 2008) could coexist with such persistence.')
setp(83,'Common gardens revealed parallel latitudinal gradients in some traits of native and introduced C. arvense (Hodgins et al. 2020), whereas thermal optima and breadths of Mimulus guttatus remained similar after more than two centuries of introduction (Querns et al. 2022). Reciprocal common gardens with rainfall, light and watering treatments would separate inherited and developmental contributions to floral gradients.')
setp(87,'Thistles in similar climates shared more floral diversity, consistent with convergence. Opposing orientation gradients and seasonal chroma variation suggest distinct functions of floral protection, display and pigmentation. Across continents, floral persistence in unfamiliar climates argues against strong, uniform developmental plasticity alone and is consistent with longer-term differentiation.')
setp(145,'Figure 4. Floral distributions persist despite contrasting climates after introduction. Orange diamonds and labels show native–introduced overlap for three floral traits and five annual climate variables. Open circles show the corresponding comparisons between individual 20° native geographic holdouts and their remaining native observations (18 in C. arvense; 11 in C. vulgare); pale lines span the observed range and dark ticks indicate medians. All overlaps use a common scale; holdouts provide a descriptive benchmark, not a null test (Appendix S2).')
# Explicitly remove redundant paragraphs and one no-longer-cited reference.
for i in [25,26,27,28,29,30,32,36,39,47,49,50,55,84,85,93]:remove(p[i])
# Keep the classification and volume calculation specifics available in SI (transferred below).
for a in d.paragraphs:
    if 'Appendix S4' in a.text or 'Table S4.' in a.text:
        for r in a.runs:r.text=r.text.replace('Appendix S4','Appendix S3').replace('Table S4.','Table S3.')
# Replace only Fig4 drawing: preserve existing paragraph and width.
a=p[144]
for r in a.runs:
    if r._r.xpath('.//w:drawing'):
        for blip in r._r.xpath('.//a:blip'):
            rid=blip.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')
            if rid:d.part.drop_rel(rid)
        r._r.getparent().remove(r._r)
a.add_run().add_picture(str(here/'Fig4.png'),width=Inches(6.52))
d.save(here/'Cirsium_GEB_v37_Main.docx')
si=Document(src/'Cirsium_GEB_v36_Supporting.docx');sp=si.paragraphs
setp(27,sp[27].text.replace('reported in M','reported in the photographic phenotyping results'),paras=sp)
setp(31,sp[31].text+' The PCA-env climate core uses the historical 144,178 deduplicated records to define axes and grid; classification is against the background-corrected native 95% density core. Exterior and native floral densities use a lattice from −5 to +5 native SD at intervals of 0.2. Cells ranked by density are retained until 95% probability is enclosed; shared volume is divided by each range-specific volume in turn.',paras=sp)
setp(57,'Numerical integration of annual climate overlap',paras=sp)
setp(59,'Across three batches of 32,768 importance-sampling points, between-range annual climate overlap was 0.083–0.085 in C. arvense and 0.109–0.110 in C. vulgare. These ranges measure numerical integration variation with the observations fixed.',paras=sp)
setp(55,sp[55].text+' Full-range overlap across the three seasonal variables was 0.504 and 0.496, respectively.',paras=sp)
setp(79,sp[79].text+' Across all 29,161 pairs, 73.7% of the smaller 95% floral region was contained in the larger, on average; comparison of the high-density regions also yielded a positive adjusted coefficient (0.0300, deletion interval 0.0141–0.0460).',paras=sp)
setp(53,'Table S2.2. Percentage of native climatic variance retained by the first three PCs.',paras=sp)
# Remove retired R4 and transfer studies from submission supplement; v36 remains archive.
for i in list(range(35,50))+[58,60,61]+list(range(62,74)):remove(sp[i])
# Snapshot underlying tables before deleting.
tt=si.tables
for i in [2,3,5,6,7]:remove(tt[i])
for a in si.paragraphs:
    if 'Appendix S4' in a.text or 'Table S4.' in a.text:
        for r in a.runs:r.text=r.text.replace('Appendix S4','Appendix S3').replace('Table S4.','Table S3.')
si.save(here/'Cirsium_GEB_v37_Supporting.docx')
print('main through conclusion',old,'=>',sum(len(a.text.split()) for a in d.paragraphs[:next(i for i,a in enumerate(d.paragraphs) if a.text=='References')]))
