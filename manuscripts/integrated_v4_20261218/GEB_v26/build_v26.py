from pathlib import Path
import re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from docx import Document
from docx.shared import Inches, Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph
from docx.oxml import OxmlElement
from copy import deepcopy
out=Path(__file__).parent
src=Path(sys.argv[1]) if len(sys.argv)>1 else out.parent/'Cirsium_integrated_v25.docx'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':10,'axes.titlesize':11,'figure.dpi':300,'savefig.dpi':300})
teal='#217A78'; orange='#BD642E'; navy='#233C52'; gray='#DCE4E7'; purple='#78568B'
def save(f,n):
 f.savefig(out/f'Fig{n}.png',bbox_inches='tight',pad_inches=.12,facecolor='white');plt.close(f)
def panel(ax,s):ax.set_title(s,loc='left',fontweight='bold',pad=10)
f,a=plt.subplots(figsize=(6.6,3.3))
labs=['All three traits','Head angle','Corolla chroma','Projected outline','Angle + chroma']
v=np.array([70.5,73.4,57.6,80.4,65.5]); y=np.arange(len(v))
a.barh(y,v,color=teal,height=.58,label='Within taxa');a.barh(y,100-v,left=v,color=gray,height=.58,label='Among taxa')
for i,z in enumerate(v):a.text(z-2,i,f'{z:.1f}%',ha='right',va='center',color='white',fontweight='bold')
a.errorbar([70.5,65.5],[0,4],xerr=[[3.9,4.0],[3.7,4.0]],fmt='none',ecolor=navy,capsize=3,lw=1.4)
a.set_yticks(y,labs);a.invert_yaxis();a.set_xlim(0,100);a.set_xlabel('Share of observed standardized variance (%)');a.legend(loc='upper center',bbox_to_anchor=(.5,1.20),ncol=2,frameon=False);save(f,1)
f,axs=plt.subplots(1,2,figsize=(7.5,3.9),gridspec_kw={'width_ratios':[1.05,1.25]})
a=axs[0];panel(a,'A   Distributional resemblance')
v=np.array([.0372,.0440,.0341,.0225]); lo=np.array([.0197,.0228,-.0072,-.0727]);hi=np.array([.0546,.0653,.0754,.1178]);y=np.arange(4)
a.axvline(0,color='#79858B',lw=.9,ls='--');a.errorbar(v,y,xerr=[v-lo,hi-v],fmt='o',color=teal,capsize=3)
a.set_yticks(y,['242 taxa','Without outline','Well-sampled taxa','Within 78 taxa']);a.invert_yaxis();a.set_xlim(-.09,.13);a.set_xlabel('Standardized coefficient')
a=axs[1];panel(a,'B   Regional trait gradients')
v=np.array([[.117,-.190,.206],[.183,-.045,.226]]);lo=np.array([[.005,-.343,.090],[.001,-.266,.063]]);hi=np.array([[.229,-.037,.322],[.365,.175,.389]])
a.axvline(0,color='#79858B',lw=.9,ls='--')
for j,c in enumerate([teal,orange]):
 a.errorbar(v[j],np.arange(3)+(-.13 if j==0 else .13),xerr=[v[j]-lo[j],hi[j]-v[j]],fmt='o' if j==0 else 's',color=c,capsize=3,label=['1° cells','5° cells'][j])
a.set_yticks(range(3),['Angle × rain','Angle × radiation','Chroma × rain\nseasonality']);a.invert_yaxis();a.set_xlim(-.4,.44);a.set_xlabel('Standardized partial coefficient');a.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.23),ncol=2,fontsize=8);f.subplots_adjust(wspace=.80);save(f,2)
f,axs=plt.subplots(1,2,figsize=(7.5,3.6),gridspec_kw={'width_ratios':[1.22,1]})
a=axs[0];panel(a,'A   Density overlap')
labels=['Flowers (3D)','Seasonal climate (3D)','Annual climate (3 PCs)','Annual climate (5D)'];y=np.arange(4)
for j,(c,v) in enumerate([(teal,[.955,.504,.248,.084]),(orange,[.938,.496,.380,.109])]):
 a.barh(y+(-.16 if j==0 else .16),v,height=.28,color=c,label=['C. arvense','C. vulgare'][j])
a.set_yticks(y,labels);a.invert_yaxis();a.set_xlim(0,1.02);a.set_xlabel('Overlap (0–1)');a.legend(frameon=False,fontsize=8,loc='lower right')
a=axs[1];panel(a,'B   Floral volume coverage')
for j,(c,v) in enumerate([(teal,[99.98,88.0]),(orange,[98.58,92.6])]):
 yy=np.arange(2)+(-.16 if j==0 else .16);a.barh(yy,v,height=.28,color=c)
 for z,k in zip(v,yy):a.text(z-1.5,k,f'{z:.2f}%' if z>98 else f'{z:.1f}%',ha='right',va='center',color='white',fontsize=8,fontweight='bold')
a.set_yticks([0,1],['Exterior covered\nby native','Native covered\nby exterior']);a.invert_yaxis();a.set_xlim(0,100);a.set_xlabel('Coverage (%)');f.subplots_adjust(wspace=.86);save(f,3)
f,axs=plt.subplots(1,2,figsize=(7.2,3.0),gridspec_kw={'width_ratios':[1.15,1]})
a=axs[0];panel(a,'A   Climate volume ratios')
a.axvline(1,color='#79858B',ls='--',lw=1)
for y,(c,xs) in enumerate([(teal,[.857,.895]),(orange,[1.009,1.087])]):
 a.plot(xs,[y,y],color=c,lw=2);a.scatter(xs[0],y,s=42,facecolor='white',edgecolor=c,zorder=3);a.scatter(xs[1],y,s=42,color=c,zorder=3)
 for j,x in enumerate(xs):a.text(x,y+(.16 if j==0 else -.16),f'{x:.3f}',ha='center',va='center',fontsize=8)
a.set_yticks([0,1],['C. arvense','C. vulgare']);a.set_ylim(1.55,-.55);a.set_xlim(.81,1.135);a.set_xlabel('Introduced / native (full range)');a.scatter([],[],facecolor='white',edgecolor=navy,label='Whole species');a.scatter([],[],color=navy,label='Matched flowers');a.legend(frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.23),ncol=2)
a=axs[1];panel(a,'B   Where frequencies differ')
v=np.array([83.8,89.2]);a.barh([0,1],v,color=[teal,orange],height=.44);a.barh([0,1],100-v,left=v,color=gray,height=.44)
for i,z in enumerate(v):a.text(z-2,i,f'{z:.1f}%',ha='right',va='center',color='white',fontweight='bold')
a.set_yticks([0,1],['C. arvense','C. vulgare']);a.set_ylim(1.55,-.55);a.set_xlim(0,100);a.set_xlabel('Absolute density difference (%)');from matplotlib.patches import Patch
a.legend(handles=[Patch(facecolor=gray,label='Outside shared 95% region')],frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.23));f.subplots_adjust(wspace=.70);save(f,4)
d=Document(src);p=list(d.paragraphs);t=list(d.tables)
def remove(el):
 if el.getparent() is not None:el.getparent().remove(el)
def setp(i,s):
 x=p[i]; old=x.runs[0] if x.runs else None; prop=deepcopy(old._r.rPr) if old is not None and old._r.rPr is not None else None
 for el in list(x._p):
  if el.tag!=qn('w:pPr'):x._p.remove(el)
 for j,seg in enumerate(re.split(r'\*([^*]+)\*',s)):
  if not seg:continue
  r=x.add_run(seg)
  if prop is not None:r._r.insert(0,deepcopy(prop))
  if j%2:r.italic=True
def sub(i,old,new):
 for r in p[i].runs:r.text=r.text.replace(old,new)
def head(i,s,level=2):
 setp(i,s);p[i].style=f'Heading {level}'
def ins(before,s,style='Normal'):
 return p[before].insert_paragraph_before(s,style)
for x in p:
 if x.style.name.startswith('Heading'):x.paragraph_format.page_break_before=False
# structured abstract
absrows=[
('Aim','To test whether thistles in similar climates share flower-head forms across evolutionary timescales, and whether introductions into unfamiliar climates displace floral distributions or retain existing diversity.'),
('Location','Global native and introduced ranges.'),
('Time period','Photographic records archived in July 2026; climatic normals.'),
('Major taxa studied','242 Cirsium taxa, including the widespread introduced species C. arvense and C. vulgare.'),
('Methods','We quantified head angle, corolla chroma and projected outline from 157,822 native observations and compared jointly distributed traits across and within taxa. We compared floral and climatic distributions across ranges in 161,089 observations of the two focal species and estimated climate volume at matched floral combinations.'),
('Results','Within-taxon variation accounted for 70.5% of observed multivariate trait variance. Taxa in similar climates shared slightly more floral variation. Exploratory regional gradients linked wetter climates to more downward-facing heads, higher radiation to more upward-facing heads, and rainfall seasonality to higher chroma. Floral overlap between ranges greatly exceeded annual climate overlap (0.955 versus 0.084 in C. arvense; 0.938 versus 0.109 in C. vulgare). Flowers beyond the native climatic core covered 88.0% and 92.6% of native floral volume, respectively. After matching climate availability, similar flowers occupied 10.5% less climate space in introduced C. arvense and 8.7% more in introduced C. vulgare, whose species-wide climate volume increased by only 0.9%.'),
('Main conclusions','Large-scale photographs reveal floral diversity hidden by taxon averages. The modest climate–form resemblance across taxa is consistent with convergence, whereas introductions reveal persistence of existing floral diversity across unfamiliar climates. This contrast limits the explanatory power of a strong, uniform developmental response and is consistent with regional differentiation over generations.')]
for k,v in absrows:
 x=ins(4,'');x.add_run(k+': ').bold=True
 for bit in re.split(r'(Cirsium|C\. arvense|C\. vulgare)',v):
  r=x.add_run(bit);r.italic=bit in ('Cirsium','C. arvense','C. vulgare')
remove(p[3]._p)
ins(4,'Keywords: Cirsium, climatic niche, convergence, floral traits, intraspecific trait variation, invasion, phenotypic plasticity, trait distributions')
head(4,'Introduction',1)
for i in [8,11,13,16]:remove(p[i]._p)
setp(7,'A species mean hides how many forms might occupy a new climate. Two taxa can share a mean angle even if one has mostly horizontal heads and the other includes both upright and nodding heads. Retaining intraspecific variation changes how functional diversity is understood (Messier et al. 2010, Violle et al. 2012, Siefert et al. 2015, Carmona et al. 2016, 2019). Photographs now make it possible to quantify individual floral variation across large areas (McKenzie et al. 2026) and to link floral colour to continental-scale phenological patterns (McKenzie et al. 2025). We use continuous photographic traits to compare entire multivariate distributions, rather than assign a single phenotype to a species.')
# new cite on niche novelty
sub(15,'A gap remains between these approaches.','Intraspecific trait variation has also been related to invasion-associated niche dynamics across alien plants (Cao Pinna et al. 2025). A gap remains between these approaches.')
head(18,'Methods',1)
for i in [30,40,49]:remove(p[i]._p)
head(59,'Results',1)
for i in [66,70,72,74,80,81]:remove(p[i]._p)
sub(61,'Table 1, Fig. 1A','Fig. 2A, Table S3')
sub(64,'(taxon-resampling interval 66.6–74.2%)','(taxon-resampling interval 66.6–74.2%; Fig. 1)')
sub(68,'Fig. 1B','Fig. 2B, Table S4')
sub(76,'Fig. 2','Fig. 3A')
sub(79,'Fig. 3A','Fig. 3B')
sub(83,'Table 3','Table 1')
sub(84,'Fig. 3B','Fig. 4A, Table 1')
sub(87,'Fig. 4','Fig. 4B')
for i in [69,77,78]:remove(p[i]._p)
# simplify discussion and combine repeated paragraphs; preserve references and evidence
head(88,'Discussion',1)
head(90,'Variation within species connects the two timescales')
setp(91,'Photographic measurements across localities revealed variation that species averages remove by construction. The within-taxon component predominated even without projected outline, and climatic resemblance remained associated with floral overlap. The fraction includes variation among plants, sites and photographs. Our comparison of whole trait distributions complements approaches linking traits to niche shifts, because identical species means can conceal very different repertoires of forms.')
for i in [92,94,95,97]:pass
for i in [93,96]:remove(p[i]._p)
head(98,'Protection and display')
remove(p[99]._p);remove(p[100]._p)
setp(101,'The opposing rainfall and radiation gradients suggest a balance between protection and display. Down-facing flowers have been associated with wetter environments (Aizen 2003). In *Cremanthodium campanulatum*, experimentally holding nodding heads upright reduced achene set, and pollen was vulnerable to water and UV-B (Chen et al. 2013). Protection may therefore matter even without a visitation advantage; floral architecture and pollen properties also modify vulnerability to rain (Lawson & Rands 2019).')
setp(102,'The radiation gradient points to the other side of this balance. In *Arabidopsis halleri*, upward-facing flowers attracted more visits in sunshine, while downward movement protected flowers during rain (Shibata et al. 2025). In sunflower, orientation affected floral temperature, pollen presentation, visits and reproductive success (Creux et al. 2021). Both experiments illustrate how orientation may mediate floral function.')
setp(103,'Exposure can also impose thermal costs: summer-flowering Cardueae can cool their heads through evaporation (Herrera 2025). Together these studies suggest plausible mechanisms for the exploratory orientation gradients, although their geographical sensitivity and uncertainty preclude a direct test of a fitness trade-off.')
remove(p[104]._p)
head(105,'Colour in seasonal climates')
remove(p[106]._p);remove(p[110]._p);remove(p[111]._p)
head(113,'Niche expansion and the persistence of floral diversity')
remove(p[114]._p);remove(p[116]._p)
setp(118,'Availability-adjusted comparisons describe shared climatic support (11–14% of native and 20–26% of introduced probability mass before renormalization), not the causal effect of climate availability.')
setp(119,'For *C. arvense*, the unadjusted matched-flower ratio was 0.969 with three annual PCs and 1.284 with five variables, reflecting sensitivity to climate representation. Both comparisons nevertheless showed much greater overlap in flowers than in climate.')
head(120,'Evolution and plasticity across timescales')
remove(p[121]._p);remove(p[125]._p)
setp(126,'Trait extraction targeted measurable visible heads rather than complete counts. We combined image-level quality filters, reflected-image agreement and observation-level medians to limit measurement artefacts (Supplement S0).')
setp(127,'Chroma was more repeatable than angle or outline across photographs. In *C. vulgare*, within- and between-observer contributions to chroma variance differed in sign, and simultaneous matching of geography and climate lacked common support under the tested limits; spatial sampling and observer composition therefore remain relevant.')
remove(p[128]._p);remove(p[129]._p);remove(p[133]._p);remove(p[134]._p)
setp(136,'Thistles in similar climates showed a modest resemblance consistent with convergence. Rainfall and sunlight suggest opposing demands on head orientation, while rainfall seasonality points to conditions during pigment development. Most observed variation occurred within taxa, and flowers beyond the native climatic core represented about nine-tenths of native floral volume. The two introduced species differed in how much climate space familiar forms occupied. These findings suggest that within-species diversity can accompany the colonization of unfamiliar climates without wholesale displacement of floral form. The extensive overlap limits the explanatory power of a strong, uniform developmental response and is consistent with regional differentiation accumulated over generations, without excluding local plasticity.')
head(137,'References',1)
for i in [149,160,173]:remove(p[i]._p)
# add verified references, following existing abbreviated reference convention
for before,s in [(148,'Cao Pinna et al. (2025)  Niche dynamics of alien plant species in Mediterranean Europe. Global Change Biology 31, e70379. doi.org/10.1111/gcb.70379'),(166,'McKenzie, Berardi & Hopkins (2025)  Delayed flowering phenology of red-flowering plants in response to hummingbird migration. Current Biology 35, 2175–2182.e3. doi.org/10.1016/j.cub.2025.03.035'),(166,'McKenzie, Church & Hopkins (2026)  High-throughput iNaturalist image analysis reveals flower color divergence in Monarda fistulosa. The American Naturalist 208, 101–109. doi.org/10.1086/739413')]:
 z=ins(before,s);z.paragraph_format.space_after=Pt(6)
# Move numerical coefficient tables to supplement
for a,b in [(0,'Table S3. Distribution comparisons'),(1,'Table S4. Regional gradients'),(2,'Table 1. Climate volume ratio')]:
 c=t[a].cell(0,0)
 for r in c.paragraphs[0].runs:r.text=re.sub(r'Table [123]\.',b.split('.')[0]+'.',r.text)
z=d.add_paragraph('Tables S3–S4. Coefficients for the native-range analyses',style='Heading 2')
for i in [0,1]:
 d._body._body.sectPr.addprevious(t[i]._tbl)
for i in [0,1]:
 for row in t[i].rows:
  for cell in row.cells:
   for para in cell.paragraphs:para.paragraph_format.keep_with_next=(row != t[i].rows[-1])
# old figure pages replaced, new ones together in main
for i in range(182,191):remove(p[i]._p)
caps=[
'Figure 1. Observed variance partition across 242 native taxa, based on equal taxon weights. Bars show the within- and among-taxon components; whiskers show taxon-resampling intervals for the combined traits. The two-trait analysis omits the projected outline.',
'Figure 2. Climate and floral distributions in the native range. (A) Standardized coefficients for floral overlap against climate affinity, with block-deletion intervals. Well-sampled taxa had ≥40 observations. (B) Standardized partial coefficients with conditional pointwise 95% intervals; each model accounts for four other climatic predictors. The regional gradients are exploratory (none of the 30 tests passed Holm correction).',
'Figure 3. Floral distributions persist across contrasting climates. (A) Native–introduced density overlap, with a three-dimensional comparison and a five-variable annual sensitivity comparison. (B) Bidirectional coverage of 95% floral volume in the native range and in introduced sites outside the native climatic core (exterior).',
'Figure 4. Climatic breadth and redistribution of familiar flower heads. (A) Ratios of introduced to native five-dimensional 95% climate volume, adjusted for full-range climatic availability; whole species and mean at matched floral combinations. The dashed line denotes no change. Table 1 gives alternative backgrounds. (B) Fraction of the absolute floral density difference within the intersection of the two 95% floral regions; the denominator is the integrated absolute density difference, not total floral mass.']
ins(191,'Data and Code Availability Statement','Heading 2')
ins(191,'Analysis code and supporting evidence are maintained in the Azami repository (https://github.com/zuizui0223/azami). [Before submission, authors must confirm the permanent archive identifier, access to the derived observation-level data and code snapshot, and any restrictions on associated photographs.]')
for i,c in enumerate(caps,1):
 h=ins(191,f'Figure {i}','Heading 2');h.paragraph_format.page_break_before=(i!=1)
 z=ins(191,'');z.alignment=WD_ALIGN_PARAGRAPH.CENTER;z.add_run().add_picture(str(out/f'Fig{i}.png'),width=Inches(6.25))
 z=ins(191,c);z.paragraph_format.keep_with_next=False
# clean header and avoid legacy page breaks in heading styles; retain intentional figure pages
for s in d.sections:
 s.header.paragraphs[0].text='CIRSIUM / FLORAL BIOGEOGRAPHY'
# split
d.save(out/'Cirsium_integrated_v26.docx')
def split(main):
 x=Document(out/'Cirsium_integrated_v26.docx')
 marker=next(z for z in x.paragraphs if z.text.startswith('Supplement S0'))
 nodes=list(x._body._body);idx=nodes.index(marker._p)
 for el in (nodes[idx:] if main else nodes[:idx]):
  if el.tag!=qn('w:sectPr'):remove(el)
 if main:
  for sect in x.sections:
   ln=OxmlElement('w:lnNumType');ln.set(qn('w:countBy'),'1');ln.set(qn('w:restart'),'continuous');ln.set(qn('w:distance'),'150');sect._sectPr.insert_element_before(ln,'w:pgNumType','w:cols','w:formProt','w:vAlign')
 if not main:
  x.paragraphs[0].insert_paragraph_before('Supporting Information',style='Heading 1')
  x.paragraphs[1].insert_paragraph_before('Flower-head diversity in thistles from large-scale photographs: across species and after introduction')
 for id,rel in list(x.part.rels.items()):
  if rel.reltype.endswith('/image') and not x.part.element.xpath(f'.//*[@r:embed="{id}"]'):
   x.part.drop_rel(id)
 x.save(out/('Cirsium_GEB_v26_Main.docx' if main else 'Cirsium_GEB_v26_Supporting.docx'))
split(True);split(False)
c=Document();s=c.sections[0];s.top_margin=Inches(1);s.bottom_margin=Inches(1)
c.styles['Normal'].font.name='Times New Roman';c.styles['Normal'].font.size=Pt(12)
c.add_paragraph('Dear Editors of Global Ecology and Biogeography,')
c.add_paragraph('We would like to submit “Flower-head diversity in thistles from large-scale photographs: across species and after introduction” as a Research Article. Our study asks whether climatic gradients in flower-head form across a plant radiation predict the changes expected when species enter unfamiliar climates over centuries. By quantifying continuous traits from 157,822 native observations of 242 thistle taxa, we show that most observed floral variation is found within taxa, a component that species-level trait averages obscure. Introductions provide a natural contrast: across 161,089 observations of two species, floral distributions remain highly overlapping despite substantially different climatic occupancy, and familiar forms differ in climatic breadth between species. Our findings connect functional biogeography, intraspecific trait variation and invasion ecology by showing why a climatic niche shift need not imply a corresponding shift in the repertoire of phenotypes. We believe this distributional perspective, enabled by large-scale photographic measurements, will interest the broad readership of Global Ecology and Biogeography.')
c.add_paragraph('Sincerely,\nThe authors')
c.save(out/'Cirsium_GEB_v26_Cover_letter.docx')
print('abstract',sum(len(v.split()) for _,v in absrows))
m=Document(out/'Cirsium_GEB_v26_Main.docx');txt=[z.text for z in m.paragraphs];a=txt.index('Introduction');b=txt.index('References')
print('body words',len(' '.join(txt[a:b]).split()), 'main tables',len(m.tables),'figs',len(m.inline_shapes),'SI tables',len(Document(out/'Cirsium_GEB_v26_Supporting.docx').tables))
