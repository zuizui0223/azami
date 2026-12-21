from pathlib import Path
import json, csv, hashlib, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, Patch
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm
from PIL import Image
from docx import Document
from docx.shared import Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from copy import deepcopy
from docx.oxml.ns import qn
out=Path(__file__).resolve().parent;src=out/'source'
repo=out.parents[2] if len(out.parents)>2 else out.parent
def source_path(name, archived_path):
 return (src/name) if (src/name).exists() else (repo/archived_path)
photo=source_path('photo_source.png','legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.png')
land_path=source_path('land.json','legacy/v3/reproducibility/figures/source/natural_earth_110m_land_outline.json')
cells=source_path('map_cells.csv','manuscripts/v5_two_part_20261126/v10_validation/figure1_cells_5deg.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'axes.titlesize':10,'figure.dpi':300,'savefig.dpi':300,'pdf.fonttype':42})
teal='#237A76'; navy='#284957'; purple='#78568B'; rust='#B66A3C'; gray='#DDE4E4'
def save(f,n):
 f.savefig(out/f'Fig{n}.png',facecolor='white',dpi=300);f.savefig(out/f'Fig{n}.pdf',facecolor='white');plt.close(f)
def tag(ax,s):
 ax.set_title(s,loc='left',fontweight='bold',fontsize=10,pad=7)
assert hashlib.sha256(photo.read_bytes()).hexdigest()=='834e10fb4c32e133988fbcbe6cb98c8ce7d5cedc9941593a31a58adc3b318855'
im=Image.open(photo).convert('RGB')
land=json.loads(land_path.read_text().replace('\n',''))['parts']
rows=list(csv.DictReader(cells.open()))
assert sum(int(r['records']) for r in rows if r['panel']=='a')==153738
assert sum(int(r['records']) for r in rows if r['panel']=='b')==144002
# Figure 1. Study coverage and real photographic method are connected directly to the R1 comparative result.
f=plt.figure(figsize=(7.5,7.9))
f.text(.06,.98,'A  From field photographs to continuous floral traits',fontsize=11,fontweight='bold',va='top')
crops=[(100,580,642,942),(129,1260,612,1950),(1693,1260,2176,1950),(2475,1260,2958,1950)]
titles=['Capitulum detection','Image angle','Corolla chroma','Projected outline']
values=['Detector box','0.7°','C* = 33.3','Ratio = 1.59']
for j,(crop,title,val) in enumerate(zip(crops,titles,values)):
 x=.06+j*.235
 a=f.add_axes([x,.765,.19,.155]);a.imshow(im.crop(crop));a.axis('off')
 f.text(x+.095,.935,title,ha='center',fontsize=9,fontweight='bold');f.text(x+.095,.748,val,ha='center',fontsize=9,color=navy)
 if j==1: a.annotate('',xy=(.06,.92),xytext=(.06,.50),xycoords='axes fraction',arrowprops=dict(arrowstyle='-|>',lw=1.2,color='white'))
 if j==0:f.text(x+.095,.727,'C. pannonicum',ha='center',fontsize=8,color=navy,fontstyle='italic')
for x in [.264]:
 f.text(x,.84,'→',ha='center',va='center',fontsize=15,color=teal)
f.text(.5,.70,'Eligible head measurements → observation-level medians → multivariate distributions',ha='center',fontsize=9.3,color=navy,fontweight='bold')
# maps: published coarse count cells, different explicitly labeled cohorts
norm=LogNorm(vmin=5,vmax=13285); cmap=plt.get_cmap('viridis')
for j,(pn,title,sub) in enumerate([('a','B  Native regional analysis','153,843 records · 63 taxa'),('b','C  Focal-species sampling','161,089 analysed · 2 species; map: 144,178 reference')]):
 x=.06+j*.465
 a=f.add_axes([x,.435,.445,.205]);a.set_xlim(-180,180);a.set_ylim(-60,85);a.set_aspect('equal');a.set_facecolor('#F7FAFA')
 for part in land:a.add_patch(Polygon(part,facecolor='#E4E8E5',edgecolor='#BCC6C1',lw=.25))
 patches=[];counts=[]
 for r in rows:
  if r['panel']!=pn:continue
  patches.append(Rectangle((-180+5*int(r['lon_bin']),-90+5*int(r['lat_bin'])),5,5));counts.append(int(r['records']))
 pc=PatchCollection(patches,cmap=cmap,norm=norm,linewidth=0);pc.set_array(np.array(counts));a.add_collection(pc)
 a.set_xticks([]);a.set_yticks([]);[sp.set_visible(False) for sp in a.spines.values()]
 f.text(x,.666,title,fontweight='bold',fontsize=10,va='top');f.text(x,.644,sub,fontsize=8.3,va='top')
cax=f.add_axes([.28,.426,.43,.009]);cb=f.colorbar(pc,cax=cax,orientation='horizontal',ticks=[5,50,500,5000]);cb.ax.set_xticklabels(['5','50','500','5,000']);cb.ax.tick_params(labelsize=7,length=2);cb.outline.set_visible(False)
f.text(.495,.39,'Records per 5° cell (cells with <5 omitted)',ha='center',fontsize=8)
# R1 large panel, descriptive and adjusted results separated
f.text(.06,.365,'D  Floral forms shared among 242 taxa',fontweight='bold',fontsize=11,va='top')
f.text(.06,.338,'157,822 native observations · 29,161 taxon pairs',color=navy,fontsize=9,va='top')
a=f.add_axes([.065,.145,.37,.15])
num=[38.29954574,73.68088894]; labels=['Mean shared density','Smaller HDR contained']
a.barh([1,0],num,color=[teal,navy],height=.46)
for y,v in zip([1,0],num):a.text(v+2,y,f'{v:.1f}%',va='center',fontweight='bold',fontsize=9)
a.set_xlim(0,100);a.set_yticks([1,0],labels,fontsize=8);a.tick_params(axis='y',length=0);a.set_xlabel('Pair-average (%)',fontsize=8);a.set_xticks([0,50,100])
a.spines['left'].set_visible(False)
# Move chart right to leave label room
a.set_position([.205,.145,.245,.14])
b=f.add_axes([.60,.145,.35,.14])
beta=[.037183781237295876];lo=[.019746297879887405];hi=[.054621264594704344]
b.axvline(0,color='#859393',ls='--',lw=.8)
for y,v,l,h in zip([0],beta,lo,hi):
 b.errorbar(v,y,xerr=[[v-l],[h-v]],fmt='o',color=teal,capsize=3.5,markersize=7,lw=2)
 b.text(v,.34,'β = 0.037',ha='center',color=teal,weight='bold',fontsize=9)
 b.text(v,-.35,'95% block-deletion interval',ha='center',fontsize=7.5,color=navy)
b.set_yticks([]);b.set_ylim(-.75,.75);b.set_xlim(-.01,.065);b.set_xticks([0,.02,.04,.06]);b.set_xlabel('Climate affinity → floral overlap (β)',fontsize=8);b.spines['left'].set_visible(False);b.tick_params(axis='y',length=0)
f.text(.035,.306,'Observed sharing',fontsize=9,weight='bold');f.text(.54,.306,'Adjusted climate–floral association',fontsize=9,weight='bold')
f.text(.06,.061,'70.5% of multivariate photographic variance occurs within taxa',fontsize=10.2,fontweight='bold',color=teal)
f.text(.06,.037,'Equal taxon weighting; resampling interval 66.6–74.2%. Variation and pairwise overlap are distinct quantities.',fontsize=7.9,color=navy)
save(f,1)
# R2: large, directionally interpretable plots instead of combining R1 and R2.
f,ax=plt.subplots(figsize=(7.5,3.8));f.subplots_adjust(left=.34,right=.96,bottom=.23,top=.88)
tag(ax,'Regional floral gradients across native ranges')
ys=np.array([2,1,0]);v=np.array([[.117,-.190,.206],[.183,-.045,.226]])
lo=np.array([[.005,-.343,.090],[.001,-.266,.063]]);hi=np.array([[.229,-.037,.322],[.365,.175,.389]])
ax.axvline(0,color='#809292',ls='--',lw=1)
ax.errorbar(v[0],ys,xerr=[v[0]-lo[0],hi[0]-v[0]],fmt='o',color=teal,capsize=3.5,markersize=7,lw=1.8)
for y,z in zip(ys,v[0]):
 ax.text(z,y+.17,f'{z:+.3f}',ha='center',fontsize=9,color=teal,weight='bold')
ax.set_yticks(ys,['Rainfall → head angle','Radiation → head angle','Rainfall seasonality → chroma'])
ax.set_ylim(-.55,2.55);ax.set_xlim(-.42,.44);ax.set_xlabel('Standardized partial coefficient')
ax.text(-.41,2.36,'More upward / less chromatic',fontsize=8,color='#536467');ax.text(.43,2.36,'More downward / more chromatic',fontsize=8,color='#536467',ha='right')
f.text(.65,.045,'Primary regional analysis: 1° cells · 63 taxa',ha='center',fontsize=8,color=navy);save(f,2)
# R3: directly compare two species in aligned panels; explicitly mark dimensionality.
f,axs=plt.subplots(2,2,figsize=(7.5,5.3),gridspec_kw={'height_ratios':[1.1,1]})
f.subplots_adjust(left=.25,right=.95,top=.91,bottom=.13,hspace=.70,wspace=.32)
for j,(sp,col,dens,cov) in enumerate([('C. arvense',teal,[.955,.504,.248,.084],[99.98,88.0]),('C. vulgare',rust,[.938,.496,.380,.109],[98.58,92.6])]):
 a=axs[0,j];tag(a,('A' if j==0 else 'B')+'  '+sp)
 y=np.arange(4)[::-1];a.hlines(y,0,dens,color=col,alpha=.4,lw=1.5);a.scatter(dens,y,color=col,s=35,zorder=3)
 for z,k in zip(dens,y):a.text(z,k+.18,f'{z:.3f}',ha='center',fontsize=8,color=col)
 a.set_xlim(-.035,1.05);a.set_ylim(-.35,3.5);a.set_xticks([0,.5,1]);a.set_yticks(y,['Floral traits (3D)','Seasonal climate (3D)','Annual climate (3 PCs)','Annual climate (5D)'] if j==0 else []);a.tick_params(axis='y',length=0);a.set_xlabel('Native–introduced density overlap')
 b=axs[1,j];tag(b,('C' if j==0 else 'D')+'  Floral-volume coverage')
 b.barh([1,0],cov,color=col,height=.49);b.barh([1,0],100-np.array(cov),left=cov,color=gray,height=.49)
 for z,k in zip(cov,[1,0]):b.text(z-2,k,f'{z:.2f}%' if z>98 else f'{z:.1f}%',va='center',ha='right',color='white',weight='bold',fontsize=9)
 b.set_xlim(0,100);b.set_xticks([0,50,100]);b.set_yticks([1,0],['Exterior forms\ncovered by native','Native forms\ncovered by exterior'] if j==0 else []);b.tick_params(axis='y',length=0);b.set_xlabel('Coverage (%)')
save(f,3)
# R4: direct change vs native baseline; parallel species with absolute frequency redistribution.
f,axs=plt.subplots(1,2,figsize=(7.5,3.1),gridspec_kw={'width_ratios':[1.1,1]});f.subplots_adjust(left=.15,right=.97,bottom=.28,top=.83,wspace=.46)
a=axs[0];tag(a,'A  Climate-volume change')
a.axvline(0,color='#859393',lw=1,ls='--')
for y,(col,z) in enumerate([(teal,[-14.3,-10.5]),(rust,[.9,8.7])]):
 a.plot(z,[y,y],color=col,lw=2);a.scatter(z[0],y,facecolors='white',edgecolors=col,s=42,zorder=3);a.scatter(z[1],y,c=col,s=42,zorder=3)
 for i,v in enumerate(z):a.text(v,y+(.18 if i==0 else -.18),f'{v:+.1f}%',ha='center',va='center',color=col,fontsize=8.5)
a.set_yticks([0,1],['C. arvense','C. vulgare']);a.set_ylim(1.5,-.5);a.set_xlim(-18,13);a.set_xlabel('Introduced vs native (%)')
a.scatter([],[],facecolors='white',edgecolors=navy,label='Whole species');a.scatter([],[],c=navy,label='Matched forms');a.legend(frameon=False,fontsize=8,ncol=2,loc='upper center',bbox_to_anchor=(.5,-.30))
b=axs[1];tag(b,'B  Where frequencies change')
for y,(col,z) in enumerate([(teal,83.8),(rust,89.2)]):
 b.barh(y,z,color=col,height=.46);b.barh(y,100-z,left=z,color=gray,height=.46);b.text(z-2,y,f'{z:.1f}%',ha='right',va='center',color='white',weight='bold')
b.set_yticks([0,1],['C. arvense','C. vulgare']);b.set_ylim(1.5,-.5);b.set_xlim(0,100);b.set_xlabel('Absolute density difference (%)');b.legend(handles=[Patch(facecolor=gray,label='Outside shared region')],frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.30));save(f,4)
# update submission manuscript without changing model results
base_dir=out.parent/'GEB_v26' if (out.parent/'GEB_v26').exists() else out.parent/'v26'
d=Document(base_dir/'Cirsium_GEB_v26_Main.docx')
p=list(d.paragraphs)
def replace(i,s):
 p[i].clear();p[i].add_run(s)
# insert source-based descriptive result and retain the original adopted model interpretation
replace(61,'Across the 29,161 taxon pairs, floral densities shared an average of 38.3% of their probability mass and, on average, 73.7% of the smaller 95% floral region was contained in the larger (Fig. 1D). For each 0.1 increase in climate affinity, floral overlap increased by 0.52 percentage points after accounting for geographic distance, sampling and taxonomic section (Fig. 1D, Table S3). The association persisted without outline; sensitivity estimates are reported in Table S3.')
replace(64,p[64].text.replace('Fig. 1)', 'Fig. 1D)'))
replace(67,p[67].text.replace('Fig. 2B','Fig. 2'))
replace(71,p[71].text.replace('Fig. 3A','Fig. 3A,B'))
replace(72,p[72].text.replace('Fig. 3B','Fig. 3C,D'))
# add figure reference in methods and explicitly distinguish mapped cohorts
for i,x in enumerate(p[:60]):
 if 'YOLO' in x.text and 'angle' in x.text:
  x.add_run(' Figure 1A illustrates archived detector and measurement outputs.');break
for i,x in enumerate(p[:60]):
 if '157,822' in x.text and '242' in x.text and i>12:
  x.add_run(' Figure 1B,C shows the geographic sampling of the regional native analysis and a separate deduplicated focal-species coverage reference.');break
caps=[
'Figure 1. Photographic phenotyping and intertaxon resemblance. (A) Archived detector box and continuous outputs for a photographed C. pannonicum head (image-referenced angle, photographic chroma and projected outline ratio). The image-top arrow is a reference direction, not a gravity axis. Example membership in the current cohort is not asserted. Photo © Bobo-X, CC BY 4.0 (https://www.inaturalist.org/photos/532420148; https://creativecommons.org/licenses/by/4.0/), cropped and annotated. (B) Native 1° regional cohort, 153,843 records; 153,738 displayed. (C) Archived focal-species coverage after observer–cell deduplication and before complete-trait filtering, 144,178 records; 144,002 displayed; this is not the current R3/R4 analytical denominator. Overlapping cohorts; 5° counts ≥5 only; Natural Earth land. (D) Across all 29,161 taxon pairs, mean density overlap and mean fraction of the smaller 95% highest-density region (HDR) contained in the larger region; descriptive, not independent pairs. The adjusted among-taxon coefficient for the primary model is shown with its block-deletion interval (sensitivities in Table S3). Within-taxon variance is a separate partition.',
'Figure 2. Exploratory regional gradients in native thistles. Standardized partial coefficients and conditional pointwise 95% intervals for the primary 1° analysis, accounting for four other annual climatic variables. Positive angle coefficients indicate more downward image-referenced heads; positive chroma coefficients indicate greater photographic chroma. The three illustrated gradients are exploratory (none passed Holm correction across 30 tests); 5° estimates are given in Table S4.',
'Figure 3. Floral distributions persist across contrasting climates. (A,B) Native–introduced density overlap for each species; the three-dimensional annual comparison and five-variable sensitivity are distinguished. (C,D) Bidirectional coverage of the native 95% floral region and that of introduced observations outside the native climatic core (exterior).',
'Figure 4. Climatic breadth and redistribution of familiar heads. (A) Percentage change in five-dimensional 95% climate volume (100 × [introduced/native ratio − 1]) after full-range availability matching, for the species and at matched floral combinations. Table 1 includes alternative backgrounds. (B) Fraction of the integrated absolute density difference within the intersection of the two 95% floral regions, not total floral mass.'
]
for i,idx in enumerate([160,163,166,169]):
 p[idx].clear();p[idx].alignment=WD_ALIGN_PARAGRAPH.CENTER
 p[idx].add_run().add_picture(str(out/f'Fig{i+1}.png'),width=Inches(6.15 if i==0 else 6.25))
 replace(idx+1,caps[i]);p[idx-1].paragraph_format.page_break_before=True
for rid,rel in list(d.part.rels.items()):
 if rel.reltype.endswith('/image') and not d.part.element.xpath(f'.//*[@r:embed="{rid}"]'):d.part.drop_rel(rid)
d.save(out/'Cirsium_GEB_v27_Main.docx')
