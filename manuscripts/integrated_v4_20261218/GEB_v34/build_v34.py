from pathlib import Path
from copy import deepcopy
import re,shutil,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.collections import PatchCollection
from matplotlib.patches import Polygon,Rectangle,Patch
from PIL import Image
import fitz
from docx import Document
from docx.shared import Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH
root=Path(__file__).resolve().parent
def loc(n):
    p=root.parent/f'v{n}'
    return p if p.exists() else root.parent/f'GEB_v{n}'
prior=loc(33);prior=prior/'output' if (prior/'output').exists() else prior
src=loc(29)/'inputs';out=root/'output';out.mkdir(exist_ok=True)
N=pd.read_csv(root/'inputs/nested_variance.csv')
rr=N[N.subset=='repeat_only'].set_index('trait').loc[['angle','chroma','outline']]
ref=json.loads((root/'inputs/reference_summary.json').read_text());ang,col=ref
navy='#284957';purple='#78568B';grey='#9CA6A8';teal='#237A76'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'axes.titlesize':10,'pdf.fonttype':42,'savefig.dpi':300})
def save(f,n):
    f.savefig(out/f'Fig{n}.pdf',facecolor='white')
    f.savefig(out/f'Fig{n}.png',facecolor='white',dpi=300);plt.close(f)
# Figure 1: illustrate measured constructs, map exact cohort, show nested components and external checks.
f=plt.figure(figsize=(168/25.4,7.25))
f.text(.055,.965,'(a) Continuous traits from public photographs',weight='bold',fontsize=10)
im=Image.open(src/'photo_source.png').convert('RGB')
crops=[(270,625,595,895),(129,1260,612,1950),(1693,1260,2176,1950),(2475,1260,2958,1950)]
names=['Detect head','Head angle','Colour (chroma)','Outline ratio']
vals=['Detector box','0.7°','C* = 33.3','Ratio = 1.59']
for j,(crop,n,v) in enumerate(zip(crops,names,vals)):
    x=.055+j*.235;a=f.add_axes([x,.735,.195,.175]);a.imshow(im.crop(crop));a.axis('off')
    if j in [1,2,3]:a.add_patch(Rectangle((0,.90),.105,.10,transform=a.transAxes,facecolor='white',edgecolor='none',zorder=4))
    if j==1:a.annotate('',xy=(.06,.92),xytext=(.06,.50),xycoords='axes fraction',arrowprops=dict(arrowstyle='-|>',lw=1.5,color='white'),zorder=5)
    f.text(x+.0975,.925,n,ha='center',weight='bold',fontsize=9);f.text(x+.0975,.71,v,ha='center',fontsize=9,color=navy)
f.text(.153,.685,'C. pannonicum',ha='center',style='italic',fontsize=8.5)
f.text(.5,.65,'Head measurements → observation medians → trait distributions',ha='center',weight='bold',color=navy,fontsize=9)
# Native map
land=json.loads((src/'land.json').read_text())['parts'];m=pd.read_csv(root/'inputs/native_map.csv')
cos30=np.cos(np.deg2rad(30))
def proj(xy):
    xy=np.asarray(xy,float);return np.column_stack((xy[:,0]*cos30,np.rad2deg(np.sin(np.deg2rad(xy[:,1])))/cos30))
f.text(.055,.612,'(b) Native sampling',weight='bold',fontsize=10)
f.text(.055,.587,'242 taxa · 157,822 observations',fontsize=9,color=navy,weight='bold')
a=f.add_axes([.055,.385,.45,.19]);lim=180*cos30;ylim=np.rad2deg(1)/cos30
a.set(xlim=(-lim,lim),ylim=(-ylim,ylim));a.set_aspect('equal');a.set_facecolor('#F7FAFA')
for pt in land:a.add_patch(Polygon(proj(pt),facecolor='#E8EBEB',edgecolor='#C4C8C9',lw=.25))
polys=[]
for r in m.itertuples():
    lon=-180+5*r.lon_bin;lat=-90+5*r.lat_bin
    polys.append(Polygon(proj([[lon,lat],[lon+5,lat],[lon+5,lat+5],[lon,lat+5]])))
pc=PatchCollection(polys,cmap=LinearSegmentedColormap.from_list('', ['#DEE6E7',navy]),norm=LogNorm(5,max(5000,m.records.max())),linewidth=0);pc.set_array(m.records.to_numpy());a.add_collection(pc)
a.set_xticks(np.array([-120,0,120])*cos30,['120°W','0°','120°E'],fontsize=8)
a.set_yticks(proj([[0,-60],[0,0],[0,60]])[:,1],['60°S','0°','60°N'],fontsize=8);a.tick_params(length=1,pad=1);a.grid(alpha=.3,lw=.3)
for sp in a.spines.values():sp.set_visible(False)
cb=f.colorbar(pc,cax=f.add_axes([.105,.353,.35,.012]),orientation='horizontal',ticks=[5,50,500,5000]);cb.set_ticklabels(['5','50','500','5k']);cb.ax.tick_params(labelsize=8,length=1,pad=1);cb.set_label('Observations per 5° cell',labelpad=2,fontsize=8.5)
# Variance bars
f.text(.545,.612,'(c) Repeated-photo variance',weight='bold',fontsize=10)
a=f.add_axes([.65,.425,.31,.142]);y=np.arange(3);left=np.zeros(3)
components=['between_taxa','between_obs_within_taxon','within_obs_between_photos']
colors=[navy,'#68A4A2','#D3D8D9'];labels=['Taxa','Observations within taxon','Photos within observation']
for field,c,l in zip(components,colors,labels):
    v=rr[field].to_numpy()*100;a.barh(y,v,left=left,color=c,height=.68,label=l)
    for j,x in enumerate(v):
        if x>=13:a.text(left[j]+x/2,j,f'{x:.0f}%',ha='center',va='center',fontsize=8,color='white' if field=='between_taxa' else '#14252B',weight='bold')
    left+=v
a.set(yticks=y,yticklabels=['Angle','Chroma','Outline'],xlim=(0,100),xticks=[0,50,100],xticklabels=['0','50','100%'],ylim=(2.5,-.5));a.tick_params(axis='y',length=0,pad=4)
a.legend(loc='upper left',bbox_to_anchor=(-.31,-.26),frameon=False,fontsize=8,ncol=1,handlelength=1.1,labelspacing=.32)
# external reference median points (all eligible, exact source names).
for j,(name,key,labels,ttl,axislabel,limx) in enumerate([('orientation_reference','literature_state',['upright','nodding'],'(d) Botanical head orientation','Median angle (°)',(0,180)),('colour_reference','state',['pale','pigmented'],'(e) Botanical corolla colour','Median chroma (C*)',(0,60))]):
    dat=pd.read_csv(root/'inputs'/f'{name}_taxa.csv');dat=dat[dat.eligible]
    x=.145+j*.48;a=f.add_axes([x,.08,.34,.185])
    for i,lab in enumerate(labels):
        v=dat[dat[key]==lab]['median'].to_numpy();y0=np.linspace(-.17,.17,len(v))+i
        a.scatter(v,y0,s=25,facecolor='white',edgecolor=navy if i==0 else purple,lw=1.1,zorder=3)
        a.plot([np.median(v),np.median(v)],[i-.30,i+.30],color=navy if i==0 else purple,lw=2,zorder=4)
    a.set(yticks=[0,1],yticklabels=['Upright','Nodding'] if j==0 else ['Pale','Pigmented'],ylim=(1.5,-.5),xlim=limx,xlabel=axislabel)
    a.grid(axis='x',alpha=.2);a.tick_params(axis='y',length=0)
    a.set_title(ttl,loc='left',weight='bold',fontsize=10,pad=9)

save(f,1)
# Figure 2: exact pair density and cross-continent replication.
b=pd.read_csv(src/'r1_all_pair_bins.csv');assert b.n.sum()==29161
f=plt.figure(figsize=(168/25.4,4.85))
a=f.add_axes([.17,.46,.69,.46])
with fitz.open(src/'r1_all_pairs.pdf') as original:
    ds=[d for d in original[0].get_drawings() if d['type']=='fs' and len(d['items'])==6 and all(i[0]=='l' for i in d['items']) and d['fill'] and max(d['fill'])-min(d['fill'])<.003]
    assert len(ds)==1077
    from io import BytesIO
    bar_img=Image.open(BytesIO(original.extract_image(original[0].get_images()[0][0])['image'])).convert('RGB')
    original_cmap=ListedColormap(np.asarray(bar_img)[::-1,bar_img.width//2,:]/255.)
    x0,x1,y0,y1=44.09062576,391.4573059,22.3250122,272.5995178
    polygons=[Polygon([((v[1].x-x0)/(x1-x0),(y1-v[1].y)/(y1-y0)) for v in d['items']]) for d in ds]
    a.add_collection(PatchCollection(polygons,facecolors=[d['fill'] for d in ds],edgecolors='none'))
a.plot(b.climate,b.overlap,'o-',color=navy,lw=1.7,ms=4,label='Mean floral similarity')
a.set(xlim=(0,1),ylim=(0,1),ylabel='Floral similarity',xlabel='Climatic similarity')
a.set_title('(a) 29,161 taxon pairs',loc='left',fontweight='bold',fontsize=10);a.legend(loc='upper left',frameon=False,fontsize=8.5)
a.text(.97,.85,'Adjusted affinity 0 → 0.9:\n+4.7 pp [2.5, 6.8]',ha='right',va='top',transform=a.transAxes,fontsize=9)
cb=f.colorbar(plt.cm.ScalarMappable(norm=LogNorm(1,1000),cmap=original_cmap),cax=f.add_axes([.885,.46,.022,.46]));cb.set_label('Pairs per hexagon');cb.set_ticks([1,10,100,1000]);cb.set_ticklabels(['1','10','100','1,000'])
strip=f.add_axes([.17,.295,.69,.065]);strip.bar(np.arange(.05,1,.1),b.n,width=.085,color=grey);strip.set(yscale='log',xlim=(0,1),ylim=(15,50000),yticks=[100,1000,10000],yticklabels=['100','1k','10k'],ylabel='Pairs / bin');strip.tick_params(axis='x',bottom=False,labelbottom=False)
a=f.add_axes([.43,.10,.43,.10])
beta=np.array([.037183781237295876,.032851333624193374]);lo=np.array([.019746297879887405,.009392675064601286]);hi=np.array([.054621264594704344,.05630999218378546])
a.axvline(0,color=grey,lw=.9,ls=':');a.errorbar(beta,[0,1],xerr=[beta-lo,hi-beta],fmt='o',color=navy,ms=5,capsize=3)
a.set(yticks=[0,1],yticklabels=['All pairs (29,161)','N. America–Old World (13,635)'],ylim=(1.55,-.55),xlim=(-.005,.065),xticks=[0,.02,.04,.06],xlabel='Adjusted standardized coefficient (β)')
a.tick_params(axis='y',length=0);f.text(.17,.235,'(b) Climatic resemblance across continents',weight='bold',fontsize=10)
save(f,2)
for i in [3,4]:
    for ext in ['pdf','png']:shutil.copyfile(prior/f'Fig{i}.{ext}',out/f'Fig{i}.{ext}')
# Text revision preserving style.
def st(p,t):
    runs=list(p.runs);prop=None
    if runs and runs[0].bold and ':' in runs[0].text and p.text.startswith(('Aim:','Methods:','Results:','Main conclusions:')):
        k=t.index(':')+1;runs[0].text=t[:k]+' ';t=t[k:].lstrip()
        for run in runs[1:]:run._r.getparent().remove(run._r)
    else:
        prop=deepcopy(runs[0]._r.rPr) if runs and runs[0]._r.rPr is not None else None
        for run in runs:run._r.getparent().remove(run._r)
    for x in re.split(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare|C\. pannonicum|Cirsium)',t):
        if x:
            run=p.add_run(x)
            if prop is not None:run._r.insert(0,deepcopy(prop))
            if re.fullmatch(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare|C\. pannonicum|Cirsium)',x):run.italic=True
d=Document(prior/'Cirsium_GEB_v33_Main.docx');p=list(d.paragraphs)
ph=rr.within_obs_between_photos*100
def fmt(x): return f'{x:.1f}'
rep=f"Photo-to-photo variation accounted for {fmt(ph.angle)}%, {fmt(ph.chroma)}% and {fmt(ph.outline)}% of total photographic variance in angle, chroma and outline, respectively"
checks=f"Taxa described as nodding had a median image-referenced angle of {ang['expected_median']:.1f}° compared with {ang['other_median']:.1f}° in upright taxa ({ang['n_expected']} and {ang['n_other']} taxa). Predominantly pigmented taxa had median chroma {col['expected_median']:.1f} compared with {col['other_median']:.1f} in predominantly white or cream taxa ({col['n_expected']} and {col['n_other']} taxa)."
changes={
3:'Aim: To establish whether public photographs quantify floral variation at global scales and use those measurements to test climate-associated resemblance among thistles and the persistence of floral forms following introduction.',
7:p[7].text.replace('We quantified','We developed a photographic pipeline, assessed repeatability and botanical correspondence, quantified'),
8:p[8].text.replace('Within-taxon variation accounted for 70.5% of observed multivariate trait variance.','Chroma was more stable across photographs than angle or outline; botanical comparisons agreed with the expected directions. Within-taxon variation accounted for 70.5% of observed floral variance.'),
14:p[14].text+' The methodological question is whether image-defined traits retain variation across taxa and observations despite variation among photographs. We evaluate this with repeated images, technical perturbations and independent botanical descriptions (M).',
15:p[15].text.replace('We first ask','With these measurements, we ask').replace('We then quantify how much variation occurs within taxa, where regional comparisons can reveal associations obscured by species averages.','Regional comparisons within taxa can also reveal associations obscured by species averages.'),
34:p[34].text.replace('Fig. 1b,c shows the geographic sampling of the regional native analysis and a separate deduplicated focal-species coverage reference.','Fig. 1b shows the complete native intertaxon cohort.'),
37:'Photographic repeatability and within-taxon variation',
38:p[38].text,
50:'M   Photographs capture trait variation at global scales',
51:rep+' (Fig. 1c; equal-taxon, equal-observation and equal-photo weighting of observations with repeated usable images). The 6,626-head reflection audit gave a 95th percentile angle discrepancy of 4.67° after quality filtering; the 100-head technical perturbation audit revealed greater sensitivity to detector-box displacement (5% shift, angle discrepancy 95th percentile 54.1°) and outline resolution (half-resolution rank correlation 0.69). Chroma was comparatively stable (Appendix S1).',
52:p[52].text.replace('Despite the predominance of within-taxon variation, ','Despite the large within-taxon component (M), ').replace('Fig. 2a, Table S4.1','Fig. 2, Table S4.1'),
61:p[61].text.replace('Across 242 taxa, 70.5% of observed variation lay within taxa.','Across 242 taxa, most observed variation lay within taxa.'),
62:'Photographic variation connects the two timescales',
63:p[63].text+' Repeated images and independent botanical categories help distinguish variation among observations from sensitivity to photography. Random, climate-independent photo variation reduces the resolution of distributions and increases uncertainty of regional estimates; it does not by itself provide a mechanism for a climate-aligned gradient. Errors in measured distributions can nevertheless affect overlap and may depend on viewing angle or illumination.',
79:'The photographic workflow combines image-level quality filters, reflected-image agreement and observation-level medians (Appendix S1). Its strength is to make georeferenced continuous phenotype distributions accessible at a scale previously difficult to achieve, rather than to replace calibrated individual measurements.',
131:'Figure 1. Photographic phenotyping and measurement evidence. (a) Archived C. pannonicum example; photo © Bobo-X, CC BY 4.0 (https://www.inaturalist.org/photos/532420148; https://creativecommons.org/licenses/by/4.0), cropped and annotated; arrow is the image reference. (b) Exact 242-taxon native cohort (157,822 observations); 5° cell counts ≥5, Lambert cylindrical equal-area projection, Natural Earth land. (c) Nested variance components in observations with at least two usable photographs per trait in the full detector-positive archive (angle 96,889; chroma 113,104; outline 102,552 observations). Components use equal taxon, observation and photograph weights; the last includes real differences between photographed heads. (d,e) Taxon medians from the archive compared with documented head orientation and predominant corolla colour; taxa with ≥5 usable observations retained. Points are taxon medians; vertical lines are group medians. No image-derived labels were used to define the categories.',
134:'Figure 2. Climatic affinity and shared floral variation. (a) All 29,161 native Cirsium taxon pairs worldwide. Hexagons show pair counts on a logarithmic colour scale, and points show mean three-dimensional floral-density overlap within intervals of five-dimensional climate affinity. Count strip shows support by climate-affinity bin. Adjusted contrast is the model-derived change in overlap percentage points (pp) across affinity 0–0.9, at fixed covariates, with 95% deletion interval. (b) Standardized adjusted coefficients and 95% covariance-refitting deletion intervals for all pairs and for pairs linking North America and Old World native taxa (Appendix S4).'
}
for i,t in changes.items():st(p[i],t)
p[39].insert_paragraph_before('R1   Climatic resemblance among taxa',style='Heading 2')
p[38].insert_paragraph_before('We partitioned photographic variance by the law of total variance into between-taxon, between-observation within taxon and between-photograph within observation components, using separate trait-specific sets with at least two usable images per observation. Taxa, observations and images were weighted equally at their respective levels; observations can contain different heads. We compared species medians with independent botanical descriptions of mature head orientation and predominant corolla colour, retaining source-name matches with at least five usable observations (Appendix S1).',style='Normal')
p[51].insert_paragraph_before('From 777,766 queued field photographs, the pipeline extracted 1,255,791 head measurements across 406,582 detector-positive observations; 137,492 observations contained detections from more than one photograph. The final native intertaxon dataset comprised 157,822 observations from 242 taxa (Fig. 1a,b).',style='Normal')
p[52].insert_paragraph_before(checks+' Both contrasts were in the expected direction (Fig. 1d,e; Table S1.1). Across the final 242-taxon native cohort, within-taxon variation accounted for 70.5% of standardized multivariate observed variance (taxon-resampling interval 66.6–74.2%), remaining predominant without outline (65.5%).',style='Normal')
p[52].insert_paragraph_before('R1   Taxa from similar climates shared more floral variation',style='Heading 2')
for i,n in [(130,1),(133,2)]:
    p[i].clear();p[i].alignment=WD_ALIGN_PARAGRAPH.LEFT;p[i].paragraph_format.left_indent=Mm(0);p[i].add_run().add_picture(str(out/f'Fig{n}.png'),width=Mm(d.sections[0].page_width.mm-d.sections[0].left_margin.mm-d.sections[0].right_margin.mm))
for rid,rel in list(d.part.rels.items()):
    if rel.reltype.endswith('/image') and not d.part.element.xpath(f'.//*[@r:embed="{rid}"]'):d.part.drop_rel(rid)
s=Document(prior/'Cirsium_GEB_v33_Supporting.docx');q=list(s.paragraphs)
q[24].insert_paragraph_before('Nested variance and independent botanical comparisons',style='Heading 2')
q[24].insert_paragraph_before('We verified the original exhaustive source ZIP against SHA-256 5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b, then read its photo and observation level medians. The sampling scheme selects a taxon uniformly, an observation uniformly within it, then a usable photograph uniformly within that observation. Total variance is exactly the sum of the between-taxon variance of taxon means, mean within-taxon variance of observation means, and mean within-observation variance of photos. The repeated-photo cohort is trait-specific and uses the original source taxon names rather than the native ecological cohort’s accepted taxonomic concepts. This is a descriptive variance partition, not a calibrated measurement-error estimate. Photo variation can include different heads and developmental stages.',style='Normal')
q[24].insert_paragraph_before('For the 11 previously compiled strict mature head-orientation labels, and the 12 newly compiled predominant colour labels (five white/cream, seven pigmented), we matched source taxon names exactly and retained taxa with at least five usable observations in the archived observation table. The directional contrasts were assessed using exact reassignment of the botanical labels to taxon medians; these are descriptive external checks and the small selected set is not a random taxonomic sample. Species and source URLs are in the accompanying aggregate CSV files. '+checks+f" Exact one-sided permutation P = {ang['exact_directional_p']:.3f} and {col['exact_directional_p']:.3f}, respectively.",style='Normal')
q[24].insert_paragraph_before('The earlier technical audits used 6,626 detected heads for the reflection comparison and 100 heads representing 100 source-assigned taxa for nine perturbations. Usable fractions for reflection were 0.872 (colour), 0.804 (outline) and 0.692 (angle). Among retained angle estimates the absolute discrepancy 95th percentile was 4.67°. A 5% detector-box shift produced rank correlation 0.758 and absolute angle discrepancy 95th percentile 54.1°; halving image resolution produced outline rank correlation approximately 0.69. These checks are distinct from independent physical calibration. The full native cohort variance partition reported in M uses observation-level medians and is not directly interchangeable with the nested photo-level partition. Within-taxon fractions were 73.4% for angle, 57.6% for chroma and 80.4% for outline.',style='Normal')
# Compact standalone source crosswalk for SI, with clickable authority names.
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.shared import Pt
def link(p,label,url):
    h=OxmlElement('w:hyperlink');h.set(qn('r:id'),p.part.relate_to(url,RT.HYPERLINK,is_external=True))
    r=OxmlElement('w:r');pr=OxmlElement('w:rPr');sty=OxmlElement('w:rStyle');sty.set(qn('w:val'),'Hyperlink');pr.append(sty);r.append(pr)
    t=OxmlElement('w:t');t.text=label;r.append(t);h.append(r);p._p.append(h)
q[24].insert_paragraph_before('Table S1.1. Independent botanical reference taxa and corresponding medians in the full photographic archive. Rows with fewer than five usable observations were excluded from the contrast (marked with an asterisk).',style='Normal')
tab=s.add_table(rows=1,cols=5)
headers=['Taxon','Botanical state','n','Median','Source']
for cell,val in zip(tab.rows[0].cells,headers):
    cell.text=val
    cell.paragraphs[0].runs[0].bold=True
    sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E2E7E7');cell._tc.get_or_add_tcPr().append(sh)
trPr=tab.rows[0]._tr.get_or_add_trPr();hd=OxmlElement('w:tblHeader');trPr.append(hd)
tab.autofit=False
for cell,colw in zip(tab.columns,[49,36,18,20,40]):cell.width=Mm(colw)
for name,key,unit in [('orientation_reference','literature_state','°'),('colour_reference','state','')]:
    z=pd.read_csv(root/'inputs'/f'{name}_taxa.csv')
    for _,row in z.iterrows():
        cells=tab.add_row().cells
        vals=[row.taxon_name,('Angle: ' if name.startswith('orientation') else 'Colour: ')+row[key],str(row.n)+('' if row.eligible else '*'),f"{row['median']:.1f}"+unit]
        for cell,val in zip(cells,vals):cell.text=val
        cells[0].paragraphs[0].runs[0].italic=True
        if name.startswith('orientation'):
            url=row.source_url
            label='Japan NSM' if 'kahaku' in url else ('World Flora Online' if 'worldflora' in url else ('Flora of China' if 'taxon_id=200' in url else ('Flora of Taiwan' if 'flora_id=100' in url else 'Flora of N. America')))
        else:
            url=row.url;label={'National Museum of Nature and Science Japan':'Japan NSM','Flora of North America':'Flora of N. America','US Fish and Wildlife Service':'USFWS','E-Flora BC':'E-Flora BC'}[row.authority]
        link(cells[4].paragraphs[0],label,url)
        for cell,colw in zip(cells,[49,36,18,20,40]):
            cell.width=Mm(colw)
            for para in cell.paragraphs:
                para.paragraph_format.space_after=Pt(1);para.paragraph_format.space_before=Pt(0)
                for run in para.runs:run.font.size=Pt(9)
q[24]._p.addprevious(tab._tbl)
d.save(out/'Cirsium_GEB_v34_Main.docx');s.save(out/'Cirsium_GEB_v34_Supporting.docx')
