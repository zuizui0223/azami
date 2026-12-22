from pathlib import Path
import re, sys, shutil
from copy import deepcopy
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from docx import Document
from docx.shared import Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
out=Path(__file__).resolve().parent
base=Path(sys.argv[1]) if len(sys.argv)>1 else out.parent/'GEB_v27'/'Cirsium_GEB_v27_Main.docx'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'axes.titlesize':10,'pdf.fonttype':42,'savefig.dpi':300})
teal='#237A76'; navy='#284957'; rust='#B66A3C'; gray='#DFE5E5'
def save(f,n):
 f.savefig(out/f'Fig{n}.png',facecolor='white');f.savefig(out/f'Fig{n}.pdf',facecolor='white');plt.close(f)
# Fig 2 adds the within-taxon variance partition to the full pair distribution.
# Original aggregate PDF from run 50834352913 (vector graphics); use only original panel.
import fitz
r1=out/'r1_all_pairs.pdf'
if not r1.exists(): raise FileNotFoundError('Supply original replay as r1_all_pairs.pdf')
f,a=plt.subplots(figsize=(6.604,2.1))
f.subplots_adjust(left=.24,right=.96,bottom=.22,top=.79)
vals=[70.5,73.4,57.6,80.4];y=np.arange(4)[::-1]
a.barh(y,vals,color=teal,height=.59);a.barh(y,100-np.array(vals),left=vals,color=gray,height=.59)
for yy,v in zip(y,vals):a.text(v-2,yy,f'{v:.1f}%',ha='right',va='center',color='white',fontweight='bold',fontsize=8)
a.set_yticks(y,['All three traits','Head angle','Corolla chroma','Outline']);a.tick_params(axis='y',length=0);a.set_xlim(0,100);a.set_xticks([0,50,100]);a.set_xlabel('Observed variance (%)')
a.set_title('B  Most floral variation is within taxa',loc='left',fontweight='bold')
f.legend(handles=[Patch(facecolor=teal,label='Within taxa'),Patch(facecolor=gray,label='Among taxa')],frameon=False,ncol=2,loc='upper right',bbox_to_anchor=(.98,.995),fontsize=8)
f.savefig(out/'variance_panel.pdf',facecolor='white');plt.close(f)
with fitz.open(r1) as top,fitz.open(out/'variance_panel.pdf') as bottom:
 w=top[0].rect.width;h=top[0].rect.height;bh=bottom[0].rect.height
 doc=fitz.open();pg=doc.new_page(width=w,height=h+bh+14)
 pg.insert_text((8,12),'A',fontsize=10,fontname='hebo')
 pg.show_pdf_page(fitz.Rect(0,14,w,h+14),top,0)
 pg.show_pdf_page(fitz.Rect(0,h+14,w,h+14+bh),bottom,0)
 doc.save(out/'Fig2_combined.pdf');pg.get_pixmap(matrix=fitz.Matrix(300/72,300/72),alpha=False).save(out/'Fig2.png');doc.close()
(out/'Fig2_combined.pdf').replace(out/'Fig2.pdf')

# R2: conditional standardized changes relative to the centered climate value.
f,axs=plt.subplots(1,3,figsize=(7.5,3.5),sharey=True)
f.subplots_adjust(left=.13,right=.97,bottom=.22,top=.79,wspace=.24)
x=np.linspace(-1,1,101)
for i,(a,ttl,yl,b,lo,hi) in enumerate(zip(axs,['A  Annual rainfall','B  Solar radiation','C  Rainfall seasonality'],['Head angle','Head angle','Corolla chroma'],[.117,-.190,.206],[.005,-.343,.090],[.229,-.037,.322])):
 col=teal if i<2 else '#78568B'
 a.axhline(0,color='#ADB8B8',lw=.8);a.axvline(0,color='#ADB8B8',lw=.8,ls=':')
 a.fill_between(x,np.minimum(x*lo,x*hi),np.maximum(x*lo,x*hi),color=col,alpha=.19)
 a.plot(x,x*b,color=col,lw=2.4)
 a.set_title(ttl,loc='left',fontweight='bold',fontsize=9.5)
 a.text(.04,.94,yl,transform=a.transAxes,va='top',fontsize=9,color=col,weight='bold')
 a.text(.04,.83,f'β = {b:+.3f}',transform=a.transAxes,va='top',fontsize=8.5)
 a.set_xticks([-1,0,1]);a.set_ylim(-.4,.4);a.set_xlim(-1,1);a.set_yticks([-.4,-.2,0,.2,.4]);a.set_xlabel('')
axs[0].set_ylabel('Partial trait change (SD)')
f.text(.55,.935,'Regional climatic gradients within native thistles',ha='center',fontsize=12,weight='bold')
f.text(.55,.12,'Climate (SD from mean)',ha='center',fontsize=9);f.text(.55,.055,'Primary 1° analysis • 63 taxa • shading: coefficient-based 95% intervals',ha='center',fontsize=8,color=navy)
save(f,3)
# R3: replayed aggregate marginal density contours from original focal cohorts.
with fitz.open(out/'part2_density.pdf') as doc:
 pg=doc[0]
 for letter,xy in zip('ABCD',[(12,43),(266,43),(12,275),(266,275)]):
  pg.insert_text(xy,letter,fontsize=11,fontname='hebo')
 doc.save(out/'Fig4.pdf')
 pg.get_pixmap(matrix=fitz.Matrix(300/72,300/72),alpha=False).save(out/'Fig4.png')
# R4: use an aligned zero reference and identify both parts of the frequency change.
f,axs=plt.subplots(1,2,figsize=(7.5,3.45),gridspec_kw={'width_ratios':[1.1,1]})
f.subplots_adjust(left=.17,right=.97,bottom=.28,top=.82,wspace=.48)
a,b=axs;a.axvline(0,color='#859393',lw=1,ls='--')
for y,(col,v) in enumerate([(teal,[-14.3,-10.5]),(rust,[.9,8.7])]):
 a.plot(v,[y,y],color=col,lw=2);a.scatter(v[0],y,facecolors='white',edgecolors=col,s=55,zorder=3);a.scatter(v[1],y,c=col,s=55,zorder=3)
 for i,z in enumerate(v):a.text(z,y+(.17 if i==0 else -.17),f'{z:+.1f}%',ha='center',va='center',color=col,fontsize=8.5)
a.set_yticks([0,1],['$C. arvense$','$C. vulgare$']);a.set_ylim(1.5,-.5);a.set_xlim(-19,14);a.set_xlabel('Climate volume: introduced vs native (%)');a.set_title('A  Climatic breadth',loc='left',weight='bold')
a.scatter([],[],facecolors='white',edgecolors=navy,label='Whole species');a.scatter([],[],c=navy,label='Matched forms');a.legend(frameon=False,fontsize=8,ncol=2,loc='upper center',bbox_to_anchor=(.5,-.28))
for y,(col,z) in enumerate([(teal,83.8),(rust,89.2)]):
 b.barh(y,z,color=col,height=.46);b.barh(y,100-z,left=z,color=gray,height=.46);b.text(z-2,y,f'{z:.1f}%',ha='right',va='center',color='white',weight='bold');b.text(z+(100-z)/2,y,f'{100-z:.1f}',ha='center',va='center',fontsize=7,color=navy)
b.set_yticks([0,1],['$C. arvense$','$C. vulgare$']);b.set_ylim(1.5,-.5);b.set_xlim(0,100);b.set_xlabel('Absolute density difference (%)');b.set_title('B  Frequency redistribution',loc='left',weight='bold')
b.legend(handles=[Patch(facecolor=navy,label='Inside shared region'),Patch(facecolor=gray,label='Outside')],frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.28),ncol=2)
save(f,5)
# Scoped body edits, preserving all other text and runs.
d=Document(base);p=list(d.paragraphs)
def sub(par,old,new):
 if old not in par.text: return
 pos=par.text.index(old);end=pos+len(old);off=0;first=True
 for r in par.runs:
  t=r.text;lo=max(0,pos-off);hi=min(len(t),end-off)
  if hi>lo:r.text=t[:lo]+(new if first else '')+t[hi:];first=False
  off+=len(t)
for par in p[:159]:
 for m in list(re.finditer(r'Fig\. ([234])',par.text))[::-1]:
  sub(par,m.group(),f'Fig. {int(m.group(1))+1}')
sub(p[61],'(Table S3).','(Fig. 2A, Table S3).')
sub(p[64],'across 242 taxa (','across 242 taxa (Fig. 2B; ')
sub(p[71],'Fig. 4A,B','Fig. 4');sub(p[71],'(0.938 versus 0.109).','(0.938 versus 0.109; Fig. 4).');sub(p[71],'respectively (Fig. 4).','respectively.');sub(p[72],'Fig. 4C,D, Table S1','Table S1')
# add figure section before old Fig 2 with formatting cloned
for idx in [162,163,164]:
 new=deepcopy(p[idx]._p);p[162]._p.addprevious(new)
q=list(d.paragraphs)
caps=[
'Figure 2. Climatic affinity and shared floral variation. (A) All 29,161 native taxon pairs. Hexagons show pair counts on a logarithmic colour scale, and points show mean three-dimensional floral-density overlap within intervals of five-dimensional climate affinity. These are descriptive summaries of the same pairs used in R1; the adjusted model is reported in Table S3. (B) Percentage of standardized observed variance occurring within taxa among 242 taxa, multivariate and by trait.',
'Figure 3. Regional climatic gradients in floral traits within native thistles. Lines show model-implied standardized trait changes relative to centred climate, holding the other four annual climatic variables constant. Shading propagates the conditional pointwise 95% coefficient intervals; it is not the spread of individual observations. Positive angle change indicates more downward image-referenced heads. Estimates at 5° are in Table S4.',
'Figure 4. Floral distributions persist across contrasting climates. (A,B) Marginal density contours of image-referenced angle and chroma for native and introduced observations; outline is integrated out of the original three-dimensional floral KDE. (C,D) Marginal density in the first two native climate PCs, smoothed using the same bandwidth (0.5) on the 0.25 grid. Thick and thin lines enclose 50% and 95% of marginal density, respectively. Overlap values refer to the full three-dimensional floral and five-dimensional annual climatic spaces, not the projected panels. Each species uses its own standardization and climate axes. Seasonal overlap and reciprocal coverage are reported in the text and Supplement S1.',
'Figure 5. Climatic breadth and redistribution of familiar heads. (A) Percentage change in five-dimensional 95% climate volume (100 × [introduced/native ratio − 1]) after full-range availability matching, for the species and at matched floral combinations. (B) Fraction of the integrated absolute density difference within and outside the intersection of the two 95% floral regions, not total floral mass.'
]
for i,idx in enumerate([162,165,168,171],2):
 sub(q[idx],q[idx].text,f'Figure {i}');q[idx].paragraph_format.page_break_before=True
 q[idx+1].clear();q[idx+1].alignment=WD_ALIGN_PARAGRAPH.CENTER;q[idx+1].add_run().add_picture(str(out/f'Fig{i}.png'),width=Inches(6.25))
 sub(q[idx+2],q[idx+2].text,caps[i-2])
for rid,rel in list(d.part.rels.items()):
 if rel.reltype.endswith('/image') and not d.part.element.xpath(f'.//*[@r:embed="{rid}"]'):d.part.drop_rel(rid)
assert [x.text for x in d.paragraphs if re.fullmatch(r'Figure \d',x.text)]==[f'Figure {n}' for n in range(1,6)]
d.save(out/'Cirsium_GEB_v28_Main.docx')
