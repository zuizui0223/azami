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
# R3: compare the spaces directly on one aligned scale rather than separate species plots.
f,axs=plt.subplots(1,2,figsize=(7.5,3.7),gridspec_kw={'width_ratios':[1.25,1]})
f.subplots_adjust(left=.23,right=.97,bottom=.20,top=.79,wspace=.62)
a,b=axs
for i,(sp,col,v,cov) in enumerate([('C. arvense',teal,[.955,.504,.248,.084],[99.98,88.0]),('C. vulgare',rust,[.938,.496,.380,.109],[98.58,92.6])]):
 y=np.arange(4)[::-1]+(.17 if i==0 else -.17)
 a.barh(y,v,height=.29,color=col,alpha=.95,label=sp)
 for yy,z in zip(y,v):a.text(z-.018 if z>.8 else z+.018,yy,f'{z:.3f}',va='center',ha='right' if z>.8 else 'left',fontsize=7.2,color='white' if z>.8 else col)
 for yy,z in zip(np.array([1,0])+(.17 if i==0 else -.17),cov):
  b.barh(yy,z,height=.29,color=col);b.barh(yy,100-z,left=z,color=gray,height=.29)
  b.text(z-2,yy,f'{z:.2f}%' if z>98 else f'{z:.1f}%',va='center',ha='right',color='white',fontsize=7.2,weight='bold')
a.set_yticks(np.arange(4)[::-1],['Floral traits (3D)','Seasonal climate (3D)','Annual climate (3 PCs)','Annual climate (5D)']);a.tick_params(axis='y',length=0);a.set_xlim(0,1.0);a.set_xticks([0,.5,1]);a.set_ylim(-.55,3.55);a.set_xlabel('Density overlap')
a.axhline(.5,color='#BBC5C5',lw=.8,ls=':')
a.set_title('A  Floral and climate overlap',loc='left',fontweight='bold',fontsize=9.5)
b.set_yticks([1,0],['Exterior forms\nin native space','Native forms\nin exterior space']);b.tick_params(axis='y',length=0,labelsize=8);b.set_ylim(-.55,1.55);b.set_xlim(0,100);b.set_xticks([0,50,100]);b.set_xlabel('Floral-volume coverage (%)');b.set_title('B  Bidirectional coverage',loc='left',fontweight='bold',fontsize=9.5)
f.legend(handles=[Patch(color=teal,label='$C. arvense$'),Patch(color=rust,label='$C. vulgare$')],loc='upper center',bbox_to_anchor=(.58,.99),ncol=2,frameon=False)
save(f,4)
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
sub(p[61],'(Table S3).','(Fig. 2, Table S3).')
sub(p[71],'Fig. 4A,B','Fig. 4A');sub(p[72],'Fig. 4C,D','Fig. 4B')
# add figure section before old Fig 2 with formatting cloned
for idx in [162,163,164]:
 new=deepcopy(p[idx]._p);p[162]._p.addprevious(new)
q=list(d.paragraphs)
caps=[
'Figure 2. Climatic affinity and floral resemblance across all 29,161 native taxon pairs. Hexagons show pair counts on a logarithmic colour scale, and points show mean three-dimensional floral-density overlap within intervals of five-dimensional climate affinity. These are descriptive summaries of the same pairs used in R1; the adjusted model is reported in Table S3.',
'Figure 3. Regional climatic gradients in floral traits within native thistles. Lines show model-implied standardized trait changes relative to centred climate, holding the other four annual climatic variables constant. Shading propagates the conditional pointwise 95% coefficient intervals; it is not the spread of individual observations. Positive angle change indicates more downward image-referenced heads. Estimates at 5° are in Table S4.',
'Figure 4. Floral distributions persist across contrasting climates. (A) Native–introduced density overlap in three-dimensional floral, seasonal and annual climatic spaces, with the full five-variable annual comparison shown separately below the dotted line. (B) Bidirectional coverage of the native 95% floral region and that of introduced observations outside the native climatic core (exterior).',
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
