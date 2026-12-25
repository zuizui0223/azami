"""R1/R3 figures from archived actual KDE outputs. No ecological fits."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image
from pathlib import Path
import pandas as pd, numpy as np
D=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'xtick.labelsize':8,'ytick.labelsize':8})
teal='#197D80';orange='#C56B35';ink='#244B59';gray='#888888'
def save(f,n):
 f.savefig(D/f'Fig{n}.pdf',bbox_inches='tight',pad_inches=.06);f.savefig(D/f'Fig{n}.png',dpi=400,bbox_inches='tight',pad_inches=.06);plt.close(f)
# R1: fixed first upper climate-selected pair, not chosen by floral effect;
# archived plot shows original contours, numeric full-space overlap.
b=pd.read_csv(D/'r1_bins.csv');assert b.n.sum()==29161
f=plt.figure(figsize=(7.3,3.55));a=f.add_axes([.08,.19,.27,.62]);c=f.add_axes([.47,.19,.47,.62])
f.text(.08,.94,'(a) One pair of taxa',fontweight='bold',fontsize=9.7)
f.text(.47,.94,'(b) Across all taxon pairs',fontweight='bold',fontsize=9.7)
# Crop only the archived upper-right data panel, with its original axis ticks.
im=Image.open(D/'r1_climate_contrast_examples.png')
# Use data area only; retain spatially fixed axes labels and ticks by crop.
a.imshow(im.crop((1165,239,1663,821)));a.axis('off')
f.text(.215,.117,'Head angle (SD)',ha='center',fontsize=8)
f.text(.027,.50,'Chroma (SD)',va='center',rotation=90,fontsize=8)
f.text(.08,.865,'Climate affinity: 0.33',color=ink,fontsize=8.5)
f.text(.215,.051,'Full 3D floral overlap: 51.0%',ha='center',weight='bold',fontsize=8.6)
# all pair distribution with actual mean + IQR, avoid a second model curve
c.fill_between(b.climate,b.q25*100,b.q75*100,color='#DCE8E9',alpha=.95,label='Middle 50% of pairs')
c.plot(b.climate,b.overlap*100,color=ink,lw=2.1,label='Observed bin mean')
c.scatter(b.climate,b.overlap*100,s=18+12*np.log10(b.n),color=ink,edgecolor='white',lw=.6,zorder=3)
# actual example at x=.3349115849 y=50.96357
c.scatter([.3349115848973773],[50.96357064129209],marker='D',s=45,facecolor='white',edgecolor=orange,linewidth=1.5,zorder=5)
c.annotate('Pair in (a)',xy=(.335,50.96),xytext=(.45,66),fontsize=8,color=orange,arrowprops=dict(arrowstyle='-',color=orange,lw=.8))
c.set(xlim=(0,1),ylim=(0,82),xticks=[0,.25,.5,.75,1],yticks=[0,20,40,60,80],xlabel='Climatic affinity',ylabel='Floral overlap (%)')
c.text(.03,.95,'29,161 pairs',transform=c.transAxes,weight='bold',fontsize=9,va='top')
f.text(.47,.865,'Adjusted increase: +4.7 pp [2.5–6.8]',color=ink,weight='bold',fontsize=9)
c.text(.02,.06,'Point size: pair count (log scale)',transform=c.transAxes,color=gray,fontsize=7.8)
c.legend(loc='lower right',frameon=False,fontsize=7.4,bbox_to_anchor=(1,.05))
# legend above right is navigational; confidence interval in text
save(f,3)
# R3: restored actual marginal distributions, with direct matched view overlap and
# full-dimensional estimate clearly distinct. Darker density is pointwise min.
ds=[dict(np.load(D/f'marginal_grids_{i}.npz')) for i in range(2)]
def cut(z,p):
 s=np.sort(z.ravel())[::-1];return s[np.searchsorted(np.cumsum(s),p*z.sum())]
def bounds(ds,kind):
 vals=[]
 for d in ds:
  x,y=d[kind+'_x'],d[kind+'_y'];p,q=d[kind+'_native'],d[kind+'_introduced']
  i,j=np.where((p>=cut(p,.95))|(q>=cut(q,.95)));vals.append((x[i].min(),x[i].max(),y[j].min(),y[j].max()))
 b=np.array(vals);lo,hi=b[:,0].min(),b[:,1].max();ly,hy=b[:,2].min(),b[:,3].max()
 return (lo-.06*(hi-lo),hi+.06*(hi-lo),ly-.09*(hy-ly),hy+.09*(hy-ly))
f,axs=plt.subplots(2,2,figsize=(7.0,5.95),sharex='row',sharey='row')
f.subplots_adjust(left=.13,right=.965,bottom=.135,top=.83,hspace=.47,wspace=.20)
f.legend(handles=[Patch(facecolor=teal,alpha=.25,edgecolor=teal,label='Native'),Patch(facecolor=orange,alpha=.25,edgecolor=orange,label='Introduced'),Patch(facecolor='#6A647B',alpha=.52,label='Shared density')],ncol=3,loc='upper center',bbox_to_anchor=(.54,.99),frameon=False,fontsize=9.5)
for i,sp in enumerate([r'$C.\ arvense$',r'$C.\ vulgare$']):
 f.text([.34,.80][i],.90,sp,ha='center',fontsize=12,weight='bold')
for i,kind in enumerate(['floral','climate']):
 br=bounds(ds,kind)
 for j,d in enumerate(ds):
  a=axs[i,j];p,q=d[kind+'_native'],d[kind+'_introduced'];x,y=d[kind+'_x'],d[kind+'_y'];shared=np.minimum(p,q)
  for z,col in [(p,teal),(q,orange)]:
   lo,hi=cut(z,.95),cut(z,.5)
   a.contourf(x,y,z.T,levels=[lo,z.max()+1e-10],colors=[col],alpha=.15)
   a.contour(x,y,z.T,levels=[lo,hi],colors=col,linewidths=[1.15,1.8])
  # Actual pointwise minimum, absolute density scale shared across species in a row.
  peak=max(np.minimum(e[kind+'_native'],e[kind+'_introduced']).max() for e in ds)
  levels=np.array([.07,.20,.40,.60,.80,1.001])*peak
  if shared.max()>levels[0]:
   a.contourf(x,y,shared.T,levels=levels,colors=['#EEEAF0','#D7D1DF','#B8AFCA','#9186AA','#6A647B'],alpha=.78,extend='neither')
  for z,col in [(p,teal),(q,orange)]:a.contour(x,y,z.T,levels=[cut(z,.95),cut(z,.5)],colors=col,linewidths=[1.15,1.8])
  a.set(xlim=br[:2],ylim=br[2:],xlabel='Head angle (SD)' if i==0 else 'Native climate PC1')
  if j==0:a.set_ylabel('Chroma (SD)' if i==0 else 'Native climate PC2')
  actual=[[95.5,93.8],[8.4,10.9]][i][j]
  a.set_title(f'({chr(97+2*i+j)})  {"Floral" if i==0 else "Climate"} overlap ({3 if i==0 else 5}D): {actual:.1f}%',loc='left',fontsize=10.3,fontweight='bold',pad=15)
  a.text(.015,.965,f'Displayed 2D: {100*shared.sum():.1f}%',transform=a.transAxes,va='top',fontsize=8,color=ink,bbox=dict(facecolor='white',alpha=.85,edgecolor='none',pad=2))
f.text(.54,.02,r'Overlap = $\int \min(p_{\mathrm{native}},p_{\mathrm{introduced}})\,d\mathbf{x}$',ha='center',fontsize=10.2)
save(f,5)
