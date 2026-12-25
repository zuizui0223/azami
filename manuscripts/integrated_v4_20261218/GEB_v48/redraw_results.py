"""Revisualize adopted R1/R3 source estimates. No ecological models refit."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5})
D=Path(__file__).parent
teal='#176E70'; blue='#305766'; orange='#BA6538'; gray='#A7ADB1'
def save(f,n):
 f.savefig(D/f'Fig{n}.pdf',bbox_inches='tight',pad_inches=.045);f.savefig(D/f'Fig{n}.png',dpi=450,bbox_inches='tight',pad_inches=.045);plt.close(f)
# R1: observed binned distribution with IQR (not CIs), and model's actual adjusted
# relative contrast, shown at the scale of fitted response units, not an arbitrary intercept.
b=pd.read_csv(D/'r1_bins.csv');assert b.n.sum()==29161
f,axs=plt.subplots(1,2,figsize=(6.58,3.25),gridspec_kw={'width_ratios':[1.17,1]})
f.subplots_adjust(left=.11,right=.98,bottom=.19,top=.86,wspace=.41)
a,c=axs
a.set_title('(a) Observed floral overlap',loc='left',fontweight='bold',fontsize=10)
a.vlines(b.climate,100*b.q25,100*b.q75,color='#B6C7CA',lw=2)
a.plot(b.climate,100*b.overlap,color=blue,lw=1.4)
a.scatter(b.climate,100*b.overlap,s=9+13*np.log10(b.n),color=blue,zorder=4,edgecolor='white',lw=.5)
a.set(xlim=(-.04,1.01),ylim=(0,80),xlabel='Climatic affinity',ylabel='Floral overlap (%)',xticks=[0,.25,.5,.75,1],yticks=[0,20,40,60,80])
a.text(.015,76,'29,161 taxon pairs',fontsize=8.4,va='top')
a.text(.015,70,'Bars: middle 50% of pairs',fontsize=8,color=blue,va='top')
a.text(.015,64,'Point size: number of pairs',fontsize=8,color=blue,va='top')
a.annotate('n = 23,716',xy=(b.climate.iloc[0],100*b.overlap.iloc[0]),xytext=(.06,12),ha='left',fontsize=7.6,arrowprops={'arrowstyle':'-','color':gray,'lw':.7})
a.annotate('n = 29',xy=(b.climate.iloc[-1],100*b.overlap.iloc[-1]),xytext=(.72,66),ha='left',fontsize=7.6,arrowprops={'arrowstyle':'-','color':gray,'lw':.7})
c.set_title('(b) Adjusted floral overlap',loc='left',fontweight='bold',fontsize=10)
x=np.linspace(0,.9,100)
c.axhline(0,color=gray,lw=.8,ls='--')
c.fill_between(x,x/.9*2.5,x/.9*6.8,color=teal,alpha=.17,linewidth=0)
c.plot(x,x/.9*4.7,color=teal,lw=2)
c.scatter([.9],[4.7],s=23,color=teal,zorder=5)
c.errorbar(.9,4.7,yerr=[[4.7-2.5],[6.8-4.7]],fmt='none',ecolor=teal,capsize=3,lw=1.1)
c.set(xlim=(0,1.02),ylim=(-.8,8),xticks=[0,.3,.6,.9],yticks=[0,2,4,6,8],xlabel='Climatic affinity',ylabel='Change from affinity 0 (pp)')
c.text(.05,7.65,'+4.7 pp',fontweight='bold',fontsize=12,color=teal,va='top')
c.text(.05,6.65,'95% deletion interval: 2.5–6.8',fontsize=7.9,color=teal,va='top')
save(f,3)
# R3: full-space overlap and directional floral-volume fractions. Distinct
# trait/ climate colors avoid confusing the native/introduced range palette.
floral_color='#675482';climate_color='#8B7044';shared_color='#675482';reverse_color='#C9C0D7';outside_color='#D9DADD'
f=plt.figure(figsize=(6.58,4.5))
a=f.add_axes([.22,.60,.73,.23]);c=f.add_axes([.22,.13,.73,.23])
species=[r'$C.\ arvense$',r'$C.\ vulgare$']
f.text(.22,.96,'(a) Overlap between native and introduced ranges',fontweight='bold',fontsize=10)
for i,(clim,pc,floral) in enumerate([(8.4,24.8,95.5),(10.9,38.0,93.8)]):
 y=1-i
 a.hlines(y,clim,floral,color='#D5DADB',lw=4,zorder=1)
 a.scatter(clim,y,s=52,color=climate_color,marker='o',zorder=3)
 a.scatter(pc,y,s=55,facecolor='white',edgecolor=climate_color,linewidth=1.4,marker='D',zorder=3)
 a.scatter(floral,y,s=54,color=floral_color,zorder=3)
 a.text(clim,y+.16,f'{clim:.1f}',ha='center',color=climate_color,fontsize=9,fontweight='bold')
 a.text(pc,y-.24,f'{pc:.1f}',ha='center',color=climate_color,fontsize=8.5)
 a.text(floral,y+.16,f'{floral:.1f}',ha='center',color=floral_color,fontsize=9,fontweight='bold')
a.set(yticks=[0,1],yticklabels=species[::-1],xlim=(0,100),ylim=(-.38,1.42),xticks=[0,25,50,75,100],xlabel='KDE overlap (%)')
a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
from matplotlib.lines import Line2D
handles=[Line2D([],[],marker='o',ls='',color=climate_color,label='Annual climate (5D)'),Line2D([],[],marker='D',ls='',markerfacecolor='white',markeredgecolor=climate_color,label='Annual climate (3 PCs)'),Line2D([],[],marker='o',ls='',color=floral_color,label='Floral traits (3D)')]
f.legend(handles=handles,loc='upper left',bbox_to_anchor=(.2,.93),ncol=3,frameon=False,fontsize=8,handletextpad=.35,columnspacing=.8)
f.text(.22,.47,'(b) Floral space beyond the native climatic core',fontweight='bold',fontsize=10)
for i,(inside,back) in enumerate([(99.98,88.0),(98.58,92.6)]):
 y=1-i
 c.barh(y+.12,inside,height=.19,color=shared_color)
 c.barh(y+.12,100-inside,left=inside,height=.19,color=climate_color)
 c.barh(y-.16,back,height=.19,color=reverse_color)
 c.barh(y-.16,100-back,left=back,height=.19,color=outside_color)
 c.text(inside-1.5,y+.12,f'{inside:.2f}%',ha='right',va='center',color='white',fontsize=8.4,fontweight='bold')
 c.text(back-1.5,y-.16,f'{back:.1f}%',ha='right',va='center',color='#493961',fontsize=8.4,fontweight='bold')
c.set(yticks=[0,1],yticklabels=species[::-1],xlim=(0,100),ylim=(-.37,1.36),xticks=[0,25,50,75,100],xlabel='95% floral density volume (%)')
c.spines['left'].set_visible(False);c.tick_params(axis='y',length=0)
from matplotlib.patches import Patch
f.legend(handles=[Patch(facecolor=shared_color,label='Exterior volume within native'),Patch(facecolor=reverse_color,label='Native volume within exterior'),Patch(facecolor=climate_color,label='Exterior volume outside native')],loc='upper left',bbox_to_anchor=(.2,.445),ncol=2,frameon=False,fontsize=7.7,columnspacing=.9,handlelength=1)
save(f,5)
