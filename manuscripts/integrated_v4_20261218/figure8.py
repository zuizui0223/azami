import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
d=pd.read_csv('volume_audit8.csv')
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'text.color':'#183848','ytick.color':'#183848','xtick.color':'#183848'})
f,ax=plt.subplots(2,2,figsize=(9,6.2),sharex='col',gridspec_kw={'width_ratios':[1.04,1]})
f.subplots_adjust(left=.19,right=.96,top=.85,bottom=.21,wspace=.21,hspace=.49)
for i,sp in enumerate(['CV','CA']):
 a,b=ax[i];z=d[d.species==sp].set_index('background').loc[['raw','buffer200km','full_WCVP']]
 a.set_title(['C. vulgare','C. arvense'][i],fontstyle='italic',loc='left',pad=6)
 for j,u in enumerate([a,b]):
  u.set_yticks([2,1,0],['Observed','200 km','Full range'] if j==0 else ['']*3);u.tick_params(axis='y',length=0,pad=9)
  u.grid(axis='x',alpha=.22);u.set_axisbelow(True);u.set_ylim(-.53,2.53)
 a.axvline(1,color='#7e8a8b',ls='--');a.set_xlim(.78,1.83)
 b.set_xlim(0,111);b.set_xticks([0,25,50,75,100])
 for j,(method,lab,col,sym) in enumerate([('R','R hypervolume','#00756b','o'),('lattice','Full-record lattice','#ba5123','D')]):
  y=np.array([2,1,0])+.145*(1-2*j)
  a.scatter(z[method+'_ratio'],y,color=col,marker=sym,s=48,label=lab)
  pct=z[method+'_above']/z.n*100
  b.scatter(pct,y,color=col,marker=sym,s=48)
  for x,t,n in zip(pct,y,z[method+'_above']):b.text(x-4 if x>86 else x+4,t,str(n),ha='right' if x>86 else 'left',va='center',fontsize=9,color=col)
f.text(.19,.94,'A   Mean volume ratio',weight='bold',fontsize=14)
f.text(.64,.94,'B   Points with larger volume',weight='bold',fontsize=13)
ax[1,0].set_xlabel('Introduced / native');ax[1,1].set_xlabel('Share of supported points (%)')
f.legend(*ax[0,0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
f.savefig('sensitivity8.png',dpi=240,bbox_inches='tight',pad_inches=.19)
