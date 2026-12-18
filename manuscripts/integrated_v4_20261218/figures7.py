import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#94a8ad','text.color':'#17364a','ytick.color':'#17364a','xtick.color':'#425b6b'})
sea,red,ink='#00786e','#ad4926','#15374e'
names=['C. arvense','C. vulgare']
def make():
 f,ax=plt.subplots(2,1,figsize=(8.5,7.1))
 f.subplots_adjust(left=.21,right=.96,top=.90,bottom=.15,hspace=.98)
 for a in ax:
  a.tick_params(axis='y',length=0,pad=12)
  a.grid(axis='x',alpha=.20);a.set_axisbelow(True)
 return f,ax
f,ax=make()
for a,v,title,lab in zip(ax,[[95.5,93.8],[83.8,89.2]],['A    Whole-range floral distributions','B    Location of the density difference'],[['Overlap','Unshared probability'],['Inside both 95% regions','Outside the intersection']]):
 a.set_title(title,loc='left',weight='bold',pad=16)
 a.set_yticks([1,0],names,fontstyle='italic')
 a.set_ylim(-.45,1.45);a.set_xlim(0,100)
 a.barh([1,0],v,.5,color=sea,label=lab[0]);a.barh([1,0],100-np.array(v),.5,left=v,color='#eec59f',label=lab[1])
 for i,x in enumerate(v):a.text(3,1-i,f'{x:.1f}%',va='center',color='white',weight='bold',size=14)
 a.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.20),frameon=False)
 a.set_xticks(range(0,101,20),[f'{i}%' for i in range(0,101,20)])
f.savefig('frequency7.png',dpi=220,bbox_inches='tight',pad_inches=.18)
f,ax=make()
a,b=ax
a.set_title('A    Exterior floral volume inside the native region',loc='left',weight='bold',pad=16)
a.set_yticks([1,0],names,fontstyle='italic');a.set_ylim(-.5,1.5);a.set_xlim(96,100)
a.set_xticks(range(96,101),[str(i)+'%' for i in range(96,101)])
a.scatter([97.8,97.4],[1,0],s=85,c=sea,label='Original estimate')
a.scatter([97.2,97.6],[1,0],s=72,marker='D',facecolors='none',edgecolors=red,label='Second seed')
a.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.20),frameon=False)
b.set_title('B    Climate volume at matched floral points',loc='left',weight='bold',pad=16)
d=pd.read_csv('r_hv_summary.csv')
b.axvline(1,ls='--',lw=1,color=ink)
for i,sp in enumerate(['CA','CV']):
 for j,k in enumerate(['raw','buffer200km','full_WCVP']):
  r=d[(d.species==sp)&(d.scope=='conditional')&(d.background==k)].iloc[0]
  b.scatter(r.mean_ratio,1-i+.21*(1-j),marker=['o','s','D'][j],s=65,c=[ink,sea,red][j],label=['Observed','200 km','Full range'][j] if i==0 else None)
b.set_yticks([1,0],names,fontstyle='italic');b.set_ylim(-.5,1.5)
b.set_xlabel('Mean introduced / native volume ratio')
b.legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,-.32),frameon=False)
f.savefig('volume7.png',dpi=220,bbox_inches='tight',pad_inches=.18)
