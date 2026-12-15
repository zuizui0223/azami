from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
p=Path(__file__).resolve().parent
df=pd.read_csv(p/'summary.csv')
fig,axs=plt.subplots(1,3,figsize=(11,4.8),sharey=True)
fig.subplots_adjust(left=.19,right=.98,top=.76,bottom=.24,wspace=.17)
pos=[6,5,4,2,1,0]
for ax,scope,title,color in zip(axs,['native','introduced','delta'],['Native (%)','Introduced (%)','Introduced − native (pp)'],['#155878','#b45120','#5e4087']):
 z=df[df.scope==scope]
 ax.axvline(0,c='#848484',lw=.9,ls='--')
 ax.hlines(pos,z.p05,z.p95,color=color,lw=2.1)
 ax.scatter(z.estimate,pos,color=color,s=38,zorder=4)
 ax.set_yticks(pos,['Chroma','Orientation','Outline ratio']*2)
 ax.set_ylim(-.6,6.6)
 ax.set_title(title,loc='left',size=11,weight='bold',color=color)
 ax.axhline(3,color='#cccccc',lw=.8)
 ax.grid(axis='x',alpha=.13)
 ax.spines[['top','left','right']].set_visible(False)
 ax.tick_params(length=0,pad=6)
lim=np.ceil(df[['p05','p95','estimate']].abs().max().max()*1.05)
for ax in axs: ax.set_xlim(-lim,lim)
for y,sp in [(.668,'C. arvense'),(.378,'C. vulgare')]:fig.text(.018,y,sp,fontstyle='italic',rotation=90,ha='center',va='center',weight='bold')
fig.text(.045,.925,'How much does climate improve floral trait predictions?',size=16,weight='bold')
fig.text(.045,.865,'Exact marginal scores for 161,089 records across 327 spatial blocks',size=11)
fig.text(.045,.116,'Dots show the original weights. Lines span the 5th to 95th percentiles across 399 spatial reweightings.',size=9)
fig.text(.045,.064,'Within ranges, positive values mean lower forecast loss. In the right panel, negative values mean lower skill in the introduced range.',size=9)
for ext in ['pdf','png']:fig.savefig(p/('azami_exact_marginals_20261215.'+ext),dpi=190)
