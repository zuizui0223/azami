"""Rebuild Fig 3 from the verified 1-degree historical-method replay."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('output',type=Path);a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(a.input/'r2_partial_bins.csv')
r=pd.read_csv(a.input/'r2_axis_only_pointwise_1deg.csv').query("cohort == 'axis_only_matched'")
assert len(r)==15 and r[['taxa','cells','records']].drop_duplicates().values.tolist()==[[63,7112,153527]]
axes=['annual_rain','mean_temperature','radiation','temperature_seasonality','precipitation_seasonality']
labels=['Annual rainfall','Mean temperature','Solar radiation','Temperature seasonality','Rainfall seasonality']
traits=['angle','chroma','outline'];titles=['Head angle','Chroma','Outline ratio']
focal=[('angle','annual_rain'),('angle','radiation'),('chroma','precipitation_seasonality')]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
navy='#284957';purple='#78568B'
fig=plt.figure(figsize=(168/25.4,5.9))
gs=fig.add_gridspec(2,3,left=.12,right=.98,top=.86,bottom=.46,wspace=.24)
# Upper grid is a single row, positioned separately from the lower forest.
for i,((trait,axis),subtitle) in enumerate(zip(focal,['Head angle','Head angle','Corolla chroma'])):
    ax=fig.add_axes([.12+i*.29,.56,.25,.29])
    t=d.query('axis == @axis and trait == @trait').sort_values('climate')
    row=r.query('axis == @axis and trait == @trait').iloc[0];b,lo,hi=row[['beta','lo','hi']]
    np.testing.assert_allclose(t.beta,b,atol=1e-9)
    xx=np.linspace(t.climate.min(),t.climate.max(),100);col=purple if trait=='chroma' else navy
    ax.axhline(0,color='#C8CED0',lw=.8);ax.axvline(0,color='#C8CED0',lw=.8,ls=':')
    ax.fill_between(xx,np.minimum(xx*lo,xx*hi),np.maximum(xx*lo,xx*hi),color=col,alpha=.18)
    ax.plot(xx,xx*b,color=col,lw=1.8)
    ax.scatter(t.climate,t.partial_residual,s=20,facecolor='white',edgecolor=col,lw=1.1,zorder=4)
    ax.set_title(f'({chr(97+i)}) {labels[axes.index(axis)]}',loc='left',fontweight='bold',fontsize=8.5,pad=15)
    ax.text(0,1.015,subtitle,transform=ax.transAxes,fontsize=8,color=col,va='bottom')
    ax.text(.03,.94,f'β = {b:+.3f}',transform=ax.transAxes,va='top',fontsize=8)
    ax.set(xlim=(-1.5,1.5),ylim=(-.50,.50),xticks=[-1,0,1],yticks=[-.4,0,.4])
    if i:ax.tick_params(labelleft=False)
    else:ax.set_ylabel('Adjusted trait (SD)')
fig.text(.55,.49,'Climate (SD from taxon mean)',ha='center',fontsize=8.5)
fig.legend(handles=[Line2D([],[],marker='o',mfc='white',mec=navy,color='none',label='Binned adjusted values'),Line2D([],[],color=navy,label='Model estimate'),Patch(color=navy,alpha=.18,label='Pointwise 95% interval')],loc='upper center',bbox_to_anchor=(.55,.475),ncol=3,fontsize=7.5,frameon=False)
fig.text(.05,.397,'(d) Partial effects of climate on each floral trait',fontsize=10,weight='bold')
for i,(trait,title) in enumerate(zip(traits,titles)):
    ax=fig.add_axes([.30+i*.23,.105,.21,.235])
    t=r[r.trait==trait].set_index('axis').loc[axes]
    ax.axvline(0,color='#9EA7AB',lw=.8,ls='--')
    ax.set_title(title,fontsize=9,weight='bold',pad=7)
    for j,(axis,row) in enumerate(t.iterrows()):
        focus=(trait,axis) in focal;col=(purple if trait=='chroma' else navy) if focus else '#819096'
        ax.errorbar(row.beta,j,xerr=[[row.beta-row.lo],[row.hi-row.beta]],fmt='o',color=col,markersize=4 if focus else 3.2,mfc=col if focus else 'white',mew=1,elinewidth=1.4 if focus else .9,capsize=2)
    ax.set(ylim=(4.6,-.6),xlim=(-.40,.40),xticks=[-.3,0,.3],yticks=np.arange(5))
    ax.tick_params(axis='y',length=0,labelleft=i==0,pad=4)
    if i==0:ax.set_yticklabels(labels,fontsize=8)
    ax.spines['left'].set_visible(False);ax.spines['bottom'].set_color('#A9B1B4')
fig.text(.62,.045,'Standardized coefficient (β) and pointwise 95% interval',ha='center',fontsize=8.4)
for ext in ('pdf','png'):fig.savefig(a.output/f'Fig3.{ext}',dpi=320,facecolor='white')
