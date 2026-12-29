from pathlib import Path
import argparse
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
ds=[dict(np.load(a.input/f'marginal_grids_{j}.npz')) for j in range(2)]
summary=pd.read_csv(a.input/'r3_summary.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
native='#237A76';introduced='#B66A3C'
def cut(z,f):
    v=np.sort(z.ravel())[::-1];return v[np.searchsorted(np.cumsum(v),f*v.sum())]
def hdr_bounds(grids,x,y):
    sel=np.logical_or.reduce([g>=cut(g,.95) for g in grids]);ii,jj=np.nonzero(sel)
    return [x[ii.min()],x[ii.max()],y[jj.min()],y[jj.max()]]
def bounds(items):
    br=np.asarray(items);lo=br[:,[0,2]].min(0);hi=br[:,[1,3]].max(0);pad=(hi-lo)*.14
    return (np.floor((lo[0]-pad[0])*2)/2,np.ceil((hi[0]+pad[0])*2)/2,np.floor((lo[1]-pad[1])*2)/2,np.ceil((hi[1]+pad[1])*2)/2)
fig,axs=plt.subplots(2,2,figsize=(168/25.4,5.6),sharex='row',sharey='row')
fig.subplots_adjust(left=.13,right=.97,bottom=.10,top=.79,wspace=.18,hspace=.55)
for i,kind in enumerate(['floral','climate']):
    br=bounds([hdr_bounds([d[kind+'_native'],d[kind+'_introduced']],d[kind+'_x'],d[kind+'_y']) for d in ds])
    for j,d in enumerate(ds):
        ax=axs[i,j];xx,yy=d[kind+'_x'],d[kind+'_y']
        for rr,col in [('native',native),('introduced',introduced)]:
            z=d[kind+'_'+rr];lo,hi=cut(z,.95),cut(z,.5)
            ax.contourf(xx,yy,z.T,levels=[lo,z.max()+1e-10],colors=[col],alpha=.13)
            ax.contourf(xx,yy,z.T,levels=[hi,z.max()+1e-10],colors=[col],alpha=.25)
            ax.contour(xx,yy,z.T,levels=[lo,hi],colors=col,linewidths=[1,1.8])
        ax.set(xlim=br[:2],ylim=br[2:])
        ax.set_xlabel('Head angle (SD)' if i==0 else 'Climate axis 1')
        if j==0:ax.set_ylabel('Chroma (SD)' if i==0 else 'Climate axis 2')
        val=100*summary.iloc[j]['floral_overlap' if i==0 else 'annual5_overlap']
        ax.set_title(f'({chr(97+2*i+j)})  Full overlap: {val:.1f}%',loc='left',fontsize=9,weight='bold')
for j,sp in enumerate(['$C. arvense$','$C. vulgare$']):fig.text([.32,.78][j],.918,sp,ha='center',fontsize=11)
fig.text(.13,.872,'Flower-head traits (three traits)',weight='bold',fontsize=10)
fig.text(.13,.425,'Climate (five variables)',weight='bold',fontsize=10)
fig.legend(handles=[Patch(fc=native,ec=native,alpha=.5,label='Native range'),Patch(fc=introduced,ec=introduced,alpha=.5,label='Introduced range')],loc='upper center',ncol=2,frameon=False,fontsize=9)
for ext in ('pdf','png'):fig.savefig(a.output/f'Fig4.{ext}',dpi=320,facecolor='white')
