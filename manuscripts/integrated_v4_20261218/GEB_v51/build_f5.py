"""Display the exact locked R3 full-dimensional overlaps and corresponding 2-D density marginals."""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
inp,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
ds=[dict(np.load(inp/f'marginal_grids_{i}.npz')) for i in range(2)]
summary=pd.read_csv(inp/'r3_summary.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'pdf.fonttype':42})
native='#237A76';introduced='#B66A3C'
def cut(z,q):
    v=np.sort(z.ravel())[::-1];return v[np.searchsorted(np.cumsum(v),q*v.sum())]
def bounds(typ):
    bb=[]
    for d in ds:
        x,y=d[typ+'_x'],d[typ+'_y'];a,b=[d[typ+'_'+s] for s in ('native','introduced')]
        i,j=np.nonzero((a>=cut(a,.95))|(b>=cut(b,.95)));bb.append([x[i.min()],x[i.max()],y[j.min()],y[j.max()]])
    q=np.array(bb);lo=q[:,[0,2]].min(0);hi=q[:,[1,3]].max(0);pad=.14*(hi-lo)
    return [np.floor((lo[0]-pad[0])*2)/2,np.ceil((hi[0]+pad[0])*2)/2,np.floor((lo[1]-pad[1])*2)/2,np.ceil((hi[1]+pad[1])*2)/2]
f=plt.figure(figsize=(168/25.4,6.30))
gs=f.add_gridspec(3,2,left=.182,right=.965,bottom=.132,top=.84,hspace=.81,wspace=.27,height_ratios=[.65,1,1])
rec=[]
for j,sp in enumerate(['C. arvense','C. vulgare']):
    a=f.add_subplot(gs[0,j]);r=summary.iloc[j]; vals=[r.floral_overlap,r.annual3_overlap,r.annual5_overlap]
    a.barh([2,1,0],np.array(vals)*100,color=['#285764','#b3bfc4','#788b94'],height=.53)
    for y,v in zip([2,1,0],vals):a.text(v*100+1.6,y,f'{v:.1%}',va='center',fontsize=8.5,weight='bold')
    a.set_xlim(0,112);a.set_ylim(-.6,2.6);a.set_yticks([2,1,0],['Floral (3D)','Climate (3 PCs)','Climate (5D)'] if j==0 else ['','',''])
    a.set_xticks([0,25,50,75,100],['0','25','50','75','100%']);a.tick_params(length=0,axis='y');a.tick_params(axis='x',labelsize=7.5,length=2)
    a.spines[['top','right','left']].set_visible(False);a.set_title(sp,style='italic',weight='bold',fontsize=10.5)
    for i,kind in enumerate(['floral','climate']):
        ax=f.add_subplot(gs[i+1,j]);d=ds[j];x,y=d[kind+'_x'],d[kind+'_y']
        an,ai=[d[kind+'_'+s].astype(float) for s in ('native','introduced')];an/=an.sum();ai/=ai.sum()
        shared=np.minimum(an,ai);over=float(shared.sum());mx=shared.max()
        ax.contourf(x,y,shared.T,levels=np.r_[mx*np.array([.012,.04,.12,.30,.60]),mx*1.00001],cmap='Greys',alpha=.70)
        for z,col in [(an,native),(ai,introduced)]:
            ax.contour(x,y,z.T,levels=[cut(z,.95),cut(z,.5)],colors=[col],linewidths=[1.,1.55])
        br=bounds(kind);ax.set(xlim=br[:2],ylim=br[2:]);ax.spines[['top','right']].set_visible(False)
        ax.set_xlabel('Head angle (SD)' if i==0 else 'Climate PC1')
        if j==0:ax.set_ylabel('Chroma (SD)' if i==0 else 'Climate PC2')
        ax.set_title(f'{chr(97+i*2+j)}  Displayed 2D overlap: {over:.1%}',loc='left',pad=5,fontsize=8.6,weight='bold')
        rec.append(dict(species=r.species,kind=kind,marginal_overlap=over,full_overlap=float(r.floral_overlap if i==0 else r.annual5_overlap)))
f.text(.182,.97,'Full-dimensional density overlap',weight='bold',fontsize=10.5)
f.text(.182,.929,'Native versus introduced range',fontsize=8.6,color='#395663')
f.legend(handles=[Line2D([0],[0],color=native,lw=1.6,label='Native'),Line2D([0],[0],color=introduced,lw=1.6,label='Introduced'),Patch(facecolor='#a3a3a3',label='Shared density')],loc='upper center',bbox_to_anchor=(.56,.035),ncol=3,frameon=False,fontsize=8.3)
f.savefig(out/'Fig5.pdf');f.savefig(out/'Fig5.png',dpi=360);plt.close(f)
(out/'F5_receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
print(rec)
