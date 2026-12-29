"""Display the exact locked R3 full-dimensional overlaps and corresponding 2-D density marginals."""
from pathlib import Path
import sys,json
import numpy as np,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
inp,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
ds=[dict(np.load(inp/f'marginal_grids_{i}.npz')) for i in range(2)]
summary=list(csv.DictReader(open(inp/'r3_summary.csv')))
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
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle
ink='#172f39';native='#007b7d';introduced='#d46822';shared_col='#57438c'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#87969a','axes.linewidth':.55,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2,'ytick.major.size':2,'xtick.labelsize':7.3,'ytick.labelsize':7.3})
f=plt.figure(figsize=(180/25.4,167/25.4))
def label(x,y,t,sz=8.6,**kw):f.text(x,y,t,fontsize=sz,**kw)
rec=[]
for k,(name,sub) in enumerate([('Climate','5 annual climate variables'),('Flower heads','Angle, chroma and outline')]):
    left=.102+.48*k
    label(left+.175,.955,name,12,ha='center',weight='bold')
    label(left+.175,.925,sub,8,ha='center')
handles=[Patch(facecolor=col,label=t) for col,t in zip([native,introduced,shared_col],['Higher in native range','Higher in introduced range','Shared density'])]
f.legend(handles=handles,loc='upper center',bbox_to_anchor=(.518,.913),ncol=3,frameon=False,fontsize=8,handlelength=1.45)
for j,r in enumerate(summary):
    assert (r["species"],int(r["native"]),int(r["introduced"]))==[("Cirsium arvense",45800,40479),("Cirsium vulgare",30494,43989)][j]
    y0=.815-.423*j
    label(.022,y0,r['species'].replace('Cirsium ','C. '),10.5,style='italic',weight='bold')
    label(.33,y0,f"Native range  n = {int(r['native']):,}       Introduced range  n = {int(r['introduced']):,}",7.9)
    for k,kind in enumerate(['climate','floral']):
        left=.102+.48*k
        d=ds[j]
        x,y=d[kind+'_x'],d[kind+'_y']
        n,i=[d[kind+'_'+key].astype(float) for key in ('native','introduced')]
        n/=n.sum();i/=i.sum()
        shared=np.minimum(n,i)
        full=float(r['annual5_overlap' if k==0 else 'floral_overlap'])
        rec.append(dict(species=r['species'],kind=kind,marginal_overlap=float(shared.sum()),full_overlap=full))
        ax=f.add_axes([left,y0-.251,.35,.218])
        total=np.maximum(n,i)
        np.testing.assert_allclose(total,n+i-shared,atol=1e-12)
        rgb=sum(m[:,:,None]*np.array(to_rgb(c)) for m,c in zip([n-shared,i-shared,shared],[native,introduced,shared_col]))/np.maximum(total[:,:,None],1e-20)
        alpha=(np.clip(total/.010,0,1)**.50)[:,:,None]
        rgb=1-alpha*(1-rgb)
        ax.imshow(rgb.transpose(1,0,2),origin='lower',interpolation='bicubic',extent=[x[0]-.125,x[-1]+.125,y[0]-.125,y[-1]+.125],aspect='auto')
        for z,c,ls in [(n,native,'-'),(i,introduced,(0,(4,2)))]:
            ax.contour(x,y,z.T,levels=[cut(z,.95)],colors=[c],linewidths=1,linestyles=[ls])
        ax.spines[['top','right']].set_visible(False)
        ax.set_xlabel('Climate PC1' if k==0 else 'Head angle (SD)',labelpad=1,fontsize=8)
        ax.set_ylabel('Climate PC2' if k==0 else 'Chroma (SD)',labelpad=2,fontsize=8)
        if k==0:ax.set(xlim=(-5.5,6),ylim=((-3.5,6.5) if j==0 else (-10,4)),xticks=[-4,-2,0,2,4])
        else:ax.set(xlim=(-3.4,3.6),ylim=(-3.1,3.4),xticks=[-2,0,2],yticks=[-2,0,2])
        label(left-.078,y0-.047,chr(97+2*j+k),9.5,weight='bold')
        base=y0-.368
        label(left,base+.031,'5-variable overlap' if k==0 else '3-trait overlap',8)
        label(left+.35,base+.03,f'{full:.1%}',11,ha='right',color=shared_col,weight='bold')
        for width,color in [(1,'#e5e9ed'),(full,shared_col)]:
            f.add_artist(Rectangle((left,base),.35*width,.018,transform=f.transFigure,facecolor=color,edgecolor='none'))
f.savefig(out/'Fig5.pdf',dpi=450)
f.savefig(out/'Fig5.png',dpi=450)
f.savefig(out/'Fig5.jpg',dpi=175,pil_kwargs={'quality':95})
(out/'F5_receipt.json').write_text(json.dumps(sorted(rec,key=lambda v:(v['species'],v['kind']!='floral')),indent=2)+'\n')
