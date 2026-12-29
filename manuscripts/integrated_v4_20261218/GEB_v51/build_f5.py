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
from kde_style import panel,cmap
ink='#152e39';native='#006f74';introduced='#b34617'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#789098','axes.linewidth':.55,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.2,'ytick.major.size':2.2,'xtick.labelsize':7.6,'ytick.labelsize':7.6})
f=plt.figure(figsize=(180/25.4,155/25.4))
def label(x,y,t,sz=8.6,**kw):f.text(x,y,t,fontsize=sz,**kw)
rec=[]
for x0,title in zip([.264,.748],['Climate','Flower heads']):
    label(x0,.959,title,11.6,weight='bold',ha='center')
handles=[Line2D([0],[0],color=native,lw=1.5,label='Native range'),Line2D([0],[0],color=introduced,lw=1.5,ls=(0,(3.4,2)),label='Introduced range')]
f.legend(handles=handles,loc='center left',bbox_to_anchor=(.018,.911),ncol=2,frameon=False,fontsize=8.3,columnspacing=1.0)
label(.442,.903,'Thick 50%   Thin 95%',7.9)
label(.686,.903,'Shared density',7.9)

key=f.add_axes([.827,.903,.132,.017])
key.imshow(np.linspace(0,1,128)[None,:],aspect='auto',cmap=cmap)
key.axis('off')

for j,r in enumerate(summary):
    top=.84-.434*j
    label(.023,top+.006,r['species'].replace('Cirsium ','C. '),10.8,style='italic',weight='bold')
    label(.29,top+.006,f"Native  n = {int(r['native']):,}       Introduced  n = {int(r['introduced']):,}",8.1)
    for k,kind in enumerate(['climate','floral']):
        left=.096+.484*k
        d=ds[j];x,y=d[kind+'_x'],d[kind+'_y']
        n,i=[d[kind+'_'+key].astype(float) for key in ('native','introduced')]
        n/=n.sum();i/=i.sum()
        full=float(r['annual5_overlap' if k==0 else 'floral_overlap'])
        shared=np.minimum(n,i)
        rec.append(dict(species=r['species'],kind=kind,marginal_overlap=float(shared.sum()),full_overlap=full))
        ax=f.add_axes([left,top-.319,.367,.248])
        bounds=((-5.5,6),((-3.5,7) if j==0 else (-10,4))) if k==0 else ((-3.4,3.9),(-3.4,3.7))
        panel(ax,x,y,n,i,shared,(native,introduced),bounds)
        ax.set_xlabel('Climate PC1' if k==0 else 'Head angle (SD)',labelpad=1.6)
        ax.set_ylabel('Climate PC2' if k==0 else 'Chroma (SD)',labelpad=2)
        if k==0:ax.set(xticks=[-4,-2,0,2,4],yticks=([-2,0,2,4,6] if j==0 else [-10,-8,-6,-4,-2,0,2,4]))
        else:ax.set(xticks=[-2,0,2],yticks=[-2,0,2])
        label(left-.082,top-.05,chr(97+2*j+k),10,weight='bold')
        label(left,top-.05,'5-variable overlap' if k==0 else '3-trait overlap',8.8)
        label(left+.365,top-.05,f'{full:.1%}',11,weight='bold',ha='right')
f.savefig(out/'Fig5.pdf',dpi=450)
f.savefig(out/'Fig5.png',dpi=450)
f.savefig(out/'Fig5.jpg',dpi=175,pil_kwargs={'quality':95})
(out/'F5_receipt.json').write_text(json.dumps(sorted(rec,key=lambda v:(v['species'],v['kind']!='floral')),indent=2)+'\n')
