"""Run with the directory of the two locked R3 marginal grids and r3_summary.csv."""
from pathlib import Path
import sys,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from kde_style import panel,cmap
out=Path(__file__).resolve().parent
inp=Path(sys.argv[1]) if len(sys.argv)>1 else out/'inputs'
ds=[dict(np.load(inp/f'marginal_grids_{i}.npz')) for i in range(2)]
summary=list(csv.DictReader(open(inp/'r3_summary.csv')))
rows=list(csv.DictReader(open(out.parent/'volume_summary.csv')))
ink='#162e39';native='#006f74';introduced='#b34617';purple='#68458a';grey='#e3e6eb'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'pdf.fonttype':42,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#789098','axes.linewidth':.55,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.2,'ytick.major.size':2.2,'xtick.labelsize':7.6,'ytick.labelsize':7.6})
f=plt.figure(figsize=(180/25.4,174/25.4))
def label(x,y,t,sz=8.6,**kw):return f.text(x,y,t,fontsize=sz,va='center',**kw)
def line(x,y,x2,y2,c='#c3cdd0',lw=.6,ls='-'):
    f.add_artist(Line2D([x,x2],[y,y2],color=c,lw=lw,ls=ls,transform=f.transFigure))
def rect(x,y,w,h,c):
    f.add_artist(Rectangle((x,y-h/2),w,h,facecolor=c,edgecolor='none',zorder=2.2,transform=f.transFigure))
label(.008,.973,'a',11,weight='bold')
label(.049,.973,'Introduced hypervolume within the native hypervolume',10.4,weight='bold')
label(.898,.973,'KDE overlap',8.6,ha='center',weight='bold')
rect(.026,.933,.022,.019,purple)
label(.057,.933,'Inside native',7.6)
rect(.184,.933,.022,.019,grey)
label(.215,.933,'Outside native',7.6)
L=.358;W=.452
for tick in [0,.25,.5,.75,1]:
    x=L+W*tick
    label(x,.933,f'{tick:.0%}',7.6,ha='center')
    line(x,.909,x,.746,'#d4dde0',.45)
line(.838,.95,.838,.74)
for j,r in enumerate(summary):
    nm=r['species'].replace('Cirsium ','C. ')
    assert nm==['C. arvense','C. vulgare'][j]
    label(.015,.875-.093*j,nm,9.2,weight='bold',style='italic')
    for k,space in enumerate(['climate5','floral3']):
        a=[z for z in rows if z['species']==r['species'] and z['space']==space and float(z['q'])==.95]
        assert len(a)==[3,1][k]
        frac,ov=np.mean([[float(z['introduced_in_native']),float(z['kde'])] for z in a],axis=0)
        np.testing.assert_allclose(ov,float(r[['annual5_overlap','floral_overlap'][k]]),atol=1e-7)
        y=.895-.093*j-.040*k
        label(.182,y,['Climate (5D)','Flower heads (3D)'][k],8.1)
        rect(L,y,W,.031,grey)
        rect(L,y,W*frac,.031,purple)
        label(L+W*frac-.009,y,f'{frac:.1%}',8.6,ha='right',color='white',weight='bold')
        label(.898,y,f'{ov:.1%}',9.1,ha='center')
line(.01,.719,.989,.719)
line(.03,.686,.068,.686,native,1.65)
label(.079,.686,'Native',8)
line(.182,.686,.22,.686,introduced,1.65,(0,(3.4,2)))
label(.23,.686,'Introduced',8)
label(.401,.686,'Thick 50%   Thin 95%',8)
label(.685,.686,'Shared density',8)
key=f.add_axes([.817,.678,.145,.016])
key.imshow(np.linspace(0,1,128)[None,:],aspect='auto',cmap=cmap)
key.axis('off')
for j,r in enumerate(summary):
    label(.309+.474*j,.636,r['species'].replace('Cirsium ','C. '),10.6,ha='center',style='italic',weight='bold')
    for k,kind in enumerate(['climate','floral']):
        left=.12+.474*j
        bottom=.373-.309*k
        ax=f.add_axes([left,bottom,.378,.224])
        d=ds[j];x,y=d[kind+'_x'],d[kind+'_y']
        n,i=[d[kind+'_'+key].astype(float) for key in ('native','introduced')]
        n/=n.sum();i/=i.sum()
        bounds=((-5.5,6),((-3.5,7) if j==0 else (-10,4))) if k==0 else ((-3.4,3.9),(-3.4,3.7))
        panel(ax,x,y,n,i,np.minimum(n,i),(native,introduced),bounds)
        ax.set_xlabel('Climate PC1' if k==0 else 'Head angle (SD)',labelpad=1.6)
        ax.set_ylabel('Climate PC2' if k==0 else 'Chroma (SD)',labelpad=2)
        if k==0:ax.set(xticks=[-4,-2,0,2,4],yticks=([-2,0,2,4,6] if j==0 else [-10,-8,-6,-4,-2,0,2,4]))
        else:ax.set(xticks=[-2,0,2],yticks=[-2,0,2])
        label(left-.083,bottom+.219,chr(98+2*k+j),10.6,weight='bold')
for ext,dpi in [('pdf',450),('png',200)]:
    f.savefig(out/('Fig5.'+ext),dpi=dpi)
