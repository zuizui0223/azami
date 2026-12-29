"""Area-proportional two-set diagrams of 95% KDE regions, scaled to introduced volume."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
from matplotlib.lines import Line2D
out=Path(__file__).resolve().parent
df=pd.read_csv(out.parent/'volume_summary.csv').query("q==0.95")
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42})
ink='#132d38';a='#6bbcb7';b='#f1a066';c='#654787'
f=plt.figure(figsize=(180/25.4,122/25.4))
def txt(x,y,s,size=9,**kw):
    f.text(x,y,s,va='center',ha=kw.pop('ha','center'),color=kw.pop('color',ink),fontsize=size,**kw)
def line(x,y,u,v):
    f.add_artist(Line2D([x,u],[y,v],lw=.6,color='#cad4d7',transform=f.transFigure))
def lens(d,r):
    if d<=abs(r-1):return min(1,r*r)
    if d>=r+1:return 0
    h=(d*d+r*r-1)/(2*d)
    return (r*r*np.arccos(np.clip(h/r,-1,1))+np.arccos(np.clip(d-h,-1,1))-d*np.sqrt(max(0,r*r-h*h)))/np.pi
def draw(ax,data):
    frac=data.introduced_in_native.mean()
    r=np.sqrt((data.native_volume/data.introduced_volume).mean())
    d=0 if np.isclose(frac,min(1,r*r),rtol=0,atol=1e-12) else brentq(lambda d:lens(d,r)-frac,abs(r-1),1+r)
    lo=max(-r,d-1);hi=min(r,d+1)
    chk=quad(lambda x:2*np.sqrt(max(0,min(r*r-x*x,1-(x-d)**2))),lo,hi,points=[(d*d+r*r-1)/(2*d)] if d else None)[0]/np.pi
    np.testing.assert_allclose(chk,frac,atol=1e-7)
    mid=(min(-r,d-1)+max(r,d+1))/2
    ax.set(xlim=(-1.91,1.91),ylim=(-1.10,1.10),aspect='equal')
    assert -r-mid>-1.91 and d+1-mid<1.91 and r<1.10
    ax.axis('off')
    N=Circle((-mid,0),r,fc=a,ec='none')
    I=Circle((d-mid,0),1,fc=b,ec='none')
    J=Circle((d-mid,0),1,fc=c,ec='none')
    for z in [N,I,J]:ax.add_patch(z)
    J.set_clip_path(N)
    return frac,data.kde.mean()
for x,t,col in [(.15,'Native only',a),(.405,'Shared',c),(.624,'Introduced only',b)]:
    f.add_artist(Rectangle((x,.938),.024,.0354,fc=col,transform=f.transFigure))
    txt(x+.035,.955,t,9,ha='left')
for j,t in enumerate(['Climate (5 variables)','Flower heads (3 traits)']):
    txt(.341+j*.433,.868,t,10.4,weight='bold')
line(.016,.822,.984,.822)
line(.016,.418,.984,.418)
for i,sp in enumerate(['Cirsium arvense','Cirsium vulgare']):
    top=.812-i*.404
    txt(.013,top-.163,sp.replace('Cirsium ','C. '),9.5,style='italic',weight='bold',ha='left')
    for j,space in enumerate(['climate5','floral3']):
        sub=df[(df.species==sp)&(df.space==space)]
        assert len(sub)==[3,1][j]
        x=.341+j*.433
        ax=f.add_axes([x-.212,top-.269,.424,.264])
        p,k=draw(ax,sub)
        txt(x-.192,top-.044,chr(97+i*2+j),10.6,weight='bold')
        txt(x,top-.300,f'{p:.1%} within native space',10.5,weight='bold',color=c)
        txt(x,top-.355,f'KDE overlap  {k:.1%}',8.8)
for ext,dpi in [('pdf',450),('png',235)]:
    f.savefig(out/('Fig5.'+ext),dpi=dpi)
