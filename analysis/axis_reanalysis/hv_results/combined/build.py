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
f=plt.figure(figsize=(180/25.4,176/25.4))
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

plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#81949c','axes.linewidth':.55,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.4,'ytick.major.size':2.4})
for x,t,col in [(.17,'Native only',a),(.417,'Shared',c),(.612,'Introduced only',b)]:
    f.add_artist(Rectangle((x,.952),.022,.0225,fc=col,transform=f.transFigure))
    txt(x+.031,.963,t,8.9,ha='left')
line(.018,.931,.982,.931)
line(.018,.428,.982,.428)
for y,t,dim in [(.799,'Climate','5 variables'),(.57,'Flower heads','3 traits')]:
    txt(.016,y,t,9.0,weight='bold',ha='left')
    txt(.016,y-.031,dim,8.0,ha='left')
for j,sp in enumerate(['Cirsium arvense','Cirsium vulgare']):
    x=.348+j*.431
    txt(x,.901,sp,10.9,style='italic',weight='bold')
    for i,space in enumerate(['climate5','floral3']):
        top=.877-i*.225
        sub=df[(df.species==sp)&(df.space==space)]
        assert len(sub)==[3,1][i]
        p,k=draw(f.add_axes([x-.155,top-.144,.31,.144]),sub)
        txt(x-.165,top-.022,chr(97+2*i+j),10.5,weight='bold')
        txt(x,top-.161,f'{p:.1%} within native space',9.4,weight='bold',color=c)
        txt(x,top-.192,f'KDE overlap  {k:.1%}',8.3)
txt(.5,.397,'Rarity within introduced ranges',10,weight='bold')
def table(name):
    return pd.read_csv(out/(name+'.csv'))
full=pd.read_csv(out.parent/'rarity'/'assoc.csv').query('scope=="main_split"').sort_values('species')
replay=table('assoc').query('scope=="main_split"').sort_values('species')
for key in ['cells','blocks','rho_within_region','p','holm2']:
    np.testing.assert_allclose(full[key],replay[key],atol=1e-12,rtol=0)
for j,r in enumerate(full.itertuples()):
    def subset(name):
        d=table(name)
        return d[d.species==r.species]
    cloud=subset('cloud')
    stats=subset('fits').iloc[0]
    group=subset('means')
    assert cloud['count'].sum()==group.n.sum()==stats.n==r.cells
    assert stats.blocks==r.blocks and abs(r.rho_within_region-stats.rho)<1e-10
    np.testing.assert_allclose([group.n@group.x,group.n@group.y],0,atol=1e-8)
    x=.348+j*.431
    ax=f.add_axes([x-.167,.099,.334,.217])
    txt(x-.198,.354,chr(101+j),10.5,weight='bold')
    txt(x,.355,f'ρ = {stats.rho:.3f}    P = {r.holm2:.3f}    n = {r.cells:,}',8.4)
    assert cloud[['i','j']].min().min()>=5 and cloud[['i','j']].max().max()<45
    ax.axhline(0,color='#becacf',lw=.5,zorder=0)
    ax.axvline(0,color='#becacf',lw=.5,zorder=0)
    ax.scatter((cloud.i+.5)*4-100,(cloud.j+.5)*4-100,s=3.5*cloud['count'],c='#78999f',alpha=.48,edgecolors='none')
    u=np.linspace(stats.xmin,stats.xmax,201)*100
    ax.fill_between(u,u*stats.lo,u*stats.hi,color=c,alpha=.16,linewidth=0)
    ax.plot(u,u*stats.slope,lw=1.65,c=c)
    ax.scatter(group.x*100,group.y*100,s=18,c=ink,edgecolor='white',linewidth=.6,zorder=5)
    ax.set(xlim=(-80,80),ylim=(-80,80),xticks=[-80,-40,0,40,80],yticks=[-80,-40,0,40,80])
    if not j:
        ax.set_ylabel('Flower-head rarity',fontsize=8.8,color=ink,labelpad=3)
txt(.557,.033,'Climatic rarity (regional rank deviation, percentile points)',8.8)
for ext,dpi in [('pdf',450),('png',300)]:
    f.savefig(out/('Fig5.'+ext),dpi=dpi)
