"""Plot empirical density marginals and unbinned centred cell ranks."""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
from matplotlib.lines import Line2D

out=Path(__file__).resolve().parent
v=pd.read_csv(out.parent/'volume_summary.csv').query("q==.95")
orig=pd.read_csv(out.parent/'rarity'/'assoc.csv').query("scope=='main_split'").sort_values('species')
replay=pd.read_csv(out.parent/'empirical'/'assoc.csv').query("scope=='main_split'").sort_values('species')
for key in ['cells','blocks','rho_within_region','p','holm2']:
    np.testing.assert_allclose(orig[key],replay[key],atol=1e-12,rtol=0)
ink='#142e3a';a='#00888a';b='#df6823';c='#64458b'
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#81949c','axes.linewidth':.55,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.4,'ytick.major.size':2.4})
f=plt.figure(figsize=(180/25.4,191/25.4))
def txt(x,y,s,size=9,**kw):
    f.text(x,y,s,va='center',ha=kw.pop('ha','center'),color=kw.pop('color',ink),fontsize=size,**kw)
def line(x,y,u,v):
    f.add_artist(Line2D([x,u],[y,v],lw=.6,color='#cad4d7',transform=f.transFigure))
source=out.parent/'empirical'
style=out.parent/'figure5'
sys.path.insert(0,str(style))
from kde_style import panel,cmap
a,b,c='#006f74','#b34617','#54427b'
def key(x,y,clr,lw,t,ls='-'):
    f.add_artist(Line2D([x,x+.042],[y,y],lw=lw,color=clr,ls=ls,transform=f.transFigure))
    txt(x+.052,y,t,8.1,ha='left')
key(.029,.970,a,1.45,'Native')
key(.18,.970,b,1.45,'Introduced',(0,(3.4,2)))
key(.385,.970,ink,1.65,'50%')
key(.51,.970,ink,.82,'95%')
txt(.655,.970,'Shared density',8.1,ha='left')
bar=f.add_axes([.791,.962,.172,.016])
bar.imshow(np.linspace(0,1,256)[None,:],aspect='auto',cmap=cmap)
bar.axis('off')
line(.018,.943,.982,.943)
line(.018,.341,.982,.341)
def density_panel(ax,j,i):
    src=np.load(style/'inputs'/f'marginal_grids_{j}.npz')
    kind=['climate','floral'][i]
    x,y,n,t=[src[kind+'_'+k].astype(float) for k in ('x','y','native','introduced')]
    n/=n.sum();t/=t.sum()
    if not i:
        x,y,n,t=y,x,n.T,t.T
        limits=((-10,7),(-5.5,6))
        ax.set_xticks([-8,-4,0,4]);ax.set_yticks([-4,-2,0,2,4])
    else:
        x,y,n,t=y,x,n.T,t.T
        limits=((-3.4,3.7),(-3.4,3.9))
        ax.set_xticks([-2,0,2]);ax.set_yticks([-2,0,2])
    shared=np.minimum(n,t)
    np.testing.assert_allclose(shared.sum(),[[.24544888796577471,.9609514973488303],[.3795477764555092,.9393793277834002]][j][i])
    panel(ax,x,y,n,t,shared,(a,b),limits)
    ax.set_xlabel(['Climate PC2','Chroma (SD)'][i],labelpad=1.7,color=ink)
    if j==0:ax.set_ylabel(['Climate PC1','Head angle (SD)'][i],labelpad=3,color=ink)
for j,r in enumerate(orig.itertuples()):
    x=.302+j*.454
    txt(x,.918,r.species,10.6,style='italic',weight='bold')
    def metric(s):
        return v[(v.species==r.species)&(v.space==s)].mean(numeric_only=True)
    for i,s in enumerate(['climate3','floral3']):
        m=metric(s)
        d=np.load(source/f'{s}_{j}.npz')
        idx=np.argwhere(d['code']>0)
        z=(idx+d['origin'])*d['step']
        h=d['code'][tuple(idx.T)]
        n,t,u=(h&1).sum(),(h>>1).sum(),(h==3).sum()
        np.testing.assert_allclose([n/64,t/64,u/64,u/t,d['overlap']],[m.native_volume,m.introduced_volume,m.intersection,m.introduced_in_native,m.kde],atol=1e-9)
        top=.883-i*.280
        txt(x-.214,top,chr(97+2*i+j),10.5,weight='bold')
        q=metric('climate5') if not i else m
        txt(x-.165,top,f'{[5,3][i]}D  {q.introduced_in_native:.1%} contained',8.6,weight='bold',color=c,ha='left')
        txt(x+.169,top,f'KDE {q.kde:.1%}',8.3,ha='right')
        ax=f.add_axes([x-.169,top-.207,.338,.186])
        density_panel(ax,j,i)
    sub=pd.read_csv(source/'points.csv').query('species==@r.species')
    st=pd.read_csv(source/'fits.csv').query('species==@r.species').iloc[0]
    assert len(sub)==r.cells==st.n
    np.testing.assert_allclose(sub.x.corr(sub.y),r.rho_within_region,atol=1e-12)
    np.testing.assert_allclose(sub.x@sub.y/(sub.x@sub.x),st.slope,atol=1e-12)
    assert sub[['x','y']].abs().max().max()<.80
    ax=f.add_axes([x-.169,.072,.338,.191])
    txt(x-.214,.289,chr(101+j),10.5,weight='bold')
    txt(x,.289,f'ρ = {st.rho:.3f}    P = {r.holm2:.3f}    n = {r.cells:,}',8.3)
    ax.axhline(0,color='#d6dee1',lw=.5,zorder=0)
    ax.axvline(0,color='#d6dee1',lw=.5,zorder=0)
    ax.scatter(sub.x*100,sub.y*100,s=3.8,c='#3f7582',alpha=.34,edgecolors='none')
    u=np.linspace(st.xmin,st.xmax,201)*100
    ax.fill_between(u,u*st.lo,u*st.hi,color=c,alpha=.20,linewidth=0)
    ax.plot(u,u*st.slope,lw=1.5,c=c)
    ax.set(xlim=(-80,80),ylim=(-80,80),xticks=[-80,-40,0,40,80],yticks=[-80,-40,0,40,80])
    if not j:ax.set_ylabel('Flower-head rarity',fontsize=8.8,color=ink,labelpad=4)
txt(.525,.319,'Rarity within introduced ranges',9.6,weight='bold')
txt(.527,.017,'Climatic rarity (regional rank deviation, percentile points)',8.8)
for ext,dpi in [('pdf',305),('png',220)]:
    f.savefig(out/('Fig5.'+ext),dpi=dpi)
