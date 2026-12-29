"""Plot actual 3D HDR lattice points and unbinned centred cell ranks."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba
out=Path(__file__).resolve().parent
v=pd.read_csv(out.parent/'volume_summary.csv').query("q==.95")
orig=pd.read_csv(out.parent/'rarity'/'assoc.csv').query("scope=='main_split'").sort_values('species')
replay=pd.read_csv(out/'assoc.csv').query("scope=='main_split'").sort_values('species')
for key in ['cells','blocks','rho_within_region','p','holm2']:
    np.testing.assert_allclose(orig[key],replay[key],atol=1e-12,rtol=0)
ink='#142e3a';a='#00888a';b='#df6823';c='#64458b'
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#81949c','axes.linewidth':.55,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2.4,'ytick.major.size':2.4})
f=plt.figure(figsize=(180/25.4,191/25.4))
def txt(x,y,s,size=9,**kw):
    f.text(x,y,s,va='center',ha=kw.pop('ha','center'),color=kw.pop('color',ink),fontsize=size,**kw)
def line(x,y,u,v):
    f.add_artist(Line2D([x,u],[y,v],lw=.6,color='#cad4d7',transform=f.transFigure))
for x,t,col in [(.17,'Native only',a),(.419,'Shared',c),(.612,'Introduced only',b)]:
    f.add_artist(Rectangle((x,.958),.021,.0198,fc=col,transform=f.transFigure))
    txt(x+.030,.968,t,8.8,ha='left')
line(.018,.94,.982,.94)
line(.018,.383,.982,.383)
for y,t,dim in [(.794,'Climate','3 PCs'),(.534,'Flower heads','3 traits')]:
    txt(.011,y,t,9,weight='bold',ha='left')
    txt(.011,y-.027,dim,8,ha='left')
data=[]
for j,r in enumerate(orig.itertuples()):
    x=.342+j*.435
    txt(x,.91,r.species,10.8,style='italic',weight='bold')
    def metric(s):
        return v[(v.species==r.species)&(v.space==s)].mean(numeric_only=True)
    for i,s in enumerate(['climate3','floral3']):
        m=metric(s)
        d=np.load(out/f'{s}_{j}.npz')
        idx=np.argwhere(d['code']>0)
        z=(idx+d['origin'])*d['step']
        h=d['code'][tuple(idx.T)]
        n,t,u=(h&1).sum(),(h>>1).sum(),(h==3).sum()
        np.testing.assert_allclose([n/64,t/64,u/64,u/t,d['overlap']],[m.native_volume,m.introduced_volume,m.intersection,m.introduced_in_native,m.kde],atol=1e-9)
        lut={'scan_orientation_image_vertical_angle':'Angle','scan_corolla_lab_chroma':'Chroma','scan_capitulum_outline_aspect_ratio':'Outline'}
        labels=[lut.get(key,str(key)) for key in d['axes']]
        data.append(dict(species=r.species,space=s,labels=labels,points=np.column_stack([z,h]).tolist(),frac=m.introduced_in_native,kde=m.kde))
        top=.892-i*.262
        txt(x-.188,top-.025,chr(97+2*i+j),10.5,weight='bold')
        ax=f.add_axes([x-.188,top-.192,.376,.189])
        ax.axis('off');ax.set_aspect('equal')
        az,el=np.deg2rad([33,65])
        mat=np.array([[np.cos(az),np.sin(az),0],[-np.sin(az)*np.sin(el),np.cos(az)*np.sin(el),np.cos(el)],[np.sin(az)*np.cos(el),-np.cos(az)*np.cos(el),np.sin(el)]]).T
        xyz=z@mat;ordr=xyz[:,2].argsort()
        xx,yy=xyz[:,:2].T
        W=max(np.ptp(xx)/1.40,np.ptp(yy)/.89)
        left=xx.min()-(W*1.40-np.ptp(xx))/2-.38*W
        bottom=yy.min()-(W*.89-np.ptp(yy))/2-.05*W
        ax.set(xlim=(left,left+1.86*W),ylim=(bottom,bottom+W))
        colors=np.array([to_rgba(q,alpha) for q,alpha in [('white',0),(a,.28),(b,.28),(c,.42)]])
        ax.scatter(xx[ordr],yy[ordr],c=colors[h[ordr]],s=2.0,edgecolors='none',rasterized=True)
        base=np.array([left+.155*W,bottom+.415*W])
        for vec,lab in zip(mat,labels):
            tip=base+.27*W*vec[:2]
            ax.annotate('',xy=tip,xytext=base,arrowprops=dict(arrowstyle='->',color='#506772',lw=.7,shrinkA=0,shrinkB=0,mutation_scale=6))
            ax.text(*(tip+np.array([.055*np.sign(vec[0]) if vec[0]!=0 else -.072,.06*np.sign(vec[1])])*W),lab,fontsize=7.1,ha='center',va='center',color=ink)
        txt(x,top-.206,f'{m.introduced_in_native:.1%} contained   ·   KDE overlap {m.kde:.1%}',8.4,weight='bold')
        if i==0:
            q=metric('climate5')
            txt(x,top-.233,f'5 variables    {q.introduced_in_native:.1%} contained   ·   KDE {q.kde:.1%}',7.6,color='#455c66')
    sub=pd.read_csv(out/'points.csv').query('species==@r.species')
    st=pd.read_csv(out/'fits.csv').query('species==@r.species').iloc[0]
    assert len(sub)==r.cells==st.n
    np.testing.assert_allclose(sub.x.corr(sub.y),r.rho_within_region,atol=1e-12)
    np.testing.assert_allclose(sub.x@sub.y/(sub.x@sub.x),st.slope,atol=1e-12)
    assert sub[['x','y']].abs().max().max()<.80
    ax=f.add_axes([x-.165,.089,.33,.198])
    txt(x-.196,.319,chr(101+j),10.5,weight='bold')
    txt(x,.319,f'ρ = {st.rho:.3f}    P = {r.holm2:.3f}    n = {r.cells:,}',8.3)
    ax.axhline(0,color='#d6dee1',lw=.5,zorder=0)
    ax.axvline(0,color='#d6dee1',lw=.5,zorder=0)
    ax.scatter(sub.x*100,sub.y*100,s=4.2,c='#3f7582',alpha=.37,edgecolors='none')
    u=np.linspace(st.xmin,st.xmax,201)*100
    ax.fill_between(u,u*st.lo,u*st.hi,color=c,alpha=.20,linewidth=0)
    ax.plot(u,u*st.slope,lw=1.5,c=c)
    ax.set(xlim=(-80,80),ylim=(-80,80),xticks=[-80,-40,0,40,80],yticks=[-80,-40,0,40,80])
    if not j:ax.set_ylabel('Flower-head rarity',fontsize=8.8,color=ink,labelpad=4)
txt(.5,.358,'Rarity within introduced ranges',9.6,weight='bold')
txt(.557,.027,'Climatic rarity (regional rank deviation, percentile points)',8.8)
for ext,dpi in [('pdf',305),('png',180)]:
    f.savefig(out/('Fig5.'+ext),dpi=dpi)
if (out/'viewer.template').exists():
    (out/'Explore.html').write_text((out/'viewer.template').read_text().replace('DATA_HERE',json.dumps(data,separators=(',',':'))))
