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
from matplotlib.patches import Rectangle
ink='#162f3c';native='#007870';introduced='#b94e11'
aqua='#83cec5';orange='#ffc18a';purple='#a092ce';dark='#564489'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#829398','axes.linewidth':.55,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2,'ytick.major.size':2,'xtick.labelsize':7.2,'ytick.labelsize':7.2})
f=plt.figure(figsize=(180/25.4,139/25.4))
def label(x,y,t,sz=8.6,**kw):f.text(x,y,t,fontsize=sz,**kw)
rec=[]
for x0,title in zip([.207,.525,.837],['Climate space','Flower-head traits','Density overlap']):
    label(x0,.954,title,10.6,weight='bold',ha='center')
handles=[Patch(facecolor=c,label=t) for c,t in zip([aqua,orange,purple],['Native only','Introduced only','Both ranges'])]
handles.extend([Line2D([0],[0],color=native,lw=1.3,label='Native'),Line2D([0],[0],color=introduced,lw=1.3,ls='--',label='Introduced')])
label(.02,.898,'95% regions',7.9,weight='bold')
label(.607,.898,'50% cores',7.9,weight='bold')
for x0,hs in [(.139,handles[:3]),(.718,handles[3:])]:
    f.legend(handles=hs,loc='center left',bbox_to_anchor=(x0,.904),ncol=len(hs),frameon=False,fontsize=7.5,handlelength=1.45,handletextpad=.36,columnspacing=.95,borderaxespad=0)
for j,r in enumerate(summary):
    assert (r["species"],int(r["native"]),int(r["introduced"]))==[("Cirsium arvense",45800,40479),("Cirsium vulgare",30494,43989)][j]
    top=.812-.432*j
    label(.019,top+.029,r['species'].replace('Cirsium ','C. '),10,style='italic',weight='bold')
    label(.279,top+.029,f"Native  n = {int(r['native']):,}      Introduced  n = {int(r['introduced']):,}",7.8)
    for k,kind in enumerate(['climate','floral']):
        left=.086+.32*k
        d=ds[j]
        x,y=d[kind+'_x'],d[kind+'_y']
        n,i=[d[kind+'_'+key].astype(float) for key in ('native','introduced')]
        n/=n.sum();i/=i.sum()
        full=float(r['annual5_overlap' if k==0 else 'floral_overlap'])
        for z in (n,i):
            for prob in (.5,.95):
                threshold=cut(z,prob)
                assert z[z>threshold].sum()<=prob+1e-10 and z[z>=threshold].sum()>=prob-1e-10
        rec.append(dict(species=r['species'],kind=kind,marginal_overlap=float(np.minimum(n,i).sum()),full_overlap=full))
        ax=f.add_axes([left,top-.278,.242,.278])
        # Interpolate the original KDE grid for drawing only.
        xx=np.linspace(x[0],x[-1],8*(len(x)-1)+1)
        yy=np.linspace(y[0],y[-1],8*(len(y)-1)+1)
        def interp(z):
            tmp=np.array([np.interp(xx,x,v) for v in z.T])
            return np.array([np.interp(yy,y,v) for v in tmp.T]).T
        a,b=interp(n),interp(i)
        dn,di=a/cut(n,.95),b/cut(i,.95)
        for arr,c in [(dn,aqua),(di,orange),(np.minimum(dn,di),purple)]:
            ax.contourf(xx,yy,arr,levels=[1,arr.max()+1],colors=[c])
        for z,m,c,ls in [(n,a,native,'-'),(i,b,introduced,(0,(3,2)))]:
            ax.contour(xx,yy,m,levels=[cut(z,.5)],colors=['white'],linewidths=2.6,linestyles=[ls])
            ax.contour(xx,yy,m,levels=[cut(z,.5)],colors=[c],linewidths=1.25,linestyles=[ls])
        ax.spines[['top','right']].set_visible(False)
        ax.set_xlabel('Climate PC1' if k==0 else 'Head angle (SD)',labelpad=1,fontsize=8)
        ax.set_ylabel('Climate PC2' if k==0 else 'Chroma (SD)',labelpad=1,fontsize=8)
        if k==0:ax.set(xlim=(-5.5,6),ylim=((-3.5,6.5) if j==0 else (-10,4)),xticks=[-4,-2,0,2,4])
        else:ax.set(xlim=(-3.4,3.6),ylim=(-3.1,3.4),xticks=[-2,0,2],yticks=[-2,0,2])
        label(left-.069,top-.015,chr(97+3*j+k),9.2,weight='bold')
    label(.67,top-.015,chr(99+3*j),9.2,weight='bold')
    for l,(t,field) in enumerate([('Climate (5 variables)','annual5_overlap'),('Climate (3 PCs)','annual3_overlap'),('Head (3 traits)','floral_overlap')]):
        v=float(r[field]);base=top-.068-l*.098
        label(.701,base+.034,t,7.7)
        label(.977,base+.034,f'{v:.1%}',9.3,ha='right',color=dark,weight='bold')
        for width,c in [(1,'#e8ebee'),(v,dark if l!=1 else '#968ab7')]:
            f.add_artist(Rectangle((.701,base),.276*width,.021,transform=f.transFigure,facecolor=c,edgecolor='none'))
    for value in [0,50,100]:
        label(.701+.276*value/100,top-.302,str(value)+'%',7,ha='center')
f.savefig(out/'Fig5.pdf',dpi=450)
f.savefig(out/'Fig5.png',dpi=450)
f.savefig(out/'Fig5.jpg',dpi=175,pil_kwargs={'quality':95})
(out/'F5_receipt.json').write_text(json.dumps(sorted(rec,key=lambda v:(v['species'],v['kind']!='floral')),indent=2)+'\n')
