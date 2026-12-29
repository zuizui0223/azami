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
from matplotlib.colors import LinearSegmentedColormap
ink='#172e39';native='#006e79';introduced='#c54e14';gray='#ced6dc'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#879398','axes.linewidth':.5,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':2,'ytick.major.size':2,'xtick.labelsize':7.4,'ytick.labelsize':7.4})
f=plt.figure(figsize=(180/25.4,185/25.4))
def label(x,y,t,sz=8.6,**kw):f.text(x,y,t,fontsize=sz,**kw)
rec=[]
for x0,title in zip([.266,.751],['Climate','Flower heads']):
    label(x0,.966,title,11.5,weight='bold',ha='center')
styles=[(native,'-'),(introduced,(0,(3,1.7)))]
handles=[Line2D([0],[0],color=c,lw=1.65,ls=ls,label=t) for (c,ls),t in zip(styles,['Native range','Introduced range'])]
handles.append(Patch(facecolor=gray,label='Shared density'))
f.legend(handles=handles,loc='upper center',bbox_to_anchor=(.51,.959),ncol=3,frameon=False,fontsize=8.3,columnspacing=2.2)
for j,r in enumerate(summary):
    assert (int(r["native"]),int(r["introduced"]))==[(45800,40479),(30494,43989)][j]
    top=.861-.445*j
    label(.024,top+.035,r['species'].replace('Cirsium ','C. '),10.7,style='italic',weight='bold')
    label(.299,top+.035,f"Native  n = {int(r['native']):,}       Introduced  n = {int(r['introduced']):,}",8)
    for k,kind in enumerate(['climate','floral']):
        left=.088+.485*k
        d=ds[j]; x,y=d[kind+'_y'],d[kind+'_x']
        n,i=[d[kind+'_'+key].astype(float).T for key in ('native','introduced')]
        n/=n.sum();i/=i.sum()
        full=float(r['annual5_overlap' if k==0 else 'floral_overlap'])
        shared=np.minimum(n,i)
        rec.append(dict(species=r['species'],kind=kind,marginal_overlap=float(shared.sum()),full_overlap=full))
        for coord in [x,y]:np.testing.assert_allclose(np.diff(coord),.25)
        bottom=top-.34
        width=.297;height=.217
        ax=f.add_axes([left,bottom,width,height])
        above=f.add_axes([left,bottom+height+.009,width,.083],sharex=ax)
        side=f.add_axes([left+width+.008,bottom,.073,height],sharey=ax)
        xx=np.linspace(x[0],x[-1],8*(len(x)-1)+1)
        yy=np.linspace(y[0],y[-1],8*(len(y)-1)+1)
        def interp(z):
            tmp=np.array([np.interp(xx,x,v) for v in z.T])
            return np.array([np.interp(yy,y,v) for v in tmp.T]).T
        a,b=interp(n),interp(i)
        assert max(shared.ravel())<.01
        ax.imshow(interp(shared),extent=(xx[0],xx[-1],yy[0],yy[-1]),origin='lower',aspect='auto',cmap=LinearSegmentedColormap.from_list('mass',['white','#adbcc5','#62737f']),vmin=0,vmax=.01)
        for z,m,(c,ls) in zip([n,i],[a,b],styles):
            ax.contour(xx,yy,m,levels=[cut(z,.95),cut(z,.5)],colors=[c],linewidths=[.8,1.6],linestyles=[ls,ls])
        for dim,axis,vals in [(1,above,x),(0,side,y)]:
            z1,z2=n.sum(dim)/.25,i.sum(dim)/.25
            np.testing.assert_allclose([z1.sum()*.25,z2.sum()*.25],1)
            assert max(z1.max(),z2.max())<.51
            if dim:axis.fill_between(vals,0,np.minimum(z1,z2),color=gray)
            else:axis.fill_betweenx(vals,0,np.minimum(z1,z2),color=gray)
            for z,(c,ls) in zip([z1,z2],styles):
                axis.plot(*((vals,z) if dim else (z,vals)),color=c,ls=ls,lw=1.35)
            axis.axis('off')
            if dim:axis.set_ylim(0,.51)
            else:axis.set_xlim(0,.51)
        ax.spines[['top','right']].set_visible(False)
        ax.set_xlabel('Climate PC2' if k==0 else 'Chroma (SD)',labelpad=1,fontsize=8)
        ax.set_ylabel('Climate PC1' if k==0 else 'Head angle (SD)',labelpad=1,fontsize=8)
        if k==0:ax.set(ylim=(-5.5,6),xlim=((-4,8) if j==0 else (-10,4)),yticks=[-4,-2,0,2,4],xticks=([-4,-2,0,2,4,6,8] if j==0 else [-10,-8,-6,-4,-2,0,2,4]))
        else:ax.set(ylim=(-3.5,4.5),xlim=(-3.5,4.5),xticks=[-2,0,2,4],yticks=[-2,0,2,4])
        label(left-.066,top-.003,chr(97+2*j+k),10,weight='bold')
        label(left,top-.003,'5-variable overlap' if k==0 else '3-trait overlap',8.5)
        label(left+width,top-.003,f'{full:.1%}',11,weight='bold',ha='right')
f.savefig(out/'Fig5.pdf',dpi=450)
f.savefig(out/'Fig5.png',dpi=450)
f.savefig(out/'Fig5.jpg',dpi=175,pil_kwargs={'quality':95})
(out/'F5_receipt.json').write_text(json.dumps(sorted(rec,key=lambda v:(v['species'],v['kind']!='floral')),indent=2)+'\n')
