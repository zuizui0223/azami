"""R1 figure alternatives. Project the pointwise minimum AFTER taking it in 3D."""
from pathlib import Path
import sys,json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import LogNorm,to_rgb
inp,out=map(Path,sys.argv[1:])
out.mkdir(exist_ok=True,parents=True)
d=np.load(inp/'r1_display.npz')
e=json.loads((inp/'example.json').read_text())
g=d['grid']
u=[(np.arange(n)+lo)*.25 for n,lo in zip(g.shape[1:],d['lo'])]
names=[s.replace('Cirsium ','C. ') for s in e['names']]
blue,orange,ink,txt='#007784','#bf5518','#694685','#172e3d'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.size':2.5,'ytick.major.size':2.5,'text.color':txt,'axes.labelcolor':txt})
def label(x,y,t,sz=8,**kw):f.text(x,y,t,fontsize=sz,**kw)
def heading(y,t):label(.045,y,t,10.6,weight='bold')
def short(x):return f'{x:+.2f}'.replace('-','−')
def top():
    heading(.955,'a   One observation gives one point in three-trait space')
    label(.045,.91,names[0],9,style='italic',color=blue)
    label(.045,.869,'Observed value')
    label(.045,.83,'Standardized value')
    for x,t,v,z in zip([.394,.625,.86],['Head angle','Chroma','Outline ratio'],[f"{e['raw'][0]:.1f}°",f"{e['raw'][1]:.1f} C*",f"{e['raw'][2]:.2f} L/W"],e['standardized']):
        label(x,.91,t,8.6,weight='bold',ha='center')
        label(x,.869,v,9,ha='center')
        label(x,.83,short(z)+' SD',8.8,ha='center',weight='bold',color=blue)
    heading(.767,'b   How much of the three-trait distribution is shared?')
def marginal(z,j):return z.sum(axis=tuple(h for h in range(3) if h!=j))/.25
def interval(j):
    m=np.stack([marginal(z,j) for z in g])
    p=u[j][m.max(0)>.005*m.max()]
    return p.min()-.1,p.max()+.1
def match(j,x,y,ha='left'):
    label(x,y,names[0],8.5,style='italic',color=blue,ha=ha)
    label(x,y-.032,names[j],8.5,style='italic',color=orange,ha=ha)
    label(x,y-.075,f"Climate affinity {e['affinity'][j-1]:.2f}",7.8,ha=ha)
    label(x,y-.11,f"{e['overlap'][j-1]:.1%} shared",9,weight='bold',color=ink,ha=ha)
def profiles():
    for j,y in [(1,.578),(2,.402)]:
        match(j,.045,y+.112)
        common=np.minimum(g[0],g[j])
        for k,x in enumerate([.29,.522,.754]):
            a=f.add_axes([x,y,.209,.122])
            m=marginal(common,k)
            np.testing.assert_allclose(m.sum()*.25,e['overlap'][j-1],atol=1e-6)
            a.fill_between(u[k],m,color=ink,alpha=.78)
            for h,col,ls in [(0,blue,'-'),(j,orange,'--')]:
                a.plot(u[k],marginal(g[h],k),color=col,ls=ls,lw=1.35)
            a.set(xlim=interval(k),ylim=(0,1.14*max(marginal(z,k).max() for z in g)),yticks=[])
            a.spines['left'].set_visible(False)
            a.tick_params(labelsize=7.2)
            a.locator_params(axis='x',nbins=4,integer=True)
            if j==1:
                a.set_title(['Head angle','Chroma','Outline ratio'][k]+' (SD)',fontsize=8.2)
                a.tick_params(labelbottom=False)
                xx=e['standardized'][k]
                a.plot(xx,0,'D',ms=4.5,color=txt,mec='white',mew=.55,clip_on=False)
    label(.045,.355,'◆  Observation in a',7.7)
    label(.33,.355,'Purple area = shared probability across all three traits',7.8,color=ink,weight='bold')
def maps():
    for j,xx in [(1,.115),(2,.56)]:
        a=f.add_axes([xx,.448,.388,.232])
        a0,b=g[0],g[j]
        s=np.minimum(a0,b)
        w=np.stack([(a0-s).sum(2),(b-s).sum(2),s.sum(2)],axis=-1)
        np.testing.assert_allclose(w[:,:,2].sum(),e['overlap'][j-1],atol=1e-6)
        t=w.sum(-1)
        shade=w@np.array(list(map(to_rgb,[blue,orange,ink])))/np.maximum(t[...,None],1e-30)
        rgb=1-(1-shade)*(t[...,None]/t.max())**.57
        a.imshow(rgb.transpose(1,0,2),origin='lower',extent=[u[0][0]-.125,u[0][-1]+.125,u[1][0]-.125,u[1][-1]+.125],aspect='auto',interpolation='bilinear')
        for q,c,ls in [(a0,blue,'-'),(b,orange,'--')]:
            v=q.sum(2);p=np.sort(v.ravel())[::-1]
            a.contour(u[0],u[1],v.T,[p[np.searchsorted(p.cumsum(),.95)]],colors=[c],linestyles=[ls],linewidths=1.1)
        a.scatter(*e['standardized'][:2],marker='D',s=23,color=txt,edgecolor='white',linewidth=.8)
        a.set(xlim=interval(0),ylim=interval(1),xlabel='Head angle (SD)')
        if j==1:a.set_ylabel('Chroma (SD)')
        label(xx,.719,names[0],8,style='italic',color=blue)
        label(xx+.195,.719,names[j],8,style='italic',color=orange)
        label(xx,.692,f"Climate affinity {e['affinity'][j-1]:.2f}    •    {e['overlap'][j-1]:.1%} shared",8.1,weight='bold')
    label(.095,.355,'◆  Observation in a',7.7)
    label(.4,.355,'Purple = shared three-trait density',8,color=ink,weight='bold')
def allpairs():
    heading(.306,'c   Floral overlap across all 28,920 taxon pairs')
    a=f.add_axes([.115,.094,.695,.177])
    h=a.hexbin(d['x'],d['y']*100,gridsize=52,extent=(0,1,0,100),mincnt=1,cmap='Greys',norm=LogNorm(vmin=1))
    cb=f.colorbar(h,cax=f.add_axes([.837,.094,.016,.177]))
    cb.set_label('Pairs per hexagon',fontsize=7.5)
    a.plot(d['bc'],100*d['bo'],'o-',ms=3.5,color=blue,lw=1.6,label='Observed means')
    a.scatter(e['affinity'],np.array(e['overlap'])*100,s=36,facecolor='#fbd788',edgecolor='#74350c',zorder=6,label='Examples in b')
    a.set(xlim=(0,1),ylim=(0,100),yticks=[0,25,50,75,100],ylabel='Floral overlap (%)')
    a.legend(loc='lower right',fontsize=7,frameon=False,ncol=2,columnspacing=1,handlelength=1.4)
    label(.115,.03,'Less similar',7.6)
    label(.465,.03,'Climatic affinity',8.5,weight='bold',ha='center')
    label(.81,.03,'More similar',7.6,ha='right')
for kind,method in [('profiles',profiles),('maps',maps)]:
    f=plt.figure(figsize=(6.62,7.62))
    top();method();allpairs()
    f.savefig(out/f'F3_{kind}.pdf')
    f.savefig(out/f'F3_{kind}.jpg',dpi=165,pil_kwargs={'quality':95})
    plt.close(f)
(out/'example.json').write_text(json.dumps(e,indent=2))
