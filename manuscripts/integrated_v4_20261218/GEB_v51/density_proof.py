"""Display the locked floral and climatic KDEs, without re-estimating bandwidths."""
from pathlib import Path
import json,sys
import numpy as np,pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
inp,out=map(Path,sys.argv[1:])
src=Path(__file__).parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.size':3,'ytick.major.size':3,'text.color':'#182e3b'})
blue,orange,ink='#007e92','#d76820','#522e6d'
def save(f,i):
    f.savefig(out/f'Fig{i}.pdf')
    f.savefig(out/f'Fig{i}.png',dpi=350)
    plt.close(f)
def cut(z,q):
    s=np.sort(z.ravel())[::-1]
    return s[np.searchsorted(s.cumsum(),q*s.sum())]
def density(ax,x,y,a,b):
    a,b=a/a.sum(),b/b.sum()
    s=np.minimum(a,b)
    w=np.stack([a-s,b-s,s],axis=-1)
    total=w.sum(-1)
    shade=w@np.array(list(map(to_rgb,[blue,orange,ink])))/np.maximum(total[...,None],1e-30)
    rgb=1-(1-shade)*(total[...,None]/total.max())**.55
    dx,dy=np.diff(x).mean()/2,np.diff(y).mean()/2
    ax.imshow(rgb.transpose(1,0,2),origin='lower',extent=(x[0]-dx,x[-1]+dx,y[0]-dy,y[-1]+dy),aspect='auto',interpolation='bilinear')
    for z,c,ls in [(a,blue,'-'),(b,orange,'--')]:
        ax.contour(x,y,z.T,[cut(z,.95)],colors=[c],linestyles=[ls],linewidths=1.12)
    i,j=np.nonzero((a>=cut(a,.95))|(b>=cut(b,.95)))
    return np.array([x[i.min()],x[i.max()],y[j.min()],y[j.max()]])
def limits(ext):
    q=np.array(ext)
    lo=q[:,::2].min(0);hi=q[:,1::2].max(0)
    pad=.09*(hi-lo)
    return dict(xlim=(lo[0]-pad[0],hi[0]+pad[0]),ylim=(lo[1]-pad[1],hi[1]+pad[1]))
def key(f,labels,y):
    f.legend(handles=[Line2D([],[],color=blue,lw=2,label=labels[0]),Line2D([],[],color=orange,lw=2,ls='--',label=labels[1]),Patch(color=ink,label='Shared density')],loc='center',bbox_to_anchor=(.52,y),ncol=3,frameon=False,fontsize=8.6)
def heading(f,x,y,s):
    f.text(x,y,s,weight='bold',fontsize=10.6)
f=plt.figure(figsize=(6.62,6.05))
r=json.loads((src/'F3_receipt.json').read_text())
d=np.load(inp/'display.npz')
x,y=d['hx'],d['hy']
assert len(x)==r['pairs']
assert np.isclose(np.minimum(*d['m']).sum(),r['overlap_2d'])
heading(f,.11,.955,'a   Floral resemblance across 28,920 taxon pairs')
ax=f.add_axes([.11,.575,.73,.33])
h=ax.hexbin(x,y*100,gridsize=52,extent=(0,1,0,100),mincnt=1,cmap='Greys',norm=LogNorm(vmin=1))
cb=f.colorbar(h,cax=f.add_axes([.865,.575,.019,.33]))
cb.set_label('Pairs per hexagon',fontsize=8)
ax.plot(d['bc'],d['bo']*100,'o-',color='#007e92',lw=1.7,ms=4.4,label='Observed bin means')
ax.scatter(r['climate_affinity'],100*r['overlap_3d'],facecolor='#ffc65c',edgecolor='#823d13',s=48,marker='D',zorder=6,label='Pair shown in b')
ax.set(xlabel='Climatic affinity',ylabel='Three-trait overlap (%)',xlim=(0,1),ylim=(0,100))
ax.legend(loc='lower right',fontsize=8,frameon=False)
heading(f,.11,.441,'b   One pair in trait space')
a=f.add_axes([.11,.154,.36,.24])
bb=density(a,d['X'],d['Y'],*d['m'])
a.set(**limits([bb]),xlabel='Head angle (SD)',ylabel='Chroma (SD)')
heading(f,.57,.441,'c   Adjusted change')
a=f.add_axes([.57,.223,.37,.115])
v,l,h=r['adjusted_effect_locked']
a.axvline(0,color='.65',lw=.8,ls=':')
a.errorbar(v,.5,xerr=[[v-l],[h-v]],fmt='o',color=blue,capsize=4,lw=2)
a.set(yticks=[],ylim=(0,1),xlim=(-.5,8),xticks=[0,2,4,6,8],xlabel='Percentage points')
a.spines['left'].set_visible(False)
f.text(.57,.377,'Climatic affinity from 0 to 0.9',fontsize=8.6)
f.text(.57,.338,f'+{v:.1f} pp   (95% interval {l:.1f}–{h:.1f})',weight='bold',fontsize=8.7)
key(f,[r'$C.\ undulatum$',r'$C.\ drummondii$'],.038)
save(f,3)

f=plt.figure(figsize=(6.62,6.38))
rs=json.loads((src/'F5_receipt.json').read_text())
ds=[dict(np.load(inp/f'marginal_grids_{j}.npz')) for j in range(2)]
for j,name in enumerate(['C. arvense','C. vulgare']):
    f.text(.315+j*.44,.96,name,style='italic',weight='bold',ha='center',fontsize=11)
key(f,['Native','Introduced'],.91)
for k,kind in enumerate(['climate','floral']):
    axes=[];ext=[]
    for j,d in enumerate(ds):
        a=f.add_axes([.125+.44*j,.595-.352*k,.378,.23])
        x,y=d[kind+'_x'],d[kind+'_y']
        z,b=[d[kind+'_'+s].astype(float) for s in ['native','introduced']]
        rec=rs[2*j+1-k]
        assert rec['kind']==kind and np.isclose(np.minimum(z/z.sum(),b/b.sum()).sum(),rec['marginal_overlap'])
        ext.append(density(a,x,y,z,b))
        a.set_xlabel(['Climate PC1','Head angle (SD)'][k])
        if j==0:a.set_ylabel(['Climate PC2','Chroma (SD)'][k])
        axes.append(a)
        a.set_title(chr(97+j+2*k)+'   '+['Climate','Flower heads'][k],loc='left',weight='bold',fontsize=9.5)
    for a in axes:a.set(**limits(ext))
for j in range(2):
    a=f.add_axes([.125+j*.44,.068,.378,.078])
    vals=[rs[2*j+1]['full_overlap']*100,rs[2*j]['full_overlap']*100]
    a.hlines(.5,0,100,color='#d2dadd',lw=2,zorder=0)
    for value,lab in zip(vals,['Climate','Floral']):
        a.scatter(value,.5,c=ink,s=35)
        a.text(value,.83,f'{value:.1f}%',ha='center',weight='bold')
        a.text(value,.09,lab,ha='center',fontsize=8.5)
    a.set(xlim=(-5,105),ylim=(0,1))
    a.set_axis_off()
f.text(.535,.024,'Native–introduced overlap across five climate variables or three traits',ha='center',fontsize=9,weight='bold')
save(f,5)
