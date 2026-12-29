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
inp,out=map(Path,sys.argv[1:3])
work=Path('work/v51-f1')
src=Path(__file__).parent
# The photo crops are illustrations only. Keep observation data separate.
from PIL import Image,ImageOps
records=json.loads((src/'photo_examples.json').read_text())
def replay():
    path=src/'build_f1.py'
    env=dict(__file__=str(path.resolve()))
    args=sys.argv
    try:
        sys.argv=['demo',str(work),str(out)]
        exec(path.read_text().split('meta=list(')[0],env)
    finally:sys.argv=args
    heads=[]
    for ex in records:
        im=ImageOps.exif_transpose(Image.open(env['source'](ex))).convert('RGB')
        heads.append(env['prep'](im,ex['measurement']['bbox'],True))
    return heads,env
heads,env=replay()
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

assert [r['taxon'] for r in records]==e['names']
r=heads[0]
assert r['angle_status']==r['chroma_status']=='usable'
raw=[r[k] for k in ['angle','chroma','ratio']]
point=(np.array(raw)-e['centers'])/e['scales']
assert np.allclose(raw,[3.281471697,63.13477707,1.263675059])
print('PHOTO',raw,point)
(out/'measurement.json').write_text(json.dumps(dict(photo=records[0],measured=env['receipt'](r),standardized=point.tolist(),taxa=e['names'],n=e['counts'],overlap=e['overlap'],climate_affinity=e['affinity'],adjusted=e['adjusted']),indent=2))
def photo(j,x,y,w,h):
    ax=f.add_axes([x,y,w,h])
    ax.imshow(heads[j]['tight'])
    ax.axis('off')
def top():
    heading(.958,'a   A flower head as a combination of three traits')
    photo(0,.038,.749,.203,.184)
    label(.14,.729,names[0],8.4,style='italic',ha='center',color=blue)
    for x,s in zip([.28,.592,.788],['Trait','Head shown','Standardized']):
        label(x,.907,s,8.7,weight='bold')
    for i,(t,v) in enumerate(zip(['Orientation','Floral chroma','Outline ratio'],[f'{raw[0]:.1f}°',f'{raw[1]:.1f} C*',f'{raw[2]:.2f}'])):
        y=.867-i*.037
        label(.28,y,t,8.6)
        label(.592,y,v,8.6)
        label(.788,y,short(point[i])+' SD',8.6,color=blue,weight='bold')
    label(.28,.747,'One point per observation, using the median for each trait.',8.0)
    heading(.679,'b   How much floral variation does '+r'$\it{C.\ heterophyllum}$'+' share with each taxon?')
    label(.045,.642,'Comparison taxon',8.1,weight='bold')
    for k,x in enumerate([.358,.564,.77]):
        label(x+.093,.642,['Orientation','Chroma','Outline ratio'][k]+' (SD)',8.1,weight='bold',ha='center')
def marginal(z,j):return z.sum(axis=tuple(h for h in range(3) if h!=j))/.25
def profiles():
    for j,y in [(1,.505),(2,.366)]:
        photo(j,.038,y-.006,.112,.117)
        label(.157,y+.083,names[j],8.2,color=orange,style='italic')
        label(.157,y+.048,f"Affinity {e['affinity'][j-1]:.2f}",7.9)
        label(.157,y+.011,f"{e['overlap'][j-1]:.1%} shared",8.5,color=ink,weight='bold')
        common=np.minimum(g[0],g[j])
        for k,x in enumerate([.358,.564,.77]):
            a=f.add_axes([x,y,.186,.108])
            m=marginal(common,k)
            np.testing.assert_allclose(m.sum()*.25,e['overlap'][j-1],atol=1e-6)
            a.fill_between(u[k],m,color=ink,alpha=.8)
            for h,col,ls in [(0,blue,'-'),(j,orange,'--')]:
                a.plot(u[k],marginal(g[h],k),color=col,ls=ls,lw=1.25)
            a.set(xlim=[(-3.6,3.6),(-3.2,5.1),(-3.1,4.6)][k],ylim=(0,1.12*max(marginal(z,k).max() for z in g)),yticks=[])
            a.spines['left'].set_visible(False)
            a.tick_params(labelsize=7)
            a.set_xticks([[-2,0,2],[-2,0,2,4],[-2,0,2,4]][k])
            if j==1:a.tick_params(labelbottom=False)
            a.plot(point[k],0,'D',ms=4,color=txt,mec='white',mew=.45,clip_on=False)
    f.legend(handles=[Line2D([],[],color=blue,label=r'$\it{C.\ heterophyllum}$'),Line2D([],[],color=orange,ls='--',label='Comparison taxon'),Patch(color=ink,label='Shared in 3D'),Line2D([],[],marker='D',color=txt,ls='none',ms=4,label='Head in a')],loc='center',bbox_to_anchor=(.5,.313),frameon=False,ncol=4,columnspacing=1.3,fontsize=7.6)
def allpairs():
    heading(.273,'c   Do taxa in similar climates share more floral variation?')
    a=f.add_axes([.115,.085,.426,.143])
    a.hexbin(d['x'],d['y']*100,gridsize=42,extent=(0,1,0,100),mincnt=1,cmap='Greys',norm=LogNorm(vmin=1))
    a.plot(d['bc'],100*d['bo'],'o-',ms=3,color=blue,lw=1.3)
    a.scatter(e['affinity'],np.array(e['overlap'])*100,s=32,facecolor='#fbd788',edgecolor='#74350c',zorder=6)
    a.set(xlim=(0,1),ylim=(0,100),yticks=[0,50,100],ylabel='Floral overlap (%)',xlabel='Climatic affinity')
    a.set_title('Observed overlap',fontsize=8.4,loc='left',weight='bold')
    a=f.add_axes([.627,.085,.328,.143])
    a.axvline(0,color='#789299',ls=':',lw=.9)
    for y,t,v,lo,hi in [(1,'All pairs  (28,920)',.03780,.02201,.05359),(0,'North America × Old World  (13,534)',.03478,.01348,.05608)]:
        a.text(-.004,y+.25,t,fontsize=7.25)
        a.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt='o',lw=1.6,color=ink,capsize=3,ms=4)
    a.set(ylim=(-.35,1.65),xlim=(-.005,.066),yticks=[],xticks=[0,.02,.04,.06],xlabel='Standardized slope (β)')
    a.set_title('Adjusted association',fontsize=8.4,loc='left',weight='bold')
    a.spines['left'].set_visible(False)

f=plt.figure(figsize=(6.62,7.74))
top();profiles();allpairs()
f.savefig(out/'Fig3.pdf')
f.savefig(out/'Fig3.jpg',dpi=165,pil_kwargs={'quality':95})
plt.close(f)
