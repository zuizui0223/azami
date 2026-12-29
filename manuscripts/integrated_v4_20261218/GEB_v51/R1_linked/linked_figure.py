"""Publication plate. Run with python linked_figure.py grids matches photos output."""
import sys,json,hashlib
from pathlib import Path
from PIL import Image,ImageOps
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,LogNorm
from matplotlib.lines import Line2D
import numpy as np
inp,src,photos,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
e=json.loads((inp/'example.json').read_text())
stored=json.loads((src/'F3_linked.json').read_text())
pool=dict(common=stored['shared_3d'],peak=(np.array(stored['shared_mode'])-e['centers'])/e['scales'])
d=np.load(inp/'r1_display.npz')
g=d['grid']
common=g.min(0)
u=[(np.arange(n)+lo)*.25 for n,lo in zip(g.shape[1:],d['lo'])]
mu=np.array(e['centers']);sd=np.array(e['scales'])
peak=(np.array(np.unravel_index(common.argmax(),common.shape))+d['lo'])*.25
assert np.allclose(peak,pool['peak'])
assert np.isclose(common.sum(),pool['common'])
assert len(d['x'])==28920
pairs=[(0,1),(0,2),(1,2)]
stats=[]
for i,j in pairs:
    ov=np.minimum(g[i],g[j]).sum()
    k,=np.flatnonzero(abs(d['y']-ov)<1e-12)
    stats.append((float(d['x'][k]),float(ov)))
np.testing.assert_allclose(np.array(stats[:2]).T,[e['affinity'],e['overlap']])
selected=[(i,0,item['crop']) for i,item in enumerate(stored['records'])]
ink='#152e39';teal='#006f74';rust='#b34617';indigo='#403f92'
cols=[teal,rust,indigo];marks=['o','^','s']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.1,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#6a7b82','axes.linewidth':.55,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'xtick.major.size':2.3,'ytick.major.size':2.3,'xtick.labelsize':7.4,'ytick.labelsize':7.4,'xtick.color':ink,'ytick.color':ink})
f=plt.figure(figsize=(180/25.4,209/25.4))
def txt(x,y,s,sz=8.2,**kw):f.text(x,y,s,fontsize=sz,**kw)
def hd(y,s):txt(.022,y,s,10.3,weight='bold')
def mark(x,y,i):
    f.add_artist(Line2D([x],[y],transform=f.transFigure,ls='none',marker=marks[i],ms=6,mfc=cols[i],mec='white',mew=.65))
hd(.97,'a   Flower heads from three native-range observations')
records=[]
for i,(num,ph,box) in enumerate(selected):
    item=stored['records'][i]
    assert item['taxon']==e['names'][i]
    pic=item['photo']
    assert pic['license'] in ('cc-by','cc0')
    path=photos/(str(pic['pid'])+'.jpg')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==pic['sha256']
    a=ImageOps.exif_transpose(Image.open(path)).convert('RGB')
    pic=dict(pic,url=pic['url'].replace('/large.','/original.'),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    x,y,w,h=box
    assert 0<=x<x+w<=a.width and 0<=y<y+h<=a.height
    img=a.crop((x,y,x+w,y+h))
    pos=.183+.272*i
    ax=f.add_axes([pos,.761,.246,.158])
    ax.imshow(img);ax.axis('off')
    mark(pos+.01,.938,i)
    txt(pos+.032,.933,item['taxon'].replace('Cirsium ','C. '),8.8,style='italic',weight='bold',color=cols[i])
    z=np.array(item['z'])
    np.testing.assert_allclose((np.array(item['values'])-mu)/sd,z)
    for j,v in enumerate(item['values']):
        val=[f'{v:.1f}°',f'{v:.1f}',f'{v:.2f}'][j]
        txt(pos+.123,.733-.026*j,val,8.5,ha='center',weight='bold',color=cols[i])
    records.append(dict(obs=item['obs'],photo=pic,photo_count_one=item['photo_count_one'],taxon=item['taxon'],values=item['values'],z=item['z'],crop=box))
for i,s in enumerate(['Angle','Chroma (C*)','Outline (L/W)']):txt(.024,.733-.026*i,s,8.2)
hd(.633,'b   Shared combinations of angle, chroma and outline')
mode=mu+peak*sd
txt(.024,.605,f'Peak shared density     {mode[0]:.0f}° angle     ·     {mode[1]:.1f} C*     ·     {mode[2]:.2f} L/W',8.2,color='#584073')
cmap=LinearSegmentedColormap.from_list('mass',['#ffffff','#e8e4ec','#b2a8c8','#786493','#49315f'])
for i,(j,k) in enumerate([(0,1),(0,2),(1,2)]):
    a=f.add_axes([.084+.331*i,.402,.231,.181])
    proj=common.sum(axis=3-j-k)
    np.testing.assert_allclose(proj.sum(),common.sum())
    X,Y=u[j],u[k]
    a.contourf(X,Y,proj.T,levels=np.linspace(0,proj.max()*1.001,60),cmap=cmap)
    v=np.sort(proj.ravel())[::-1];mass=v.cumsum()/v.sum()
    a.contour(X,Y,proj.T,levels=[v[np.searchsorted(mass,q)] for q in [.95,.5]],colors=['#91849f','#fff'],linewidths=[.7,.8])
    for m,row in enumerate(records):
        a.scatter(row['z'][j],row['z'][k],s=37,marker=marks[m],facecolor=cols[m],edgecolor='white',linewidth=.85,zorder=5)
    labs=['Angle (SD)','Chroma (SD)','Outline (SD)']
    a.set(xlabel=labs[j],ylabel=labs[k],xlim=(-3,3),ylim=(-3,3),xticks=[-2,0,2],yticks=[-2,0,2])
    a.set_aspect('equal',adjustable='box')
hd(.313,'c   Climatic affinity and floral overlap across 28,920 taxon pairs')
a=f.add_axes([.092,.078,.461,.196])
a.hexbin(d['x'],100*d['y'],gridsize=42,extent=(0,1,0,100),mincnt=1,cmap='Greys',norm=LogNorm(vmin=1))
a.plot(d['bc'],100*d['bo'],color=teal,lw=1.6,ms=3.6,marker='o')
for i,(aff,ov) in enumerate(stats):
    a.scatter(aff,100*ov,marker='D',s=35,facecolor='#fed17b',edgecolor='#71370c',linewidth=.9,zorder=5,clip_on=False)
    a.annotate(str(i+1),(aff,100*ov),xytext=(6,4),textcoords='offset points',fontsize=8,weight='bold',color='#7b340b',bbox=dict(facecolor='white',edgecolor='none',pad=.35,alpha=.85))
a.set(xlim=(0,1),ylim=(0,100),yticks=[0,25,50,75,100],xlabel='Climatic affinity',ylabel='Floral overlap (%)')
for x,t in [(.62,'Pair'),(.80,'Affinity'),(.929,'Overlap')]:txt(x,.254,t,8,weight='bold',ha='center')
for i,((j,k),(aff,ov)) in enumerate(zip(pairs,stats)):
    y=.211-i*.04
    txt(.61,y,str(i+1),8,weight='bold',color='#7b340b')
    mark(.659,y+.005,j);mark(.695,y+.005,k)
    txt(.80,y,f'{aff:.3f}',8.1,ha='center')
    txt(.929,y,f'{ov:.1%}',8.1,ha='center',weight='bold')
txt(.604,.077,'Adjusted change, affinity 0 to 0.9',7.8)
txt(.604,.045,'+4.8 pp  (95% interval 2.8–6.8)',8.4,weight='bold',color=teal)
f.savefig(out/'Fig3.pdf',dpi=450)
f.savefig(out/'Fig3.png',dpi=450)
f.savefig(out/'Fig3.jpg',dpi=170,pil_kwargs={'quality':95})
(out/'F3_linked.json').write_text(json.dumps(dict(records=records,pairs=stats,shared_mode=(mu+sd*peak).tolist(),shared_3d=float(common.sum()),means=mu.tolist(),sd=sd.tolist()),ensure_ascii=False,indent=2))

import fitz
caption="""Figure 3. Shared flower-head phenotypes across climates in Cirsium. (a) Each photograph comes from a native observation used in the analysis. Values are trait-specific medians across eligible heads in the observation, which may include multiple photographs. (b) Each symbol marks the same observation in three views of standardized trait space. Shading shows where all three taxa share combinations of traits. We took the smallest probability mass among the three taxa at each three-dimensional grid point and then summed over the omitted axis. Contours enclose 50% and 95% of the projected shared mass. (c) The response is the overlap of each pair’s full three-trait distributions. Darker hexagons contain more pairs on a logarithmic scale. Teal points show unadjusted bin means. Numbers link the three pairs to their climatic affinities and overlaps. The adjusted contrast in percentage points (pp) holds other covariates fixed. The interval is the 95% deletion interval."""
credit=[]
for row in records:
    p=row['photo']
    who=p['credit'].split(', some rights')[0].replace('(c) ','') if p['license']=='cc-by' else 'public domain'
    credit.append(f"{p['pid']} ({who}, {'CC BY 4.0' if p['license']=='cc-by' else 'CC0'})")
caption+='\nCropped iNaturalist photographs, left to right: '+', '.join(credit)+'. https://www.inaturalist.org/photos/ID  https://creativecommons.org/licenses/by/4.0/'
(out/'caption.txt').write_text(caption+'\n')
doc=fitz.open();page=doc.new_page(width=595,height=842)
plate=fitz.open(out/'Fig3.pdf')
page.show_pdf_page(plate[0].rect+(42,24,42,24),plate,0)
import matplotlib.font_manager as fm
page.insert_font(fontname='Proof',fontfile=fm.findfont('DejaVu Serif'))
assert page.insert_textbox((44,630,551,834),caption,fontsize=9.25,fontname='Proof',lineheight=1.24)>0
for i,row in enumerate(records):
    x=42+plate[0].rect.width*(.183+.272*i)
    page.insert_link({'kind':fitz.LINK_URI,'from':fitz.Rect(x,63,x+125,166),'uri':'https://www.inaturalist.org/observations/'+str(row['obs'])})
    for rect in page.search_for(str(row['photo']['pid'])):
        page.insert_link({'kind':fitz.LINK_URI,'from':rect,'uri':'https://www.inaturalist.org/photos/'+str(row['photo']['pid'])})
doc.save(out/'F3_linked_proof.pdf',garbage=4,deflate=True)

