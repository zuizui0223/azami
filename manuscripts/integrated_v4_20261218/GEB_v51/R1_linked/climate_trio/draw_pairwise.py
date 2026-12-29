"""Publication plate. Run with python draw_pairwise.py grids photos output."""
import sys,json,hashlib
from pathlib import Path
from PIL import Image,ImageOps
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,LogNorm
from matplotlib.lines import Line2D
import numpy as np
inp,photos,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
e=json.loads((inp/'example.json').read_text())
stored=json.loads((Path(__file__).with_name('photo_key.json')).read_text())
d=np.load(inp/'r1_display.npz')
g=d['grid']
u=[(np.arange(n)+lo)*.25 for n,lo in zip(g.shape[1:],d['lo'])]
mu=np.array(e['centers']);sd=np.array(e['scales'])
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
hd(.97,'a   Individual observations in the native range')
records=[]
for i,(num,ph,box) in enumerate(selected):
    item=stored['records'][i]
    assert item['taxon']==e['names'][i]
    pic=item['photo']
    assert pic['license'] in ('cc-by','cc0','cc-by-sa')
    path=photos/(str(pic['pid'])+'.jpg')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==pic['sha256']
    a=ImageOps.exif_transpose(Image.open(path)).convert('RGB')
    pic=dict(pic,url=pic['url'].replace('/large.','/original.'),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    x,y,w,h=box
    assert 0<=x<x+w<=a.width and 0<=y<y+h<=a.height
    img=a.crop((x,y,x+w,y+h))
    pos=.183+.272*[0,1,2].index(i)
    ax=f.add_axes([pos,.757,.246,.164])
    ax.imshow(img);ax.axis('off')
    mark(pos+[.009,.027,.045][i],.938,i)
    txt(pos+[.031,.049,.067][i],.933,item['taxon'].replace('Cirsium ','C. '),8.8,style='italic',weight='bold',color=cols[i])
    z=np.array(item['z'])
    np.testing.assert_allclose((np.array(item['values'])-mu)/sd,z)
    for j,v in enumerate(item['values']):
        val=[f'{v:.1f}°',f'{v:.1f}',f'{v:.2f}'][j]
        txt(pos+.123,.733-.026*j,val,8.5,ha='center',weight='bold',color=cols[i])
    records.append(dict(obs=item['obs'],photo=pic,photo_count_one=item['photo_count_one'],taxon=item['taxon'],values=item['values'],z=item['z'],crop=box))
for i,s in enumerate(['Angle','Chroma (C*)','Outline (L/W)']):txt(.024,.733-.026*i,s,8.2)
assert np.allclose(g.sum((1,2,3)),1,atol=1e-6)
assert np.isclose(d['y'].mean(),.3897985171194586)
slopes=np.array([[.03779810420022913,.02201066075842792,.05358554764203034],[.03477593312499653,.013476565248648268,.05607530100134479]])
np.testing.assert_allclose(slopes[0]*90*d['y'].std()/d['x'].std(),e['adjusted'])
bins=np.minimum((10*d['x']).astype(int),9)
for a,key in [('bc','x'),('bo','y')]:
    np.testing.assert_allclose(d[a],[d[key][bins==i].mean() for i in range(10)])
hd(.636,'b   Overlap of three-trait distributions across all observations')
cm=LinearSegmentedColormap.from_list('density',['#ffffff','#e6e1ed','#b3a1cf','#76568f','#402256'])
surfaces=[np.minimum(g[i],g[j]).sum(axis=2) for i,j in pairs]
levels=np.linspace(0,np.max(surfaces)*1.001,65)
for col,k in enumerate([0,1,2]):
    i,j=pairs[k]
    x=.089+col*.314
    mark(x+.009,.603,i);mark(x+.041,.603,j)
    txt(x+.067,.598,f'{stats[k][1]:.1%} overlap',9,weight='bold')
    txt(x,.568,f'Climatic affinity  {stats[k][0]:.3f}',8.2)
    a=f.add_axes([x,.385,.259,.166])
    np.testing.assert_allclose(surfaces[k].sum(),stats[k][1],atol=1e-7)
    a.imshow(surfaces[k].T,extent=[u[0][0]-.125,u[0][-1]+.125,u[1][0]-.125,u[1][-1]+.125],origin='lower',aspect='auto',vmin=0,vmax=levels[-1],cmap=cm,interpolation='bilinear')
    for h,ls in [(i,'-'),(j,'--')]:
        m=g[h].sum(2)
        v=np.sort(m.ravel())[::-1]
        a.contour(*u[:2],m.T,levels=[v[np.searchsorted(v.cumsum(),.95*v.sum())]],colors=[cols[h]],linestyles=[ls],linewidths=1.05)
        a.scatter(*records[h]['z'][:2],s=34,marker=marks[h],facecolor=cols[h],edgecolor='white',lw=.72,zorder=4)
    a.set(xlim=(-3.4,3.5),ylim=(-3.25,5),xlabel='Angle (SD)',xticks=[-2,0,2],yticks=[-2,0,2,4])
    if not col:a.set_ylabel('Chroma (SD)')
hd(.292,'c   All 28,920 taxon pairs')
txt(.6,.292,'d   Climatic affinity and overlap',9.5,weight='bold')
a=f.add_axes([.09,.075,.434,.18])
a.hexbin(d['x'],100*d['y'],gridsize=42,extent=(0,1,0,100),mincnt=1,cmap='Greys',norm=LogNorm(vmin=1))
a.plot(d['bc'],100*d['bo'],color=teal,lw=1.5,ms=3.4,marker='o')
for k,(aff,ov) in enumerate(stats):
    a.scatter(aff,100*ov,marker='D',s=31,facecolor='#fed17b',edgecolor='#71370c',linewidth=.8,zorder=5,clip_on=False)
    a.annotate(f'{ov:.1%}',(aff,100*ov),xytext=(-27 if k==0 else 8,-14 if k==0 else (-1 if k==1 else -5)),textcoords='offset points',fontsize=7.1,weight='bold',color='#70340b',bbox=dict(facecolor='white',edgecolor='none',pad=.3,alpha=.9))
a.set(xlim=(0,1),ylim=(0,100),yticks=[0,25,50,75,100],xlabel='Climatic affinity',ylabel='Floral overlap (%)')
a=f.add_axes([.615,.075,.346,.18])
a.axvline(0,color='#94a4ac',lw=.85,ls=':')
for y,t,(v,l,h) in zip([1,0],['All pairs (28,920)','North America × Old World (13,534)'],slopes):
    a.text(-.005,y+.34,t,fontsize=7.45,bbox=dict(facecolor='white',edgecolor='none',pad=.35))
    a.errorbar(v,y,xerr=[[v-l],[h-v]],fmt='o',ms=4.7,color='#614482',capsize=3.5,lw=1.7)
a.set(ylim=(-.38,1.66),xlim=(-.005,.066),yticks=[],xticks=[0,.02,.04,.06],xlabel='Standardized slope (β)')
a.spines['left'].set_visible(False)
a.text(.5,1.06,'More overlap in similar climates →',transform=a.transAxes,ha='center',fontsize=7.5,color='#614482')
f.savefig(out/'Fig3.pdf',dpi=450)
f.savefig(out/'Fig3.png',dpi=450)
f.savefig(out/'Fig3.jpg',dpi=170,pil_kwargs={'quality':95})
(out/'checks.json').write_text(json.dumps(dict(pairwise=stats,slopes=slopes.tolist(),mean=float(d['y'].mean()),pairs=len(d['y']),bins_verified=10),indent=2))
import fitz
counts=', '.join(f'{v:,}' for v in e['counts'][:2]) + f" and {e['counts'][2]:,}"
caption=f"""Figure 3. Flower-head distributions overlap more, on average, in taxa occupying similar climates. (a) We selected two taxa with high climatic affinity and floral overlap and a third with low values for both comparisons. The first two photographs illustrate similar chroma. Values and points show trait medians across eligible heads in each multi-photo observation. Images are not to scale. (b) Distributions use {counts} observations, respectively, in the order in a. The percentages compare whole taxa, not the photographs above. Overlap is the sum of the smaller probability mass at each grid point in angle, chroma and outline, standardized across pairs for regression. Darker purple indicates more shared mass summed over outline, on a common scale. Lines enclose 95% of each taxon’s angle–chroma distribution. (c) Gold diamonds identify the pairs in b. Darker hexagons contain more pairs on a logarithmic scale. Teal points are unadjusted bin means. (d) Standardized slopes with 95% deletion intervals for all pairs and the North America–Old World subset. The full model estimated an increase of 4.8 percentage points (95% interval 2.8–6.8) from climatic affinity 0 to 0.9."""
credit=[]
for row in records:
    p=row['photo']
    who=p['credit'].split(', some rights')[0].replace('(c) ','') if p['license']!='cc0' else 'public domain'
    credit.append(f"{p['pid']} ({who}, {'CC BY 4.0' if p['license']=='cc-by' else ('CC0' if p['license']=='cc0' else 'CC BY-SA 4.0')})")
caption+='\nCropped iNaturalist photographs, left to right: '+', '.join(credit)+'. https://creativecommons.org/licenses/by/4.0/'
(out/'caption.txt').write_text(caption+'\n')
doc=fitz.open();page=doc.new_page(width=595,height=842)
plate=fitz.open(out/'Fig3.pdf')
page.show_pdf_page(plate[0].rect+(42,24,42,24),plate,0)
import matplotlib.font_manager as fm
page.insert_font(fontname='Proof',fontfile=fm.findfont('DejaVu Serif'))
assert page.insert_textbox((44,630,551,834),caption,fontsize=9.0,fontname='Proof',lineheight=1.24)>0
for licence in ['by-sa','by']:
    url=f'https://creativecommons.org/licenses/{licence}/4.0/'
    for rect in page.search_for(url):
        page.insert_link({'kind':fitz.LINK_URI,'from':rect,'uri':url})
for i,row in enumerate(records):
    x=42+plate[0].rect.width*(.183+.272*[0,1,2].index(i))
    page.insert_link({'kind':fitz.LINK_URI,'from':fitz.Rect(x,63,x+125,166),'uri':'https://www.inaturalist.org/observations/'+str(row['obs'])})
    for rect in page.search_for(str(row['photo']['pid'])):
        page.insert_link({'kind':fitz.LINK_URI,'from':rect,'uri':'https://www.inaturalist.org/photos/'+str(row['photo']['pid'])})
doc.save(out/'F3_pairwise_proof.pdf',garbage=4,deflate=True)


