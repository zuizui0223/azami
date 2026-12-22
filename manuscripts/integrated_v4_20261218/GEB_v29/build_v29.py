"""Build revised figures from prior verified v28 and aggregate v29 replay outputs."""
from pathlib import Path
import json, csv, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.collections import PatchCollection
from matplotlib.patches import Polygon, Ellipse, Rectangle, Patch
from matplotlib.lines import Line2D
from PIL import Image
import fitz
from docx import Document
from docx.shared import Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from pathlib import Path
root=Path(__file__).resolve().parent
src=root/'inputs';out=root/'output';out.mkdir(exist_ok=True)
native='#237A76';introduced='#B66A3C';navy='#284957';purple='#78568B';grey='#767F83'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'axes.titlesize':10,'pdf.fonttype':42,'savefig.dpi':300})
def save(f,n):
    f.savefig(out/f'Fig{n}.pdf',facecolor='white')
    f.savefig(out/f'Fig{n}.png',facecolor='white',dpi=300)
    plt.close(f)
def cut(a,f):
    v=np.sort(a.ravel())[::-1];return v[np.searchsorted(np.cumsum(v),f*v.sum())]
def hdr_bounds(grids,x,y,mass=.95):
    sel=np.logical_or.reduce([g>=cut(g,mass) for g in grids])
    ii,jj=np.nonzero(sel)
    return [x[ii.min()],x[ii.max()],y[jj.min()],y[jj.max()]]
def common_bounds(items):
    br=np.asarray(items); lo=br[:,[0,2]].min(0);hi=br[:,[1,3]].max(0)
    pad=(hi-lo)*.14
    return (np.floor((lo[0]-pad[0])*2)/2,np.ceil((hi[0]+pad[0])*2)/2,np.floor((lo[1]-pad[1])*2)/2,np.ceil((hi[1]+pad[1])*2)/2)
def panel(ax,s):ax.set_title(s,loc='left',fontweight='bold')
def cmap(color):return LinearSegmentedColormap.from_list('', ['#E5E8E8',color])
# Fig. 1: real archived photo and maps; two explicitly range-coded reference panels.
def fig1():
    import hashlib
    assert hashlib.sha256((src/'photo_source.png').read_bytes()).hexdigest()=='834e10fb4c32e133988fbcbe6cb98c8ce7d5cedc9941593a31a58adc3b318855'
    im=Image.open(src/'photo_source.png').convert('RGB')
    land=json.loads((src/'land.json').read_text())['parts']
    old=pd.read_csv(src/'map_cells.csv');old=old[old.panel=='a']
    maps=pd.read_csv(src/'map_range_cells.csv')
    totals=pd.read_csv(src/'map_reference_totals.csv').set_index('range_state').reference_records
    assert totals.sum()==144178 and set(totals.index)=={'native','introduced'}
    assert old.records.sum()==153738 and maps.records.min()>=5
    f=plt.figure(figsize=(7.5,6.5))
    f.text(.055,.97,'(a) From field photographs to continuous floral traits',weight='bold',fontsize=12)
    crops=[(270,625,595,895),(129,1260,612,1950),(1693,1260,2176,1950),(2475,1260,2958,1950)]
    names=['Head detection','Image-referenced angle','Corolla chroma','Projected outline']
    vals=['Detector box','0.7°','C* = 33.3','Ratio = 1.59']
    for j,(crop,n,v) in enumerate(zip(crops,names,vals)):
        x=.055+j*.235
        a=f.add_axes([x,.625,.195,.255]);a.imshow(im.crop(crop));a.axis('off')
        if j in [1,2,3]:a.add_patch(Rectangle((0,.90),.105,.10,transform=a.transAxes,facecolor='white',edgecolor='none',zorder=4))
        if j==1:a.annotate('',xy=(.06,.92),xytext=(.06,.50),xycoords='axes fraction',arrowprops=dict(arrowstyle='-|>',lw=1.5,color='white'),zorder=5)
        f.text(x+.0975,.9,n,ha='center',weight='bold',fontsize=9)
        f.text(x+.0975,.59,v,ha='center',fontsize=10,color=navy)
    f.text(.1525,.555,'C. pannonicum',ha='center',style='italic',fontsize=9)
    f.text(.5,.515,'Head measurements → observation medians → trait distributions',ha='center',weight='bold',color=navy,fontsize=10)
    f.text(.055,.46,'(b) Native regional analysis',weight='bold',fontsize=10)
    f.text(.375,.46,'(c) Focal species: reference coverage by range',weight='bold',fontsize=10)
    cos30=np.cos(np.deg2rad(30))
    def proj(xy):
        xy=np.asarray(xy,float);return np.column_stack((xy[:,0]*cos30,np.rad2deg(np.sin(np.deg2rad(xy[:,1])))/cos30))
    lim=180*cos30;ylim=np.rad2deg(1)/cos30
    norm=LogNorm(5,max(5000,old.records.max(),maps.records.max()))
    for j,(rows,title,n,col) in enumerate([(old,'63 taxa',153843,navy),(maps[maps.range_state=='native'],'Native',int(totals.native),native),(maps[maps.range_state=='introduced'],'Introduced',int(totals.introduced),introduced)]):
        x=.055+j*.32
        f.text(x,.413,title,fontsize=9,weight='bold',color=col);f.text(x,.385,f'{n:,} records',fontsize=8)
        a=f.add_axes([x,.19,.285,.175]);a.set(xlim=(-lim,lim),ylim=(-ylim,ylim));a.set_aspect('equal');a.set_facecolor('#F7FAFA')
        for pt in land:a.add_patch(Polygon(proj(pt),facecolor='#EBEEEE',edgecolor='#C4C8C9',lw=.25))
        polys=[]
        for rr in rows.itertuples():
            lon=-180+5*rr.lon_bin;lat=-90+5*rr.lat_bin
            polys.append(Polygon(proj([[lon,lat],[lon+5,lat],[lon+5,lat+5],[lon,lat+5]])))
        pc=PatchCollection(polys,cmap=cmap(col),norm=norm,linewidth=0);pc.set_array(rows.records.to_numpy());a.add_collection(pc)
        a.set_xticks(np.array([-120,0,120])*cos30,['120°W','0°','120°E'],fontsize=6)
        a.set_yticks(proj([[0,-60],[0,0],[0,60]])[:,1],['60°S','0°','60°N'],fontsize=6)
        a.tick_params(length=1,pad=1,labelleft=j==0);a.grid(alpha=.3,lw=.3)
        for spine in a.spines.values():spine.set_visible(False)
        x0=-lim+23;y0=-ylim+16;length=5000/111.195*cos30
        a.plot([x0,x0+length],[y0,y0],color=navy,lw=1)
        if j==0:a.text(x0+length/2,y0+4,'5,000 km',ha='center',fontsize=6)
        cb=f.add_axes([x+.035,.14,.215,.013]);b=f.colorbar(pc,cax=cb,orientation='horizontal',ticks=[5,50,500,5000]);b.set_ticks([5,50,500,5000]);b.set_ticklabels(['5','50','500','5k']);b.ax.tick_params(labelsize=7,length=1,pad=1)
    f.text(.5,.085,'5° cell counts (cells with <5 omitted)',ha='center',fontsize=8)
    f.text(.5,.057,'Intertaxon: 157,822 observations · 242 taxa · 29,161 pairs',ha='center',weight='bold',fontsize=10,color=navy)
    f.text(.5,.02,'Focal species: 161,089 analysed observations',ha='center',fontsize=9,color=navy)
    save(f,1)
def fig2():
    # Preserve actual hexbin vector from v28. Add coefficient in a clear label and
    # a separate logarithmic count strip using authenticated bin counts.
    b=pd.read_csv(src/'r1_all_pair_bins.csv');assert b.n.sum()==29161
    f,a=plt.subplots(figsize=(6.604,1.2));f.subplots_adjust(left=.092,right=.833,bottom=.28,top=.88)
    a.bar(np.arange(.05,1,.1),b.n,width=.085,color='#9DAAAD');a.set_yscale('log');a.set_xlim(0,1);a.set_ylim(15,50000)
    a.set_xticks(np.arange(0,1.01,.2));a.set_xticklabels([]);a.set_yticks([100,1000,10000],['100','1k','10k']);a.set_ylabel('Pairs / bin',fontsize=8)
    a.tick_params(labelsize=7);f.savefig(out/'bin_counts.pdf');plt.close(f)
    with fitz.open(src/'r1_all_pairs.pdf') as top,fitz.open(src/'variance_panel.pdf') as bottom,fitz.open(out/'bin_counts.pdf') as strip:
        w=top[0].rect.width;h=top[0].rect.height;bh=bottom[0].rect.height;sh=strip[0].rect.height
        doc=fitz.open();pg=doc.new_page(width=w,height=h+bh+sh+28)
        pg.insert_text((8,12),'(a)',fontsize=10,fontname='hebo')
        pg.show_pdf_page(fitz.Rect(0,14,w,h+14),top,0)
        # Position just below the plot legend, on the low-density upper right.
        pg.draw_rect(fitz.Rect(222,51,385,66),color=None,fill=(1,1,1),overlay=True)
        pg.insert_text((226,62),'Adjusted beta = 0.037 [0.020, 0.055]',fontsize=8,fontname='helv',color=(.15,.27,.33))
        pg.show_pdf_page(fitz.Rect(0,h+14,w,h+14+sh),strip,0)
        pg.show_pdf_page(fitz.Rect(0,h+sh+14,w,h+sh+14+bh),bottom,0)
        doc.save(out/'Fig2.pdf');pg.get_pixmap(matrix=fitz.Matrix(300/72,300/72),alpha=False).save(out/'Fig2.png')
    (out/'bin_counts.pdf').unlink()
def fig3():
    d=pd.read_csv(src/'r2_partial_bins.csv')
    rel=[('annual_rain','Annual rainfall','Head angle',.117065,.004679,.229450,navy),('radiation','Solar radiation','Head angle',-.190036,-.343041,-.037030,navy),('precipitation_seasonality','Rainfall seasonality','Corolla chroma',.205943,.089850,.322036,purple)]
    f,axs=plt.subplots(1,3,figsize=(7.5,3.8),sharey=True)
    f.subplots_adjust(left=.17,right=.98,bottom=.21,top=.80,wspace=.26)
    mx=np.ceil(max(abs(d.climate.min()),abs(d.climate.max()))*5)/5
    edge=max(max(abs(d[d.axis==k].climate.min()),abs(d[d.axis==k].climate.max()))*max(abs(lo),abs(hi)) for k,_,_,_,lo,hi,_ in rel)
    ym=np.ceil((max(abs(d.partial_residual).max(),edge)+.035)*10)/10
    for j,(a,(key,ttl,trait,b,lo,hi,col)) in enumerate(zip(axs,rel)):
        t=d[d.axis==key].sort_values('climate');assert len(t)>=5
        np.testing.assert_allclose(t.beta,b,rtol=0,atol=1e-6)
        x=np.linspace(t.climate.min(),t.climate.max(),100)
        a.axhline(0,color='#CCCCCC',lw=.8);a.axvline(0,color='#CCCCCC',lw=.8,ls=':')
        a.fill_between(x,np.minimum(x*lo,x*hi),np.maximum(x*lo,x*hi),color=col,alpha=.18)
        a.plot(x,x*b,color=col,lw=2)
        a.scatter(t.climate,t.partial_residual,s=24,facecolor='white',edgecolor=col,lw=1.4,zorder=4)
        panel(a,f'({chr(97+j)}) {ttl}');a.text(.04,.97,trait,transform=a.transAxes,va='top',color=col,weight='bold',fontsize=9)
        a.text(.04,.86,f'β = {b:+.3f}',transform=a.transAxes,va='top',fontsize=8)
        a.set(xlim=(-mx,mx),ylim=(-ym,ym))
    axs[0].set_ylabel('Partial trait change (SD)')
    f.text(.009,.695,'More\ndownward',fontsize=6.5,ha='left',color=navy)
    f.text(.009,.29,'More\nupward',fontsize=6.5,ha='left',color=navy)
    # Simple directional head silhouettes, not photos or extra measurements.
    for y,dy in [(.62,-.017),(.25,.017)]:
        f.add_artist(Line2D([.038,.038],[y-dy,y],transform=f.transFigure,lw=1.5,color='#54704C'))
        f.add_artist(Ellipse((.038,y+dy*.35),.018,.023,transform=f.transFigure,facecolor='#54704C',edgecolor=navy,lw=.5))
        for dx in [-.006,-.003,0,.003,.006]:f.add_artist(Line2D([.038+dx,.038+dx*1.3],[y+dy*.65,y+dy*1.15],transform=f.transFigure,color=purple,lw=1.4))
    f.text(.56,.935,'Regional climatic gradients within native thistles',ha='center',weight='bold',fontsize=12)
    f.text(.56,.12,'Climate (SD; centered within sampled taxon)',ha='center')
    f.legend(handles=[Line2D([],[],marker='o',markerfacecolor='white',markeredgecolor=navy,color='none',label='Weighted mean partial residual'),Line2D([],[],color=navy,label='Adopted coefficient'),Patch(color=navy,alpha=.18,label='Pointwise 95% interval')],loc='lower center',ncol=3,fontsize=8,frameon=False)
    save(f,3)
def grid_data():
    return [dict(np.load(src/f'marginal_grids_{j}.npz')) for j in range(2)]
def fig4(ds):
    f,axs=plt.subplots(2,2,figsize=(7.5,6.4),sharex='row',sharey='row')
    f.subplots_adjust(left=.13,right=.96,bottom=.11,top=.85,wspace=.2,hspace=.35)
    for i,kind in enumerate(['floral','climate']):
        br=common_bounds([hdr_bounds([d[kind+'_native'],d[kind+'_introduced']],d[kind+'_x'],d[kind+'_y']) for d in ds])
        for j,d in enumerate(ds):
            ax=axs[i,j];xx,yy=d[kind+'_x'],d[kind+'_y']
            for rr,col in [('native',native),('introduced',introduced)]:
                z=d[kind+'_'+rr];lo,hi=cut(z,.95),cut(z,.5)
                ax.contourf(xx,yy,z.T,levels=[lo,z.max()+1e-10],colors=[col],alpha=.13)
                ax.contourf(xx,yy,z.T,levels=[hi,z.max()+1e-10],colors=[col],alpha=.25)
                ax.contour(xx,yy,z.T,levels=[lo,hi],colors=col,linewidths=[1,1.8])
            ax.set(xlim=br[:2],ylim=br[2:])
            ax.set_xlabel('Image angle (standardized)' if i==0 else 'Native climate PC1')
            if j==0:ax.set_ylabel('Corolla chroma (standardized)' if i==0 else 'Native climate PC2')
            title=('$C. arvense$' if j==0 else '$C. vulgare$')+'\n'+f"3D floral overlap = {[.955,.938][j]:.3f}" if i==0 else f"5D annual overlap = {[.084,.109][j]:.3f}"
            panel(ax,f'({chr(97+2*i+j)}) {title}')
    f.legend(handles=[Patch(facecolor=native,edgecolor=native,alpha=.5,label='Native'),Patch(facecolor=introduced,edgecolor=introduced,alpha=.5,label='Introduced')],loc='upper center',ncol=2,frameon=False,fontsize=10)
    f.text(.5,.022,'Marginal 50% and 95% density regions; overlap refers to full-dimensional spaces.',ha='center',fontsize=8)
    save(f,4)
def fig5(ds):
    f=plt.figure(figsize=(7.5,6.8));gs=f.add_gridspec(2,2,height_ratios=[.72,1.1],left=.15,right=.95,bottom=.20,top=.93,hspace=.64,wspace=.24)
    a=f.add_subplot(gs[0,:]);a.axvline(0,color='#9CA3A4',lw=1,ls='--')
    for j,(v,ran) in enumerate([([-14.3,-10.5],[-12.4,-9.3]),([.9,8.7],[7.2,9.6])]):
        a.plot(v,[j,j],color=navy,lw=1.8);a.scatter(v[0],j,s=52,fc='white',ec=navy,zorder=4)
        a.errorbar(v[1],j,xerr=[[v[1]-ran[0]],[ran[1]-v[1]]],fmt='o',color=navy,capsize=3,zorder=5)
        for k,z in enumerate(v):a.text(z,j+(.19 if k==0 else -.19),f'{z:+.1f}%',ha='center',va='center',fontsize=9,color=navy)
    a.set(yticks=[0,1],yticklabels=['$C. arvense$','$C. vulgare$'],ylim=(1.5,-.5),xlim=(-19,14),xlabel='Climate volume: introduced vs native (%)')
    panel(a,'(a) Climatic breadth after availability matching')
    a.legend(handles=[Line2D([],[],marker='o',mfc='white',mec=navy,color='none',label='Whole species'),Line2D([],[],marker='o',color=navy,ls='none',label='Matched forms (numerical batch range)')],loc='upper center',bbox_to_anchor=(.5,-.22),ncol=2,frameon=False,fontsize=8)
    br=common_bounds([hdr_bounds([d['floral_native'],d['floral_introduced']],d['floral_x'],d['floral_y']) for d in ds])
    diffs=[(d['floral_introduced']-d['floral_native'])/((d['floral_x'][1]-d['floral_x'][0])*(d['floral_y'][1]-d['floral_y'][0])) for d in ds]
    vmax=max(np.abs(z).max() for z in diffs)
    cm=LinearSegmentedColormap.from_list('difference',[native,'#F8F8F8',introduced])
    axs=[]
    for j,(d,z) in enumerate(zip(ds,diffs)):
        ax=f.add_subplot(gs[1,j],sharey=axs[0] if j else None);axs.append(ax)
        xx,yy=d['floral_x'],d['floral_y'];p,q=d['floral_native'],d['floral_introduced']
        pc=ax.pcolormesh(xx,yy,z.T,shading='auto',cmap=cm,norm=TwoSlopeNorm(vcenter=0,vmin=-vmax,vmax=vmax))
        shared=(p>=cut(p,.95))&(q>=cut(q,.95))
        ax.contour(xx,yy,shared.T.astype(float),levels=[.5],colors=navy,linewidths=1.2,linestyles='--')
        ax.set(xlim=br[:2],ylim=br[2:],xlabel='Image angle (standardized)')
        if j==0:ax.set_ylabel('Corolla chroma (standardized)')
        else:ax.tick_params(labelleft=False)
        ax.set_title(f'({chr(98+j)}) '+('$C. arvense$' if j==0 else '$C. vulgare$'),loc='left',weight='bold',pad=23)
        ax.text(0,1.015,f'{[83.8,89.2][j]:.1f}% of absolute change in shared 3D region',transform=ax.transAxes,va='bottom',fontsize=8)
    cax=f.add_axes([.29,.10,.45,.018]);cb=f.colorbar(pc,cax=cax,orientation='horizontal');cb.ax.tick_params(labelsize=7)
    f.text(.515,.047,'Native excess ← Density difference (introduced − native) → Introduced excess',ha='center',fontsize=8)
    f.text(.515,.015,'Dashed: intersection of marginal 95% floral regions',ha='center',fontsize=8,color=navy)
    save(f,5)
def docx():
    d=Document(src/'Cirsium_GEB_v28_Main.docx')
    caps={
    1:"Figure 1. Photographic phenotyping and global geographical sampling of Cirsium. (a) Archived example of C. pannonicum; photo © Bobo-X, CC BY 4.0 (https://www.inaturalist.org/photos/532420148; https://creativecommons.org/licenses/by/4.0/), cropped and annotated; arrow shows the image reference, not a calibrated gravity axis. Angle, CIELAB chroma and projected outline ratio are extracted from photographs without physical calibration. Usable heads are aggregated to observation medians. (b) Native regional analysis (153,843 observations, 63 taxa). (c) Native and introduced focal-species reference coverage (144,178 observer–cell records before complete-trait filtering; 161,089 observations in the final analytical cohort). Maps show counts ≥5 per 5° cell on a Lambert cylindrical equal-area projection (standard parallel 30°; scale bar refers to the equator); Natural Earth land. The native intertaxon analysis includes 157,822 observations from 242 taxa.",
    2:"Figure 2. Climatic affinity and shared floral variation. (a) All 29,161 native Cirsium taxon pairs worldwide. Hexagons show pair counts on a logarithmic colour scale, and points show mean three-dimensional floral-density overlap within intervals of five-dimensional climate affinity. The count strip shows support by climate-affinity bin. The adjusted coefficient and 95% interval are from the adopted model (Table S4.1), not the descriptive binned line. (b) Percentage of standardized observed variance occurring within taxa among 242 taxa, multivariate and by trait.",
    3:"Figure 3. Regional climatic gradients in floral traits within native Cirsium worldwide. Open points are weighted mean partial residuals from sampled 1° taxon–cell medians, centered within each taxon and draw and binned by weighted climate decile. The original equal-pair/equal-draw weights are retained. Lines show the adopted standardized partial coefficients (β), adjusting for the other four annual climatic variables, and shading propagates conditional pointwise 95% coefficient intervals. Larger angle indicates more downward image-referenced presentation. SD = standard deviation. Estimates at 5° are in Table S4.2.",
    4:"Figure 4. Floral distributions of Cirsium arvense and C. vulgare persist across contrasting climates in their global native and introduced ranges. (a,b) Marginal density regions of image-referenced angle and chroma; outline is integrated out of the original three-dimensional floral kernel density estimate. (c,d) Marginal density in the first two native climate principal components (PCs), smoothed using bandwidth 0.5 on a 0.25 grid. Darker inner and lighter outer regions enclose 50% and 95% of marginal density, respectively; axes within each row share display limits. Overlap values refer to full three-dimensional floral and five-dimensional annual climatic spaces. Each species uses its own standardization and climate axes. Seasonal overlap and reciprocal coverage are reported in the text and Appendix S2.",
    5:"Figure 5. Climatic breadth and redistribution of familiar heads of Cirsium arvense and C. vulgare across global native and introduced ranges. (a) Percentage change in five-dimensional 95% climate volume (100 × [introduced/native ratio − 1]) after full-range availability matching, for the whole species (open) and matched floral combinations (filled). Bars show the numerical range across three integration batches for matched forms, not sampling uncertainty. (b,c) Introduced minus native marginal floral probability density per standardized angle × chroma unit (outline integrated out; common colour scale), with the intersection of marginal 95% density regions shown by a dashed contour. The percentages refer to the integrated absolute density difference within the shared full three-dimensional floral region, rather than the two-dimensional display."
    }
    p=list(d.paragraphs)
    for par in p:
        for r in par.runs:
            if 'Fig. 5b)' in r.text:r.text=r.text.replace('Fig. 5b)','Fig. 5b,c)')
    assert any('Fig. 5b,c)' in par.text for par in p)
    for i in range(1,6):
        k=next(j for j,x in enumerate(p) if x.text==f'Figure {i}')
        p[k+1].clear();p[k+1].alignment=WD_ALIGN_PARAGRAPH.CENTER;p[k+1].add_run().add_picture(str(out/f'Fig{i}.png'),width=Inches(6.2 if i!=2 else 5.7))
        par=p[k+2];par.runs[0].text=caps[i]
        for r in par.runs[1:]:r.text=''
    for rid,rel in list(d.part.rels.items()):
        if rel.reltype.endswith('/image') and not d.part.element.xpath(f'.//*[@r:embed="{rid}"]'):d.part.drop_rel(rid)
    d.save(out/'Cirsium_GEB_v29_Main.docx')
if __name__=='__main__':
    fig1();fig2();fig3();ds=grid_data();fig4(ds);fig5(ds);docx()
