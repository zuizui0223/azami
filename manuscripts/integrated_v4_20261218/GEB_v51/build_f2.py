"""Split the verified v42 Fig1 into independent methods and sampling figures.
R1/R2/R3 figures are relabelled by exact byte copies; no numerical refit.
"""
import argparse
from pathlib import Path
import shutil,json
import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Patch
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm,LinearSegmentedColormap
import pandas as pd
import numpy as np

def split_method(prior,out):
    with fitz.open(prior/"Fig1_method_preview.pdf") as src:
        p=src[0]
        assert "(a) From field photographs" in p.get_text()
        # Remove only the former combined-figure panel header; retain artwork,
        # example values, outline geometry, and vector labels.
        clip=fitz.Rect(0,18,p.rect.width,p.rect.height)
        doc=fitz.open()
        page=doc.new_page(width=clip.width,height=clip.height)
        page.show_pdf_page(page.rect,src,0,clip=clip)
        doc.save(out/"Fig1.pdf",garbage=4,deflate=True)
        page.get_pixmap(matrix=fitz.Matrix(320/72,320/72),alpha=False).save(out/"Fig1.png")
        doc.close()

def sampling(r1,r3,landfile,out):
    native=pd.read_csv(r1/'native_map.csv')
    cells=pd.read_csv(r3/'focal_range_cells_5deg.csv')
    totals=pd.read_csv(r3/'focal_range_totals.csv')
    counts=pd.read_csv(r1/'r1_axis_overlap.csv').iloc[0]
    assert totals.observations.sum()==160762 and counts.records==157493
    assert native.records.sum()==157379
    assert (cells.records>=5).all() and not cells.duplicated(['species','range_state','lat_bin','lon_bin']).any()
    assert cells.groupby(['species','range_state']).records.sum().to_dict()==totals.set_index(['species','range_state']).mapped_observations.to_dict()
    land=json.loads(landfile.read_text())['parts']
    expected=totals.set_index(['species','range_state']).observations.to_dict()
    colors={'native':'#237A76','introduced':'#B66A3C'}
    cos30=np.cos(np.deg2rad(30));lim=180*cos30;ylim=np.rad2deg(1)/cos30
    def proj(xy):
        xy=np.asarray(xy,float)
        return np.column_stack((xy[:,0]*cos30,np.rad2deg(np.sin(np.deg2rad(xy[:,1])))/cos30))
    def base(ax):
        ax.set(xlim=(-lim,lim),ylim=(-ylim,ylim));ax.set_aspect('equal');ax.set_facecolor('#F7FAFA')
        for pt in land:ax.add_patch(Polygon(proj(pt),facecolor='#EBEEEE',edgecolor='#C4C8C9',lw=.2,zorder=0))
        ax.set_xticks(np.array([-120,0,120])*cos30,['120°W','0°','120°E'],fontsize=8)
        ax.set_yticks(proj([[0,-60],[0,0],[0,60]])[:,1],['60°S','0°','60°N'],fontsize=8)
        ax.tick_params(length=1,pad=1);ax.grid(alpha=.3,lw=.3,zorder=0)
        for spine in ax.spines.values():spine.set_visible(False)
        L=5000/111.31949*cos30;x0=-L/2;y=-ylim+9
        ax.plot([x0,x0+L],[y,y],color='#283B43',lw=1.2,zorder=8)
        ax.text(x0+L/2,y+4,'5,000 km',ha='center',fontsize=7,color='#283B43',zorder=8)
    def box(lon,lat):return [[lon,lat],[lon+5,lat],[lon+5,lat+5],[lon,lat+5]]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'savefig.facecolor':'white'})
    f=plt.figure(figsize=(168/25.4,5.55))
    f.text(.045,.975,'(a) Native sampling across Cirsium',weight='bold',fontsize=10)
    f.text(.045,.93,'R1: 241 taxa · 157,493 observations (157,379 mapped)',weight='bold',fontsize=9,color='#284957')
    f.text(.045,.896,'R2 subset: 63 taxa · 7,112 taxon–cells · 153,527 observations',fontsize=8.5,color='#284957')
    ax=f.add_axes([.13,.51,.76,.345]);base(ax)
    polys=[Polygon(proj(box(-180+5*r.lon_bin,-90+5*r.lat_bin))) for r in native.itertuples()]
    pc=PatchCollection(polys,cmap=LinearSegmentedColormap.from_list('counts',['#DBE6E8','#284957']),norm=LogNorm(5,max(native.records.max(),5000)),linewidth=0,zorder=3)
    pc.set_array(native.records.to_numpy());ax.add_collection(pc)
    cb=f.add_axes([.30,.446,.42,.020]);b=f.colorbar(pc,cax=cb,orientation='horizontal',ticks=[5,50,500,5000]);b.set_ticklabels(['5','50','500','5k']);b.ax.tick_params(labelsize=8,length=1,pad=1)
    f.text(.51,.390,'Observations per 5° cell',ha='center',fontsize=8)
    for i,sp in enumerate(['Cirsium arvense','Cirsium vulgare']):
        x=.045+i*.48
        f.text(x,.350,f"({chr(98+i)}) "+r"$\it{"+sp.replace(' ',r'\ ')+"}$",weight='bold',fontsize=10)
        f.text(x,.315,f"R3: {expected[sp,'native']:,} native · {expected[sp,'introduced']:,} introduced",fontsize=8)
        ax=f.add_axes([x+.045,.072,.405,.203]);base(ax)
        for (la,lo),g in cells[cells.species==sp].groupby(['lat_bin','lon_bin']):
            lon=-180+5*lo;lat=-90+5*la;states=set(g.range_state)
            if len(states)==2:
                ax.add_patch(Polygon(proj([[lon,lat],[lon+5,lat],[lon+5,lat+5]]),facecolor=colors['native'],edgecolor='none',zorder=3))
                ax.add_patch(Polygon(proj([[lon+5,lat],[lon+5,lat+5],[lon,lat+5]]),facecolor=colors['introduced'],edgecolor='none',zorder=3))
            else:ax.add_patch(Polygon(proj(box(lon,lat)),facecolor=colors[next(iter(states))],edgecolor='none',zorder=3))
    f.legend(handles=[Patch(facecolor=colors['native'],label='Native'),Patch(facecolor=colors['introduced'],label='Introduced')],loc='lower center',bbox_to_anchor=(.5,.002),ncol=2,frameon=False,fontsize=9)
    f.savefig(out/'Fig2.pdf');f.savefig(out/'Fig2.png',dpi=320);plt.close(f)

def main():
    ap=argparse.ArgumentParser()
    for key in ('prior','out','r1','r3','land'):ap.add_argument('--'+key,type=Path,required=True)
    a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    split_method(a.prior,a.out);sampling(a.r1,a.r3,a.land,a.out)
    for old,new in [(2,3),(3,4),(4,5)]:
        for ext in ('pdf','png'):
            shutil.copyfile(a.prior/f'Fig{old}.{ext}',a.out/f'Fig{new}.{ext}')
            assert (a.prior/f'Fig{old}.{ext}').read_bytes()==(a.out/f'Fig{new}.{ext}').read_bytes()

if __name__=='__main__':main()
