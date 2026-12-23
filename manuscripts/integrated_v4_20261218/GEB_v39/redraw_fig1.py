"""Compose verified native sampling + two species-specific range maps at 5 degrees."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Patch
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm,LinearSegmentedColormap
h=Path(__file__).resolve().parent
src=h.parent/'GEB_v38'/'Fig1.pdf'
if not src.exists():src=h.parent/'v38'/'Fig1.pdf'
landfile=h/'land.json'
if not landfile.exists():landfile=h.parents[2]/'legacy/v3/reproducibility/figures/source/natural_earth_110m_land_outline.json'
land=json.loads(landfile.read_text())['parts']
native=pd.read_csv(h/'native_map.csv')
cells=pd.read_csv(h/'focal_range_cells_5deg.csv')
totals=pd.read_csv(h/'focal_range_totals.csv')
assert totals.observations.sum()==161089
expected={('Cirsium arvense','native'):45875,('Cirsium arvense','introduced'):40577,('Cirsium vulgare','native'):30560,('Cirsium vulgare','introduced'):44077}
assert totals.set_index(['species','range_state']).observations.to_dict()==expected
assert (cells.records>=5).all() and not cells.duplicated(['species','range_state','lat_bin','lon_bin']).any()
assert cells.groupby(['species','range_state']).records.sum().to_dict()==totals.set_index(['species','range_state']).mapped_observations.to_dict()
colors={'native':'#237A76','introduced':'#B66A3C'}
cos30=np.cos(np.deg2rad(30));lim=180*cos30;ylim=np.rad2deg(1)/cos30
def proj(xy):
    xy=np.asarray(xy,float)
    return np.column_stack((xy[:,0]*cos30,np.rad2deg(np.sin(np.deg2rad(xy[:,1])))/cos30))
def base(a,labels=True):
    a.set(xlim=(-lim,lim),ylim=(-ylim,ylim));a.set_aspect('equal');a.set_facecolor('#F7FAFA')
    for pt in land:a.add_patch(Polygon(proj(pt),facecolor='#EBEEEE',edgecolor='#C4C8C9',lw=.2,zorder=0))
    a.set_xticks(np.array([-120,0,120])*cos30,['120°W','0°','120°E'],fontsize=8)
    a.set_yticks(proj([[0,-60],[0,0],[0,60]])[:,1],['60°S','0°','60°N'],fontsize=8)
    a.tick_params(length=1,pad=1,labelleft=labels);a.grid(alpha=.3,lw=.3,zorder=0)
    for spine in a.spines.values():spine.set_visible(False)
    x0=-lim+10;y0=-ylim+11;L=5000/111.31949*cos30
    a.plot([x0,x0+L],[y0,y0],color='#283B43',lw=1.2,zorder=8)
    a.text(x0+L/2,y0+4,'5,000 km',ha='center',fontsize=8,color='#283B43',zorder=8)
def box(lon,lat):return [[lon,lat],[lon+5,lat],[lon+5,lat+5],[lon,lat+5]]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42})
w=476.22046; height=346
f=plt.figure(figsize=(w/72,height/72))
f.text(.055,.972,'(b) Native sampling',weight='bold',fontsize=10)
f.text(.055,.935,'242 taxa · 157,822 observations',weight='bold',fontsize=9,color='#284957')
a=f.add_axes([.13,.57,.76,.34]);base(a)
polys=[Polygon(proj(box(-180+5*r.lon_bin,-90+5*r.lat_bin))) for r in native.itertuples()]
pc=PatchCollection(polys,cmap=LinearSegmentedColormap.from_list('', ['#DBE6E8','#284957']),norm=LogNorm(5,max(native.records.max(),5000)),linewidth=0,zorder=3)
pc.set_array(native.records.to_numpy());a.add_collection(pc)
cb=f.add_axes([.27,.517,.46,.023]);b=f.colorbar(pc,cax=cb,orientation='horizontal',ticks=[5,50,500,5000]);b.set_ticklabels(['5','50','500','5k']);b.ax.tick_params(labelsize=8,length=1,pad=1)
f.text(.5,.452,'Observations per 5° cell',ha='center',fontsize=8)
for i,sp in enumerate(['Cirsium arvense','Cirsium vulgare']):
    x=.055+i*.48
    f.text(x,.393,f"({chr(99+i)}) "+r"$\it{"+sp.replace(' ',r'\ ')+"}$",weight='bold',fontsize=10)
    f.text(x,.354,f"{expected[sp,'native']:,} native · {expected[sp,'introduced']:,} introduced",fontsize=8)
    a=f.add_axes([x+.045,.105,.405,.22]);base(a,labels=True)
    subset=cells[cells.species==sp]
    for (la,lo),g in subset.groupby(['lat_bin','lon_bin']):
        lon=-180+5*lo;lat=-90+5*la;states=set(g.range_state)
        if len(states)==2:
            a.add_patch(Polygon(proj([[lon,lat],[lon+5,lat],[lon,lat+5]]),facecolor=colors['native'],edgecolor='none',zorder=3))
            a.add_patch(Polygon(proj([[lon+5,lat],[lon+5,lat+5],[lon,lat+5]]),facecolor=colors['introduced'],edgecolor='none',zorder=3))
        else:
            a.add_patch(Polygon(proj(box(lon,lat)),facecolor=colors[next(iter(states))],edgecolor='none',zorder=3))
f.legend(handles=[Patch(facecolor=colors['native'],label='Native'),Patch(facecolor=colors['introduced'],label='Introduced')],loc='lower center',bbox_to_anchor=(.5,.005),ncol=2,frameon=False,fontsize=9)
f.savefig(h/'maps.pdf',facecolor='white');plt.close(f)
with fitz.open(src) as original,fitz.open(h/'maps.pdf') as m:
    doc=fitz.open();p=doc.new_page(width=w,height=190+height)
    p.show_pdf_page(fitz.Rect(0,0,w,190),original,0,clip=fitz.Rect(0,0,w,190))
    p.show_pdf_page(fitz.Rect(0,190,w,190+height),m,0)
    doc.save(h/'Fig1.pdf',garbage=4,deflate=True)
    p.get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(h/'Fig1.png')
    p.get_pixmap(matrix=fitz.Matrix(2,2),alpha=False).save(h/'Fig1_preview.png')
