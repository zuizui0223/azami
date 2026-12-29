from pathlib import Path
import json
import numpy as np
import pandas as pd
from matplotlib.patches import Polygon,Patch
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm,LinearSegmentedColormap
def maps(f,r1,r3,source,y0=0,h=.63):
    native=pd.read_csv(r1/'native_map.csv')
    cells=pd.read_csv(r3/'focal_range_cells_5deg.csv')
    totals=pd.read_csv(r3/'focal_range_totals.csv')
    counts=pd.read_csv(r1/'r1_axis_overlap.csv').iloc[0]
    assert totals.observations.sum()==160762 and counts.records==157493
    assert (cells.records>=5).all() and not cells.duplicated(['species','range_state','lat_bin','lon_bin']).any()
    assert cells.groupby(['species','range_state']).records.sum().to_dict()==totals.set_index(['species','range_state']).mapped_observations.to_dict()
    land=json.loads((source/'natural_earth_110m_land_outline.json').read_text())['parts']
    expected=totals.set_index(['species','range_state']).observations.to_dict()
    colors={'native':'#237A76','introduced':'#B66A3C'}
    cos30=np.cos(np.deg2rad(30));lim=180*cos30;ylim=np.rad2deg(1)/cos30
    def proj(xy):
        xy=np.asarray(xy,float)
        return np.column_stack((xy[:,0]*cos30,np.rad2deg(np.sin(np.deg2rad(xy[:,1])))/cos30))
    def base(ax,labels=True):
        ax.set(xlim=(-lim,lim),ylim=(-ylim,ylim));ax.set_aspect('equal');ax.set_facecolor('#F7FAFA')
        for pt in land:ax.add_patch(Polygon(proj(pt),facecolor='#EBEEEE',edgecolor='#C4C8C9',lw=.2,zorder=0))
        ax.set_xticks(np.array([-120,0,120])*cos30,['120°W','0°','120°E'],fontsize=8)
        ax.set_yticks(proj([[0,-60],[0,0],[0,60]])[:,1],['60°S','0°','60°N'],fontsize=8)
        ax.tick_params(length=1,pad=1,labelleft=labels);ax.grid(alpha=.3,lw=.3,zorder=0)
        for spine in ax.spines.values():spine.set_visible(False)
        L=5000/111.31949*cos30;x0=-L/2;y=-ylim+9
        ax.plot([x0,x0+L],[y,y],color='#283B43',lw=1.2,zorder=8)
        ax.text(x0+L/2,y+4,'5,000 km',ha='center',fontsize=7,color='#283B43',zorder=8)
    def box(lon,lat):return [[lon,lat],[lon+5,lat],[lon+5,lat+5],[lon,lat+5]]
    def pos(x,y,w,hh):return [x,y0+y*h,w,hh*h]
    f.text(.045,y0+.98*h,'(b) Native sampling',weight='bold',fontsize=10)
    f.text(.045,y0+.94*h,f'{int(counts.taxa):,} taxa · {int(counts.records):,} observations',weight='bold',fontsize=9,color='#284957')
    ax=f.add_axes(pos(.13,.56,.76,.36));base(ax)
    polys=[Polygon(proj(box(-180+5*r.lon_bin,-90+5*r.lat_bin))) for r in native.itertuples()]
    pc=PatchCollection(polys,cmap=LinearSegmentedColormap.from_list('counts',['#DBE6E8','#284957']),norm=LogNorm(5,max(native.records.max(),5000)),linewidth=0,zorder=3)
    pc.set_array(native.records.to_numpy());ax.add_collection(pc)
    cb=f.add_axes(pos(.30,.50,.42,.022));b=f.colorbar(pc,cax=cb,orientation='horizontal',ticks=[5,50,500,5000]);b.set_ticklabels(['5','50','500','5k']);b.ax.tick_params(labelsize=8,length=1,pad=1)
    f.text(.51,y0+.43*h,'Observations per 5° cell',ha='center',fontsize=8)
    for i,sp in enumerate(['Cirsium arvense','Cirsium vulgare']):
        x=.045+i*.48
        f.text(x,y0+.375*h,f"({chr(99+i)}) "+r"$\it{"+sp.replace(' ',r'\ ')+"}$",weight='bold',fontsize=10)
        f.text(x,y0+.333*h,f"{expected[sp,'native']:,} native · {expected[sp,'introduced']:,} introduced",fontsize=8)
        ax=f.add_axes(pos(x+.045,.085,.405,.222));base(ax)
        for (la,lo),g in cells[cells.species==sp].groupby(['lat_bin','lon_bin']):
            lon=-180+5*lo;lat=-90+5*la;states=set(g.range_state)
            if len(states)==2:
                ax.add_patch(Polygon(proj([[lon,lat],[lon+5,lat],[lon+5,lat+5]]),facecolor=colors['native'],edgecolor='none',zorder=3))
                ax.add_patch(Polygon(proj([[lon+5,lat],[lon+5,lat+5],[lon,lat+5]]),facecolor=colors['introduced'],edgecolor='none',zorder=3))
            else:ax.add_patch(Polygon(proj(box(lon,lat)),facecolor=colors[next(iter(states))],edgecolor='none',zorder=3))
    f.legend(handles=[Patch(facecolor=colors['native'],label='Native'),Patch(facecolor=colors['introduced'],label='Introduced')],loc='lower center',bbox_to_anchor=(.5,y0+.003*h),ncol=2,frameon=False,fontsize=9)
