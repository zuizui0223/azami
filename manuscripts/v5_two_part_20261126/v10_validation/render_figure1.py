"""Rebuild Fig. 1 as vector count maps above the archival photographic plate.

Uses the old 510.236 × 363.6 pt journal PDF, checksum-verified Natural Earth
1:110m land, and the thresholded aggregate CSV. No record-level input is used.
"""
from pathlib import Path
import argparse,hashlib,io,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
import fitz

LAND_SHA='9e0729ee253ca7d7a5c4ae9395fb1902264c5377c52e224d13dd85010e2835d9'
COLORS=['#bbd97c','#86c283','#51ae8b','#2b948c','#167783','#16586e','#15374f']
LOWER=np.array([5,10,50,100,500,1000,5000])
LABELS=['5–9','10–49','50–99','100–499','500–999','1,000–4,999','≥5,000']

def render(cells,shore,plate,out):
    assert hashlib.sha256(shore.read_bytes()).hexdigest()==LAND_SHA
    assert hashlib.sha256(plate.read_bytes()).hexdigest()=='b56189c0d9a269f27322d457a0115888825198e684c5a02e57bfdebd32a6f462'
    land=json.loads(shore.read_bytes())
    rings=[]
    for feature in land['features']:
        geom=feature['geometry']
        polys=[geom['coordinates']] if geom['type']=='Polygon' else geom['coordinates']
        rings.extend(p[0] for p in polys)
    d=pd.read_csv(cells)
    assert set(d.panel)=={'a','b'} and d.records.min()>=5 and not d.duplicated(['panel','lat_bin','lon_bin']).any()
    assert list(d.groupby('panel').records.agg(['size','sum']).itertuples(index=False,name=None))==[(237,153738),(267,144002)]
    assert d.lat_bin.min()*5-90>=-60 and (d.lat_bin.max()+1)*5-90<=85
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none'})
    src=fitz.open(plate); original=src[0]
    W,H=original.rect.width,original.rect.height
    ht=169
    fig=plt.figure(figsize=(W/72,ht/72),facecolor='white')
    def pt(x,y,s,sz=7.5,**kw):
        return fig.text(x/W,1-y/ht,s,fontsize=sz,va='top',color='#22272b',**kw)
    for name,off,title,subtitle in [('a',11,'Native-range comparison','153,843 records across 63 taxa'),('b',261,'Two focal species','144,178 native and introduced records')]:
        width=238
        pt(off+1,9,name,10,fontweight='bold')
        pt(off+width/2,7,title,9.3,ha='center',fontweight='bold')
        pt(off+width/2,20,subtitle,8,ha='center')
        # A common longitude–latitude extent includes every displayed record.
        ax=fig.add_axes([off/W,(ht-130)/ht,width/W,96/ht],facecolor='#fcfdfe')
        ax.set_xlim(-180,180);ax.set_ylim(-60,85);ax.set_aspect('equal',adjustable='box')
        ax.add_collection(PolyCollection(rings,closed=True,facecolors='#e9ecee',edgecolors='#a0a7ac',linewidths=.23,zorder=1))
        for lon in [-120,-60,0,60,120]:ax.axvline(lon,color='#bdc4c8',lw=.28,ls=(0,(1.5,2)),zorder=2)
        for lat in [-30,0,30,60]:ax.axhline(lat,color='#bdc4c8',lw=.28,ls=(0,(1.5,2)),zorder=2)
        part=d.loc[d.panel==name]
        for z in part.itertuples(index=False):
            x=-180+5*z.lon_bin;y=-90+5*z.lat_bin
            ax.add_patch(Rectangle((x,y),5,5,facecolor=COLORS[np.searchsorted(LOWER,z.records,side='right')-1],edgecolor='none',lw=0,zorder=3))
        ax.set(xticks=[],yticks=[])
        for spine in ax.spines.values():spine.set(color='#c5cbd0',linewidth=.42)
    pt(15,142,'Records per 5° cell',7.5,fontweight='bold')
    positions=[102,144,188,234,291,349,426]
    for x,col,lab in zip(positions,COLORS,LABELS,strict=True):
        fig.add_artist(Rectangle((x/W,(ht-150)/ht),7.1/W,7.1/ht,transform=fig.transFigure,facecolor=col,edgecolor='none'))
        pt(x+9,141.7,lab,7.3)
    top=io.BytesIO();fig.savefig(top,format='pdf');plt.close(fig)
    # True redaction removes old images, map text and footer from the PDF.
    # Lower measurement graphics and their embedded original raster streams survive.
    original.add_redact_annot(fitz.Rect(0,0,W,169),fill=(1,1,1))
    original.add_redact_annot(fitz.Rect(0,337,W,H),fill=(1,1,1))
    original.apply_redactions(images=fitz.PDF_REDACT_IMAGE_REMOVE,graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_TOUCHED)
    vector=fitz.open(stream=top.getvalue(),filetype='pdf')
    original.show_pdf_page(fitz.Rect(0,0,W,ht),vector,0)
    footer=plt.figure(figsize=(W/72,25/72),facecolor='white')
    footer.text(.5,.52,r"Measurement example: $\it{Cirsium\ pannonicum}$, iNaturalist photo 532420148. © Bobo-X, CC BY 4.0.",
                ha='center',va='center',fontsize=7.4,color='#3d454b')
    footer_pdf=io.BytesIO();footer.savefig(footer_pdf,format='pdf');plt.close(footer)
    foot=fitz.open(stream=footer_pdf.getvalue(),filetype='pdf')
    original.show_pdf_page(fitz.Rect(0,H-25,W,H),foot,0)
    out.parent.mkdir(parents=True,exist_ok=True)
    src.save(out,garbage=4,deflate=True)
    src.close()
    # The original detector, outline and colour panels must decode pixel-identically.
    with fitz.open(plate) as a,fitz.open(out) as b:
        clip=fitz.Rect(0,169,W,337)
        assert a[0].get_pixmap(clip=clip,matrix=fitz.Matrix(2,2)).samples==b[0].get_pixmap(clip=clip,matrix=fitz.Matrix(2,2)).samples
        assert 'archived record-density' not in b[0].get_text()
        assert str(532420148) in b[0].get_text()
        assert len(b[0].get_image_info())==3
        b[0].get_pixmap(matrix=fitz.Matrix(300/72,300/72)).save(str(out.with_suffix('.png')))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('cells','land','plate','output'):
        ap.add_argument('--'+name,type=Path,required=True)
    a=ap.parse_args()
    render(a.cells,a.land,a.plate,a.output)
