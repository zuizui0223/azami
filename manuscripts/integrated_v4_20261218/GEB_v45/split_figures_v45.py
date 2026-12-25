"""Split the archived v44 Fig1 into standalone pipeline and geographic coverage figures.
Only re-layout existing photographic panels and vector maps. No new data or estimation."""
import argparse
from pathlib import Path
import fitz

FONTS={'DV':'/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf','DVB':'/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf','DVI':'/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf'}
def setup(page):
    for name,file in FONTS.items():page.insert_font(fontname=name,fontfile=file)
def txt(p,x,y,t,size=9,font='DV',color=(.15,.26,.30),center=False):
    if center:x-=fitz.Font(fontfile=FONTS[font]).text_length(t,fontsize=size)/2
    p.insert_text((x,y),t,fontsize=size,fontname=font,color=color)
def clip(p,src,rect,at,scale=1):
    a=fitz.Rect(rect);x,y=at;b=fitz.Rect(x,y,x+a.width*scale,y+a.height*scale)
    p.show_pdf_page(b,src,0,clip=a,keep_proportion=True)
def save(doc,out):
    doc.save(out,garbage=4,deflate=True)
    doc[0].get_pixmap(matrix=fitz.Matrix(4,4),alpha=False).save(str(out.with_suffix('.png')))
def main():
    a=argparse.ArgumentParser();a.add_argument('source',type=Path);a.add_argument('dest',type=Path);args=a.parse_args();args.dest.mkdir(parents=True,exist_ok=True)
    src=fitz.open(args.source)
    # Original photo/trait panels, kept at vector source dimensions.
    d=fitz.open();p=d.new_page(width=476.22,height=220);setup(p)
    clip(p,src,(20,25,460,169),(15,8),1)
    # Add the actual measurement definitions; no inferred or hypothetical data.
    for x,lines in [(68,['Grounding DINO labels','YOLO11n detection']),(180,['Directed principal axis','Image-referenced angle']),(292,['Selected floral pixels','Median CIELAB C*']),(404,['Principal-axis frame','Height : width'])]:
        for j,line in enumerate(lines):txt(p,x,165+j*11,line,8,'DV',center=True)
    p.draw_line((15,184),(461,184),color=(.68,.75,.76),width=.7)
    txt(p,238,197,'Original and reflected crops  →  eligibility and averaging',9,'DVB',center=True)
    txt(p,238,210,'Eligible heads  →  observation medians  →  joint trait distributions',9,'DVB',center=True)
    save(d,args.dest/'Fig1.pdf')
    # Geographic overview, with original vector map coordinates, legend, colour scale and scale bars.
    d=fitz.open();p=d.new_page(width=476.22,height=371);setup(p)
    txt(p,15,15,'(a) Native sampling across the genus',11,'DVB',color=(0,0,0))
    txt(p,15,29,'242 taxa · 157,822 observations',9.5,'DVB')
    # native map + axis labels + colour scale. Crop out previous panel label.
    clip(p,src,(80,218,384,384),(74,34),1.08)
    # Two focal species maps, retaining their true original layout and labels.
    txt(p,15,232,'(b)',10.5,'DVB',color=(0,0,0));txt(p,36,232,'Cirsium arvense',10.5,'DVI',color=(0,0,0))
    txt(p,250,232,'(c)',10.5,'DVB',color=(0,0,0));txt(p,271,232,'Cirsium vulgare',10.5,'DVI',color=(0,0,0))
    txt(p,15,245,'45,875 native · 40,577 introduced',8.5,'DV',color=(0,0,0))
    txt(p,250,245,'30,560 native · 44,077 introduced',8.5,'DV',color=(0,0,0))
    clip(p,src,(30,420,236,510),(13,250),1.02)
    clip(p,src,(258.6,420,464.6,510),(248,250),1.02)
    # Legend below panels in a separate line; extend canvas to fit.
    clip(p,src,(160,512,330,529),(153,348),1)
    save(d,args.dest/'Fig2.pdf')
if __name__=='__main__':main()
