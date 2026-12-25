"""Re-layout the archived v44 photographed C. pannonicum example.
Source: GEB_v44/Fig1.pdf. All example values and counts are archived (v45 main/S1).
No new estimates, synthetic distributions or new photo assets.
"""
from pathlib import Path
import argparse, fitz
from PIL import Image, ImageOps
import io
FONTS={'R':'/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf','B':'/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf','I':'/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf'}
INK=(.10,.17,.20); MUTED=(.31,.39,.42); TEAL=(.08,.38,.40); PALE=(.94,.97,.97); LINE=(.76,.82,.82)
def txt(x,y,s,size=9,face='R',col=INK,center=False):
    if center:x-=fitz.Font(fontfile=FONTS[face]).text_length(s,fontsize=size)/2
    p.insert_text((x,y),s,fontsize=size,fontname=face,color=col)
def lines(x,y,ss,size=8.5,dy=11,**kw):
    for k,s in enumerate(ss):txt(x,y+k*dy,s,size,**kw)
def rule(y):p.draw_line((12,y),(464,y),color=LINE,width=.65)
def arrow(x1,y,x2):
    p.draw_line((x1,y),(x2,y),color=TEAL,width=1.1)
    p.draw_polyline([(x2-3.5,y-3),(x2,y),(x2-3.5,y+3)],color=TEAL,width=1.1)
def box(x,y,w,h,fill=PALE):
    p.draw_rect((x,y,x+w,y+h),color=LINE,fill=fill,width=.6)
def crop(rect,x,y,scale=1):
    r=fitz.Rect(rect);p.show_pdf_page(fitz.Rect(x,y,x+r.width*scale,y+r.height*scale),src,0,clip=r)
def panel(y,label,title):
    txt(12,y,label,11,'B');txt(32,y,title,11,'B')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source',type=Path);a.add_argument('output',type=Path);aa=a.parse_args()
    src=fitz.open(aa.source); d=fitz.open();p=d.new_page(width=476.22,height=461)
    for n,f in FONTS.items():p.insert_font(fontname=n,fontfile=f)
    panel(15,'(a)','Locate flower heads in heterogeneous field photographs')
    crop((26.2,54,119.5,131.5),12,26,1.05)
    txt(61,116,'C. pannonicum',8.5,'I',center=True)
    # Training and inference: counts refer to different units.
    box(122,26,163,45);box(301,26,163,45)
    txt(203.5,39,'Grounding DINO',10,'B',center=True)
    lines(203.5,51,['331 box labels from','270 training/validation photos'],8.2,10,center=True)
    arrow(287,49,299)
    txt(382.5,39,'YOLO11n',10,'B',center=True)
    lines(382.5,51,['Trained head detector','12% padded crops'],8.2,10,center=True)
    txt(122,86,'777,766',12,'B',TEAL);txt(187,86,'→',10,'B',TEAL);txt(224,86,'1,255,791',12,'B',TEAL);txt(307,86,'→',10,'B',TEAL);txt(341,86,'406,582',12,'B',TEAL)
    txt(122,99,'queued photos',8.5);txt(224,99,'head detections',8.5);txt(341,99,'positive observations',8.5)
    txt(122,116,'Detection locates the head; traits are measured from its pixels.',8.8,'R',MUTED)
    rule(126)
    panel(141,'(b)','Measure three continuous traits from each head')
    cols=[(86,'Head orientation',(152,46,216.5,138.5),'0.7°',['Directed foreground axis','relative to image vertical','0° up · 180° down']),
          (238,'Floral chroma',(264,46,328.6,138.5),'C* = 33.3',['Median CIELAB chroma','of selected floral pixels','C* = √(a*² + b*²)']),
          (390,'Head outline',(376,46,440.6,138.5),'Ratio = 1.59',['Foreground rotated to','principal-axis frame','Height / width'])]
    for x,title,r,val,desc in cols:
        txt(x,156,title,10,'B',center=True)
        crop(r,x-(r[2]-r[0])*.5*.96,163,.96)
        txt(x,265,val,11,'B',TEAL,center=True)
        lines(x,278,desc,8.5,10.5,center=True)
    # note on orientation/reference describes what is actually measured; no physical scale.
    txt(238,315,'Colour contrast and centrality isolate foreground; floral pixels identify the display.',8.5,'R',MUTED,center=True)
    rule(325)
    panel(340,'(c)','Standardize, check and aggregate repeated views')
    # Actual head crop, reflected in software for illustration; arrow deliberately excluded.
    pix=src[0].get_pixmap(matrix=fitz.Matrix(3,3),clip=fitz.Rect(160,48,216.5,138.5),alpha=False)
    im=Image.open(io.BytesIO(pix.tobytes('png'))).convert('RGB')
    for x,img in [(12,im),(50,ImageOps.mirror(im))]:
        out=io.BytesIO();img.save(out,format='PNG')
        p.insert_image(fitz.Rect(x,349,x+28,394),stream=out.getvalue())
    txt(45,405,'Original / mirror',7.8,center=True)
    arrow(87,373,105)
    box(109,349,169,61)
    txt(193.5,362,'Trait-specific screening',9.8,'B',center=True)
    lines(193.5,374,['EXIF orientation + foreground checks','View differences: angle ≤20°','chroma ≤12 C* · outline ≤0.14'],8.0,10,center=True)
    txt(193.5,404,'Average usable estimates',8.2,'B',TEAL,center=True)
    arrow(280,373,295)
    box(299,349,165,61)
    txt(381.5,362,'Observation medians',9.8,'B',center=True)
    lines(381.5,374,['137,492 observations with','detections in multiple photos'],8.2,10,center=True)
    txt(381.5,400,'Angle · Chroma · Outline',8.5,'B',TEAL,center=True)
    # output: two cohorts overlap; no implied additive counts.
    box(12,419,452,32)
    txt(22,432,'Continuous phenotype + local climate per observation',9.5,'B')
    txt(22,444,'157,822 native observations · 242 taxa',8.4,'B',TEAL)
    txt(289,444,'161,089 focal-species records*',8.1,'B',TEAL)
    d.save(aa.output,garbage=4,deflate=True)
    d[0].get_pixmap(matrix=fitz.Matrix(4.2,4.2),alpha=False).save(str(aa.output.with_suffix('.png')))
