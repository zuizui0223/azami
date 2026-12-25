"""Photo-led Fig1 using the checksum-verified archival production illustration and CSV.
The quantitative table uses archived head-level outputs, not newly measured images.
"""
import argparse, csv, hashlib, io
from pathlib import Path
import fitz
from PIL import Image, ImageDraw
FONT='/usr/share/fonts/truetype/dejavu/DejaVuSans'
INK=(.11,.17,.20); TEAL=(.05,.36,.39); MUTED=(.37,.42,.44); RULE=(.78,.82,.82)
CROPS={'a':(100,580,642,942),'b':(814,442,1492,894),'c':(1640,486,2296,967),
       'd':(129,1260,612,1950),'e':(911,1260,1394,1950),'f':(1693,1260,2176,1950),'g':(2475,1260,2958,1950)}
def t(x,y,s,size=9,font='R',color=INK,center=False):
    if center:x-=fitz.Font(fontfile=fonts[font]).text_length(s,fontsize=size)/2
    p.insert_text((x,y),s,fontsize=size,fontname=font,color=color)
def image(key,x,y,w,h):
    crop=im.crop(CROPS[key])
    # Old panel lettering is outside the phenotype; remove only tiny corner label.
    if key in 'defg':
        ImageDraw.Draw(crop).rectangle((0,0,65,65),fill='white')
    buf=io.BytesIO();crop.save(buf,format='PNG')
    sc=min(w/crop.width,h/crop.height);ww=crop.width*sc;hh=crop.height*sc
    r=fitz.Rect(x+(w-ww)/2,y+(h-hh)/2,x+(w+ww)/2,y+(h+hh)/2)
    p.insert_image(r,stream=buf.getvalue())
    return r
def line(y):p.draw_line((12,y),(464,y),color=RULE,width=.65)
def arrow(x1,y1,x2,y2,color=TEAL):
    import math
    p.draw_line((x1,y1),(x2,y2),color=color,width=1)
    a=math.atan2(y2-y1,x2-x1);q=4
    p.draw_polyline([(x2-q*math.cos(a-.58),y2-q*math.sin(a-.58)),(x2,y2),(x2-q*math.cos(a+.58),y2-q*math.sin(a+.58))],color=color,width=1)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for x in ('source','csv','output'):a.add_argument(x,type=Path)
    v=a.parse_args()
    assert hashlib.sha256(v.source.read_bytes()).hexdigest()=='834e10fb4c32e133988fbcbe6cb98c8ce7d5cedc9941593a31a58adc3b318855'
    im=Image.open(v.source).convert('RGB');rows=list(csv.DictReader(v.csv.open()))
    assert [r['photo_id'] for r in rows]==['532420148','4051162','475732253']
    assert all(r[k+'_status']=='usable' for r in rows for k in ['orientation','colour','shape'])
    d=fitz.open();p=d.new_page(width=476.22,height=348)
    fonts={'R':FONT+'.ttf','B':FONT+'-Bold.ttf','I':FONT+'-Oblique.ttf'}
    for k,f in fonts.items():p.insert_font(fontname=k,fontfile=f)
    t(12,15,'(a) Detect and quantify contrasting heads',11,'B')
    cols=[12,166,320];centers=[84,238,392]
    # Zooms use archived tight crop (1) and interior of the archived detector
    # rectangles (2,3). These are visual insets only, not new measurement crops.
    zooms=[CROPS['d'],(1076,491,1230,616),(2068,584,2169,690)]
    for i,(x,c,key,r,z) in enumerate(zip(cols,centers,'abc',rows,zooms),1):
        rr=image(key,x,25,144,96)
        zoom=im.crop(z)
        if i==1:ImageDraw.Draw(zoom).rectangle((0,0,65,65),fill='white')
        buf=io.BytesIO();zoom.save(buf,format='PNG')
        scale=min(47/zoom.width,48/zoom.height)
        ww=zoom.width*scale;hh=zoom.height*scale
        zx=rr.x0+5;zy=rr.y1-5-hh
        p.draw_rect((zx-1,zy-1,zx+ww+1,zy+hh+1),fill=(1,1,1),color=(1,1,1),width=1)
        p.insert_image(fitz.Rect(zx,zy,zx+ww,zy+hh),stream=buf.getvalue())
        t(c,134,f"{i}   C. {r['taxon_name'].split()[-1]}",9.2,'I',center=True)
        for j,(label,k,fmt) in enumerate([('Angle','orientation_angle_degrees','.1f'),('Chroma','corolla_lab_chroma','.1f'),('Outline','shape_aspect_ratio','.2f')]):
            xx=x+24+48*j
            t(xx,148,label,8.3,color=MUTED,center=True)
            t(xx,161,format(float(r[k]),fmt)+('°' if j==0 else ''),10.5,'B',TEAL,center=True)
    line(172)
    t(12,187,'(b) How head 1 is measured',11,'B')
    xs=[12,127,242,357]; cent=[65,180,295,410]
    labels=['Context crop','Orientation','Floral pixels','Outline']
    for x,c,k,l in zip(xs,cent,'edfg',labels):
        t(c,202,l,9,'B',center=True)
        rr=image(k,x,207,106,108)
        if k=='d':
            arrow(rr.x0-8,rr.y1-15,rr.x0-8,rr.y0+15,color=INK)
    arrow(111,260,124,260)
    t(65,328,'Head in context',8.3,color=MUTED,center=True)
    t(180,328,'Image vertical',8.3,color=MUTED,center=True)
    t(295,328,'CIELAB C*',8.3,color=MUTED,center=True)
    t(410,328,'Height / width',8.3,color=MUTED,center=True)
    line(334)
    t(238,344,'Eligible heads  →  observation medians  →  trait distributions',9.1,'B',TEAL,center=True)
    d.save(v.output,garbage=4,deflate=True)
    d[0].get_pixmap(matrix=fitz.Matrix(4.2,4.2),alpha=False).save(str(v.output.with_suffix('.png')))
