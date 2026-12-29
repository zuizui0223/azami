"""Actual-photo overlay contact sheet with source attribution and method output."""
import io,json,sys
from pathlib import Path
import cv2,numpy as np
from PIL import Image,ImageDraw,ImageFont,ImageOps
from run import orig_ref,crop,V,measures
P=Path(__file__).resolve().parent
M=json.loads((P/'fresh_manifest.json').read_text()); R={r['photo_id']:r for r in json.loads((P/'fresh_results.json').read_text()) if r['roll']==0}
F=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',14)
G=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',12)
def arrow(draw,base,tip,colour):
    base,tip=np.array(base),np.array(tip);v=tip-base;v/=max(1,np.linalg.norm(v));t=np.array([-v[1],v[0]])
    draw.line([tuple(base),tuple(tip)],fill=colour,width=3)
    draw.polygon([tuple(tip),tuple(tip-v*10+t*5),tuple(tip-v*10-t*5)],fill=colour)
def fit(s,font,max_width=290):
    while font.getlength(s)>max_width and len(s)>4:s=s[:-2]+'…'
    return s
def ff(v):return '—' if v is None else f'{v:.1f}°'
for batch in range(3):
    selected=[r for r in M if r['photo_id'] in R][batch*10:batch*10+10]
    if not selected:continue
    sheet=Image.new('RGB',(5*305,2*350+50),'white');d=ImageDraw.Draw(sheet)
    d.text((9,5),'Reference (cyan) | Legacy image-plane PCA (yellow) | Raw organ landmarks (magenta); gated consensus angle shown below',fill='black',font=F)
    for j,r in enumerate(selected):
        y=50+j//5*350;x=j%5*305;z=R[r['photo_id']]
        im=ImageOps.exif_transpose(Image.open(Path('flower')/f"{r['photo_id']}.jpg")).convert('RGB');w,h=im.size;b,ref=orig_ref(r,w,h)
        cr,bb=crop(im,b);cw,ch=cr.size;dx,dy=b[2:]-b[:2];l=max(0,int(b[0]-.12*dx));t=max(0,int(b[1]-.12*dy))
        rgb=np.array(cr);bgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR);mask,_=V.MEASURE.central_foreground(bgr);old=measures(bgr,mask.astype(bool))
        scale=min(286/cw,242/ch);disp=cr.resize((round(cw*scale),round(ch*scale)));ox=x+(305-disp.width)//2;oy=y+23
        sheet.paste(disp,(ox,oy));d.text((x+5,y+3),f"{r['ordinal']} {r['taxon'].replace('Cirsium ','C. ')}",fill='black',font=F)
        def point(p):return np.asarray(p)*scale+[ox,oy]
        if ref is not None:arrow(d,point(ref[0]-[l,t]),point(ref[1]-[l,t]),'#30e6ff')
        if old['axis'] is not None:
            v=old['axis'];c=old['center'];k=.35*min(cw,ch);arrow(d,point(c-k*v),point(c+k*v),'#ffdb0b')
        if z.get('landmark_base') is not None:arrow(d,point(z['landmark_base']),point(z['landmark_crown']),'#ff5ad8')
        d.text((x+5,y+270),f"ref {ff(z['reference_angle'])}  PCA {ff(z['legacy_benchmark'])}",fill='black',font=F)
        d.text((x+5,y+290),fit(f"organ+gate {ff(z['organ_view_gate'])} | {z['view'].replace('_',' ')}",G),fill='black',font=G)
        credit=r.get('attribution') or '';credit=credit.split(', some rights')[0].replace('(c) ','')
        d.text((x+5,y+315),fit(credit,G,160) + f" | CC BY | {r['photo_id']}",fill='black',font=G)
    sheet.save(P/f'fresh_review_{batch+1}.jpg',quality=88)
