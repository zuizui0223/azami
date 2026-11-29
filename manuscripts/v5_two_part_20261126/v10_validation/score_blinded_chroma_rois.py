"""Make blinded ROI overlays and measure locked native-pixel polygon masks."""
from pathlib import Path
from argparse import ArgumentParser
import csv
import json
from PIL import Image, ImageDraw
import numpy as np
def make_mask(size, polys):
    w,h=size
    img=Image.new('L',size)
    d=ImageDraw.Draw(img)
    for poly in polys:
        d.polygon([(round((w-1)*x/100),round((h-1)*y/100)) for x,y in poly],fill=255)
    return np.asarray(img)>0
def draw_overlay(im,p):
    m=make_mask(im.size,p)
    rgb=np.array(im)
    rgb[m]=0.5*rgb[m]+np.array([10,225,255])*0.5
    return Image.fromarray(rgb)
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('pack',type=Path)
    parser.add_argument('annotations',nargs='+',type=Path)
    parser.add_argument('--measure',action='store_true')
    parser.add_argument('--label',default='all')
    a=parser.parse_args()
    ann={}
    for path in a.annotations:
        part=json.loads(path.read_text())
        assert not (ann.keys() & part.keys())
        ann.update(part)
    out=a.pack/'locked_manual'
    out.mkdir(exist_ok=True)
    tile=[]
    rows=[]
    for key,entry in sorted(ann.items()):
        row=dict(blind_id=key,status=entry['status'],reason=entry.get('reason',''),n_patches=0,n_pixels=0,manual_chroma='',eroded_n_pixels=0,eroded_median='')
        if entry['status']=='ok':
            im=Image.open(a.pack/'blind_review'/'heads'/(key+'.jpg')).convert('RGB')
            pp=entry['polygons']
            overlay=draw_overlay(im,pp)
            base=Image.new('RGB',(260,220),'white')
            factor=min(250/overlay.width,190/overlay.height)
            pic=overlay.resize((round(overlay.width*factor),round(overlay.height*factor)),Image.Resampling.NEAREST)
            base.paste(pic,((260-pic.width)//2,22))
            ImageDraw.Draw(base).text((5,3),key,fill='black')
            tile.append(base)
            if a.measure:
                import cv2
                mask=make_mask(im.size,pp)
                (out/'masks').mkdir(exist_ok=True)
                Image.fromarray(np.uint8(mask)*255).save(out/'masks'/(key+'.png'))
                path=a.pack/'blind_review'/'heads'/(key+'.jpg')
                lab=cv2.cvtColor(cv2.imread(str(path)),cv2.COLOR_BGR2LAB).astype(np.float32)
                chroma=np.sqrt((lab[:,:,1]-128)**2 + (lab[:,:,2]-128)**2)
                inner=cv2.erode(np.uint8(mask),np.ones((3,3),np.uint8),iterations=2)>0
                row.update(n_patches=len(pp),n_pixels=int(mask.sum()),manual_chroma=float(np.median(chroma[mask])),eroded_n_pixels=int(inner.sum()),eroded_median=float(np.median(chroma[inner])) if inner.any() else '')
        rows.append(row)
    if tile:
        grid=Image.new('RGB',(260*4,220*((len(tile)+3)//4)),'white')
        for j,t in enumerate(tile):grid.paste(t,((j%4)*260,(j//4)*220))
        grid.save(out/(a.label+'_overlays.jpg'),quality=93)
    if a.measure:
        with (out/(a.label+'_heads.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys())
            w.writeheader();w.writerows(rows)
    print(len(tile),len(rows))
