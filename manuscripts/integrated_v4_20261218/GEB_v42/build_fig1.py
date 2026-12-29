"""Rebuild Fig. 1 from the licensed, archived example and aggregate replay maps."""
from pathlib import Path
import argparse,sys,hashlib,json
import numpy as np
import cv2
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon,Patch
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm,LinearSegmentedColormap

repo=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(repo/'analysis'/'axis_reanalysis'))
from adopted_outline import load_legacy,foreground,axes
source=repo/'legacy/v3/reproducibility/figures/source'
legacy=repo/'legacy/ch1_global/v2/52_measure_primary_traits_continuous.py'
navy='#284957'; teal='#237A76'; orange='#B66A3C'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'savefig.facecolor':'white'})

def top(f, y0,h):
    path=source/'Figure_1_real_photo_measurement_provenance.png'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='834e10fb4c32e133988fbcbe6cb98c8ce7d5cedc9941593a31a58adc3b318855'
    im=Image.open(path).convert('RGB')
    f.text(.045,y0+h*.95,'(a) From field photographs to continuous capitulum traits',weight='bold',size=10)
    xs=[.045,.24,.435,.63,.805]
    wid=.155
    def panel(k,im):
        a=f.add_axes([xs[k],y0+.26*h,wid,.49*h]);a.imshow(im);a.axis('off');return a
    f.text(xs[0]+wid/2,y0+.82*h,'Head detection',ha='center',weight='bold',size=9)
    f.text(xs[1]+wid/2,y0+.82*h,'Orientation',ha='center',weight='bold',size=9)
    f.text(xs[2]+wid/2,y0+.82*h,'Corolla chroma',ha='center',weight='bold',size=9)
    f.text(.795,y0+.82*h,'Outline ratio',ha='center',weight='bold',size=9)
    panel(0,im.crop((270,625,595,895)))
    raw=np.asarray(im.crop((129,1260,612,1950))).copy()
    # The archived montage includes a small panel letter in a corner; exclude it.
    raw=raw[45:,22:,:]
    a=panel(1,raw)
    a.annotate('',xy=(.11,.9),xytext=(.11,.12),xycoords='axes fraction',arrowprops={'arrowstyle':'-|>','color':'white','lw':1.6})
    cy=raw.shape[0]*.52; cx=raw.shape[1]*.50; dy=raw.shape[0]*.37; dx=dy*np.tan(np.deg2rad(.7)); a.plot([cx-dx,cx+dx],[cy+dy,cy-dy],color='#54D3F1',lw=1.7,ls='--')
    a.text(.17,.88,'vertical',transform=a.transAxes,color='white',fontsize=7,weight='bold',rotation=90,va='top')
    panel(2,np.asarray(im.crop((1715,1305,2176,1950))))
    old=load_legacy(legacy)
    # This is the archived display raster, not the original detector crop bytes;
    # illustrate the actual algorithm on this raster without inventing a production output.
    m=foreground(old,cv2.cvtColor(raw,cv2.COLOR_RGB2BGR))
    geom=axes(m)
    assert geom is not None and 0.04 < m.mean() < .9
    center,basis,lo,hi,extent=geom
    a=panel(3,raw)
    a.imshow(np.ma.masked_where(~m,np.ones(m.shape)),cmap=LinearSegmentedColormap.from_list('mask',['#5BC0BE','#5BC0BE']),alpha=.47,vmin=0,vmax=1)
    a.contour(m.astype(float),levels=[.5],colors=['#E6FFFF'],linewidths=1.1)
    a=panel(4,raw)
    a.imshow(np.ma.masked_where(~m,np.ones(m.shape)),cmap=LinearSegmentedColormap.from_list('mask',['#5BC0BE','#5BC0BE']),alpha=.24,vmin=0,vmax=1)
    # Exact principal/orthogonal coordinate spans, no rotation/resampling.
    q=np.array([[lo[0],lo[1]],[hi[0],lo[1]],[hi[0],hi[1]],[lo[0],hi[1]],[lo[0],lo[1]]]);box=q@basis.T+center
    a.plot(box[:,0],box[:,1],color='white',lw=.9,ls='--')
    for axis,char,c in [(0,'L','#5FE5FF'),(1,'W','#FFDA7C')]:
        ends=np.zeros((2,2));ends[:,axis]=[lo[axis],hi[axis]]
        # Midline of the actual projected bounding interval on its other axis.
        ends[:,1-axis]=(lo[1-axis]+hi[1-axis])/2
        pp=ends@basis.T+center
        a.annotate('',xy=pp[1],xytext=pp[0],arrowprops={'arrowstyle':'<->','color':c,'lw':1.8})
        p=pp[1]*.67+pp[0]*.33; a.text(p[0],p[1],char,color=c,weight='bold',fontsize=11,ha='center',va='center',bbox={'facecolor':'#263C40','alpha':.8,'pad':1,'edgecolor':'none'})
    for k,txt in enumerate(['YOLO box','0.7°','C* = 33.3','Legacy mask','Direct L / W']):
        f.text(xs[k]+wid/2,y0+.18*h,txt,ha='center',size=9,color=navy,weight='bold')
    f.text(xs[0]+wid/2,y0+.08*h,'C. pannonicum',ha='center',style='italic',fontsize=8)
    f.text(.415,y0+.075*h,'Archived values',ha='center',size=8,color='#535F65')
    f.text(.795,y0+.075*h,'Geometry illustration on archived display crop',ha='center',size=7,color='#535F65')
    return {'mask_fraction':float(m.mean()),'illustrative_extent_ratio':float(extent[0]/extent[1]),'crop_is_display_not_production':True}

def save(f,out,name):
    f.savefig(out/(name+'.pdf'))
    f.savefig(out/(name+'.png'),dpi=320)
    plt.close(f)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True);p.add_argument('--r1',type=Path);p.add_argument('--r3',type=Path)
    args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    f=plt.figure(figsize=(168/25.4,2.55));receipt=top(f,.01,.98);save(f,out,'Fig1_method_preview')
    (out/'fig1_method_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    if not(args.r1 and args.r3):return
    # Map generation is separate to keep the measurement example independent of analysis.
    from fig1_maps import maps
    f=plt.figure(figsize=(168/25.4,7.5));top(f,.63,.36);maps(f,args.r1,args.r3,source);save(f,out,'Fig1')

if __name__=='__main__':main()
