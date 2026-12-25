"""Diagnostic only. Do not replace frozen production measurements.
Check orientation dependence on controlled synthetic ellipses and actual
stored photo masks; candidate ratio uses PCA-frame projected coordinate extent.
"""
from pathlib import Path
import sys, csv, math, json
import cv2,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
P=D.parent/'v48'
if not P.exists():P=D.parent/'GEB_v48'
sys.path.insert(0,str(P))
from measure_examples import M,analyze,BOXES
def old(mask):
    m,a=M.rotate_mask_to_major_axis(mask)
    y,x=np.nonzero(m)
    return (np.ptp(y)+1)/(np.ptp(x)+1),m,a
def corrected(mask):
    y,x=np.nonzero(mask)
    points=np.column_stack([x,y]).astype(np.float32)
    mean,vec=cv2.PCACompute(points,mean=None,maxComponents=2)
    coords=(points-mean)@vec.T
    ext=np.ptp(coords,axis=0)+1
    return float(ext[0]/ext[1])
def morph(im):
    fg,_=M.central_foreground(im)
    h,w=fg.shape
    k=max(3,int(round(min(h,w)*.055))|1)
    kernel=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(k,k))
    return M.largest_central_component(cv2.morphologyEx(cv2.morphologyEx(fg,cv2.MORPH_OPEN,kernel),cv2.MORPH_CLOSE,kernel))
def main():
    rows=[]
    for a in range(0,180,5):
        m=np.zeros((300,300),np.uint8)
        cv2.ellipse(m,(150,150),(70,25),a,0,360,1,-1)
        x,_,rot=old(m);c=corrected(m)
        rows.append(dict(angle=a,archived_ratio=x,projected_axis_ratio=c,archived_rotation=rot))
    assert max(r['projected_axis_ratio'] for r in rows)-min(r['projected_axis_ratio'] for r in rows)<.06
    with (D/'outline_rotation_audit.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    fig,ax=plt.subplots(figsize=(6.5,3.25))
    ax.plot([r['angle'] for r in rows],[r['archived_ratio'] for r in rows],label='Archived rotation + H/W',lw=2,c='#BA6538')
    ax.plot([r['angle'] for r in rows],[r['projected_axis_ratio'] for r in rows],label='Candidate PCA-frame extent',lw=2,c='#197A7F')
    ax.axhline(70/25,c='gray',ls=':',lw=1,label='Generating axis ratio (2.8)')
    ax.set(xlabel='Rotation of an unchanged ellipse (°)',ylabel='Reported aspect ratio',xticks=[0,30,60,90,120,150,175]);ax.spines[['top','right']].set_visible(False);ax.legend(frameon=False,fontsize=8);fig.tight_layout();fig.savefig(D/'rotation_audit.png',dpi=180);plt.close(fig)
    ids=[715873792,662625154,42964239,698838342]
    res=[]
    fig,axs=plt.subplots(2,4,figsize=(9.2,4.4))
    for j,id in enumerate(ids):
        r,(_,im,_) = analyze(id,BOXES[id]);mask=morph(im);a,rot,_=old(mask);b=corrected(mask)
        assert abs(a-r['shape_original'])<1e-8
        ys,xs=np.nonzero(mask);pts=np.column_stack([xs,ys]).astype(np.float32)
        mu,v=cv2.PCACompute(pts,mean=None,maxComponents=2);pr=(pts-mu)@v.T;lo=pr.min(axis=0);hi=pr.max(axis=0)
        rect=(np.array([[lo[0],lo[1]],[hi[0],lo[1]],[hi[0],hi[1]],[lo[0],hi[1]]])@v+mu).round().astype(np.int32)
        rgb=cv2.cvtColor(im,cv2.COLOR_BGR2RGB)
        axs[0,j].imshow(rgb);axs[0,j].set_title(['Upward','Sideways','Downward','Pale'][j]);axs[0,j].axis('off')
        # Actual mask overlaid on actual crop to expose missing and extra pixels.
        overlay=rgb.copy();overlay[mask.astype(bool)]=(overlay[mask.astype(bool)]*.50 + np.array([230,80,50])*.50).astype(np.uint8)
        cv2.polylines(overlay,[rect],True,(40,210,235),2)
        axs[1,j].imshow(overlay);axs[1,j].axis('off');axs[1,j].set_title(f'Old {a:.2f}  |  candidate {b:.2f}',fontsize=9)
        res.append(dict(photo_id=id,archived_original_ratio=a,proposed_projected_ratio=b,foreground_fraction=float(mask.mean()),shape_confidence=r['shape_confidence']))
    fig.text(.5,.016,'Orange = actual foreground mask; cyan = candidate PCA bounding rectangle. No manual repair.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(D/'mask_audit.png',dpi=180);plt.close(fig)
    with (D/'photo_outline_audit.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=res[0].keys());w.writeheader();w.writerows(res)
    print('Original ellipse range',min(r['archived_ratio'] for r in rows),max(r['archived_ratio'] for r in rows))
    print('Candidate range',min(r['projected_axis_ratio'] for r in rows),max(r['projected_axis_ratio'] for r in rows))
    print(res)
if __name__=='__main__':main()
