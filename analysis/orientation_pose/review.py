"""Annotated CC BY source-photo panels; green dots = predicted junction."""
import json,sys
from pathlib import Path
import numpy as np
import cv2
from PIL import Image,ImageDraw,ImageFont
from ablation import ang
from train_eval import load_samples,legacy_angle
from grabcut_trait_pilot import V,measures
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
FONT=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',14)
SMALL=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',12)
def fit(s,font,w):
    while font.getlength(s)>w and len(s)>3:s=s[:-2]+'…'
    return s
def arrow(d,a,b,c):
    a,b=np.asarray(a),np.asarray(b);v=b-a;v=v/max(np.linalg.norm(v),1e-9);t=np.array([-v[1],v[0]])
    d.line([tuple(a),tuple(b)],fill=c,width=3);d.polygon([tuple(b),tuple(b-10*v+5*t),tuple(b-10*v-5*t)],fill=c)
def fmt(a):return '—' if a is None else f'{a:.1f}°'
def make(name,samples):
    results={r['photo_id']:r for r in json.loads((D/f'{name}_results.json').read_text()) if r['phi']==0}
    samples=samples[:15] if name=='challenge' else samples
    rows=(len(samples)+4)//5
    sheet=Image.new('RGB',(5*310,rows*345+55),'white');d=ImageDraw.Draw(sheet)
    d.text((8,3),f'{name} | cyan: reference; yellow: PCA; magenta: learned axis; green: predicted junction / junction axis (confirmation)',fill='black',font=FONT)
    for i,s in enumerate(samples):
        r=s['r'];z=results[r['photo_id']];x=i%5*310;y=55+i//5*345
        im=Image.fromarray(s['head']);w,h=im.size;sc=min(295/w,230/h);p=im.resize((round(w*sc),round(h*sc)))
        ox=x+(310-p.width)//2;oy=y+25;sheet.paste(p,(ox,oy))
        def point(v):return np.asarray(v)*sc+[ox,oy]
        if np.isfinite(s['k0'][:2]).all():arrow(d,point(s['k0'][0]),point(s['k0'][1]),'#00ecff')
        bgr=cv2.cvtColor(s['head'],cv2.COLOR_RGB2BGR);mask,_=V.MEASURE.central_foreground(bgr);p0=measures(bgr,mask.astype(bool))
        if p0['axis'] is not None:
            c=p0['center'];a=p0['axis'];q=min(w,h)*.35;arrow(d,point(c-q*a),point(c+q*a),'#ffe000')
        kp=np.asarray(z['kp']);arrow(d,point(kp[0]),point(kp[1]),'#ef48da')
        q=point(kp[2]);d.ellipse((q[0]-4,q[1]-4,q[0]+4,q[1]+4),fill='#63fa55',outline='black')
        if name=='confirmation':arrow(d,point(kp[2]),point(kp[1]),'#63fa55')
        d.text((x+3,y+3),fit(f"{r.get('ordinal','')} {r['taxon'].replace('Cirsium ','C. ')}",FONT,305),fill='black',font=FONT)
        d.text((x+3,y+260),f"ref {fmt(z['reference_angle'])} | PCA {fmt(z['legacy'])} | pose {fmt(z['pose'])}",fill='black',font=SMALL)
        ja=ang(kp[1]-kp[2]);ag=ang(kp[1]-kp[0],kp[1]-kp[2]);gate=ja if ag<=30 and z['view_pred']!='frontal_or_uncertain' else None
        msg=f"junction {fmt(ja)} | coherent {fmt(gate)}" if name=='confirmation' else f"view {z['view_pred']} | gate {fmt(z['view_gate'])}"
        d.text((x+3,y+279),fit(msg,SMALL,304),fill='black',font=SMALL)
        credit=(r.get('attribution') or '').split(', some rights')[0].replace('(c) ','')
        d.text((x+3,y+305),fit(credit,SMALL,160)+f" | CC BY | {r['photo_id']}",fill='black',font=SMALL)
    sheet.save(D/f'{name}_review.jpg',quality=90)
if __name__=='__main__':
    make('holdout',load_samples(D/'manifest.json',ROOT/'pose_data/images','holdout'))
    make('challenge',load_samples(ROOT/'analysis/orientation_validation/fresh_manifest.json',ROOT/'flower'))
    if (D/'confirmation_results.json').exists():make('confirmation',load_samples(D/'confirmation_manifest.json',ROOT/'pose_confirm/images','confirmation'))
