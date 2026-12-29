"""Analytical overlays on actual licensed evaluation photographs."""
import json,sys,math
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
sys.path.insert(0,str(ROOT/'analysis/orientation_pose'))
from train_eval import load_samples
FONT=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',15)
SM=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',12)
BIG=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf',23)
def fit(t,f,w):
    if f.getlength(t)<=w:return t
    while f.getlength(t+'…')>w:t=t[:-1]
    return t+'…'
def arrow(draw,a,b,c):
    a=np.array(a);b=np.array(b);v=b-a;n=np.linalg.norm(v)
    if n<1:return
    u=v/n;per=np.array([-u[1],u[0]])
    draw.line([tuple(a),tuple(b)],fill=c,width=4)
    draw.polygon([tuple(b),tuple(b-u*11+per*5),tuple(b-u*11-per*5)],fill=c)
    draw.ellipse((a[0]-3,a[1]-3,a[0]+3,a[1]+3),fill=c)
def fmt(x):return 'NA' if x is None else f'{x:.1f}°'
samples=[];res={}
for pref,name,split in [('', 'fresh_multiview','multiview'),('flowering_','fresh_flowering','flowering_new')]:
    samples+=load_samples(D/f'{pref}manifest.json',ROOT/'pose_multiview/images',split)
    res.update({r['photo_id']:r for r in json.loads((D/f'{name}_results.json').read_text()) if r['phi']==0})
# Output all localized targets, no cherry-picking. 
w,h=320,310;s=Image.new('RGB',(w*5,74+h*math.ceil(len(samples)/5)),'white');d=ImageDraw.Draw(s)
d.text((12,8),'Fresh multiview evaluation | all 46 localized heads',font=BIG,fill='black')
d.text((12,38),'Cyan: manual reference | Magenta: learned base-to-crown | Green label: admitted | Red label: withheld',font=FONT,fill='black')
for i,z in enumerate(samples):
    r=z['r'];q=res[r['photo_id']];x=(i%5)*w;y=74+(i//5)*h
    im=Image.fromarray(z['head']);factor=min(306/im.width,205/im.height);im=im.resize((round(im.width*factor),round(im.height*factor)))
    ox=x+(w-im.width)//2;oy=y+28;s.paste(im,(ox,oy));f=lambda a:np.asarray(a)*factor+[ox,oy]
    if np.isfinite(z['k0'][:2]).all():arrow(d,f(z['k0'][0]),f(z['k0'][1]),'#00e5ff')
    kp=np.asarray(q['kp']);arrow(d,f(kp[0]),f(kp[1]),'#ff36bc')
    d.text((x+5,y+4),fit(f"{r['ordinal']:02d} {r['taxon']}",FONT,310),fill='black',font=FONT)
    ok=q['new_coherent'] is not None;d.text((x+5,y+239),('ADMIT' if ok else 'WITHHOLD')+f" | view: {q['new_view']}",fill='#197b45' if ok else '#a72430',font=SM)
    d.text((x+5,y+257),f"Ref {fmt(q['reference_angle'])} | PCA {fmt(q['legacy'])} | Pose {fmt(q['pose'])}",font=SM,fill='black')
    d.text((x+5,y+274),f"Visibility score {q['new_reference_p']:.2f} | axis disagreement {q['axis_disagreement']:.1f}°",font=SM,fill='black')
    d.text((x+5,y+292),fit(r['attribution'].split(', some rights')[0],SM,200)+f" | CC BY | {r['photo_id']}",font=SM,fill='black')
s.save(D/'review.jpg',quality=90)
# two original sea horizons; same obs, not open-flower samples
rr=json.loads((D/'horizon_results.json').read_text());m={r['photo_id']:r for r in json.loads((D/'roster.json').read_text())}
s=Image.new('RGB',(800,620),'white');d=ImageDraw.Draw(s);d.text((8,8),'Conditional roll estimate from a visible sea horizon',font=BIG,fill='black')
d.text((8,38),'Two controls from one observation; neither is an eligible open-flower target.',font=FONT,fill='black')
for i,c in enumerate(rr['cues']):
    r=m[c['photo_id']];z=[z for z in rr['rows'] if z['photo_id']==c['photo_id'] and z['added_roll']==0][0]
    img=Image.open(ROOT/'pose_multiview/images'/f"{c['photo_id']}.jpg").convert('RGB');x=8+i*400;y=70;s.paste(img,(x,y))
    a,b=np.asarray(c['line']);arrow(d,a+[x,y],b+[x,y],'#00e5ff')
    center=(a+b)/2;dx=(b[0]-a[0])/2;dy=math.tan(math.radians(z['estimated']))*dx
    arrow(d,center+[-dx,-dy]+[x,y],center+[dx,dy]+[x,y],'#ff36bc')
    d.text((x,575),f"Visual {z['visual_horizon_deg']:.2f}° | fitted {z['estimated']:.2f}°",font=FONT,fill='black')
    d.text((x,597),fit(r['attribution'].split(', some rights')[0],SM,260)+f" | CC BY | {r['photo_id']}",font=SM,fill='black')
s.save(D/'horizon_review.jpg',quality=92)
