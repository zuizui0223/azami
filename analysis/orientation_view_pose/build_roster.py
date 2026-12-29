"""Fixed roster: all unused multi-photo observations from prior API rosters,
first three CC BY photos per observation. No selection using pose results."""
import json,hashlib,concurrent.futures,requests,io
from pathlib import Path
from PIL import Image,ImageOps,ImageDraw,ImageFont
ROOT=Path(__file__).resolve().parents[2]; D=Path(__file__).resolve().parent
C=ROOT/'pose_multiview';(C/'images').mkdir(parents=True,exist_ok=True);(C/'contact').mkdir(exist_ok=True)
used=set()
for p in ['analysis/orientation_pose/manifest.json','analysis/orientation_pose/confirmation_manifest.json','analysis/orientation_validation/fresh_manifest.json','analysis/outline_ecology/anatomy_v2_independent/manifest.json']:
    used.update(r['obs_id'] for r in json.loads((ROOT/p).read_text()))
rows=[];seen=set()
for stratum in ['general','pendulum','erisithales','kamtschaticum','suzukii']:
    p=ROOT/f'pose_data/api/{stratum}.json'
    for o in json.loads(p.read_text())['results']:
        if o['id'] in used or o['id'] in seen:continue
        photos=[p for p in o['photos'] if p['license_code']=='cc-by' and not p.get('hidden')]
        if len(photos)<2:continue
        seen.add(o['id'])
        for k,p in enumerate(photos[:3]):
            rows.append(dict(ordinal=len(rows)+1,obs_id=o['id'],photo_id=p['id'],taxon=o['taxon']['name'],stratum=stratum,photo_slot=k+1,license='cc-by',attribution=p['attribution'],url=p['url'].replace('/square.','/medium.'),original_url=p['url'].replace('/square.','/original.'),split='multiview'))
def fetch(r):
    path=C/'images'/f"{r['photo_id']}.jpg"
    if not path.exists():
        response=requests.get(r['url'],timeout=35);response.raise_for_status();path.write_bytes(response.content)
    data=path.read_bytes();im=ImageOps.exif_transpose(Image.open(io.BytesIO(data)))
    r['sha256']=hashlib.sha256(data).hexdigest();r['size']=list(im.size)
    return r
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:rows=list(ex.map(fetch,rows))
(D/'roster.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False))
print(len(seen),'observations',len(rows),'photos')
# contact sheets by observation (3 columns), 4 observations / sheet. Each cell
# image fits 250x250, exact offset saved for coordinate transcription.
font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',14)
groups=[]
for obs in dict.fromkeys(r['obs_id'] for r in rows):groups.append([r for r in rows if r['obs_id']==obs])
for pg in range(0,len(groups),4):
    canvas=Image.new('RGB',(780,4*280),'white');draw=ImageDraw.Draw(canvas)
    for i,g in enumerate(groups[pg:pg+4]):
        for j,r in enumerate(g):
            im=ImageOps.exif_transpose(Image.open(C/'images'/f"{r['photo_id']}.jpg")).convert('RGB');im.thumbnail((250,250));x=j*260+(260-im.width)//2;y=i*280+25+(250-im.height)//2
            canvas.paste(im,(x,y));draw.text((j*260+3,i*280+3),f"{r['ordinal']:02d} | obs {r['obs_id']} | #{j+1}",font=font,fill='black')
            r['sheet']=pg//4+1;r['sheet_x']=x;r['sheet_y']=y;r['sheet_w']=im.width;r['sheet_h']=im.height
    canvas.save(C/'contact'/f'sheet{pg//4+1}.jpg',quality=90)
(D/'roster.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False))
