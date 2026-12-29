"""Independent additional stratum: flowering-annotated search page 3, first 12
unused observations containing ≥2 CC BY photos, first 3 photos each."""
import json,hashlib,concurrent.futures,requests,io
from pathlib import Path
from PIL import Image,ImageOps,ImageDraw,ImageFont
D=Path(__file__).resolve().parent;ROOT=D.parents[1];C=ROOT/'pose_multiview'
used=set()
for p in ['analysis/orientation_pose/manifest.json','analysis/orientation_pose/confirmation_manifest.json','analysis/orientation_validation/fresh_manifest.json','analysis/outline_ecology/anatomy_v2_independent/manifest.json','analysis/orientation_view_pose/roster.json']:
    used.update(r['obs_id'] for r in json.loads((ROOT/p).read_text()))
source=json.loads((C/'flowering_api.json').read_text());rows=[];groups=[]
for o in source['results']:
    if o['id'] in used:continue
    p=[x for x in o['photos'] if x['license_code']=='cc-by' and not x.get('hidden')]
    if len(p)<2:continue
    used.add(o['id']);g=[]
    for k,x in enumerate(p[:3]):
        r=dict(ordinal=71+len(rows),obs_id=o['id'],photo_id=x['id'],taxon=o['taxon']['name'],stratum='flowering_new',photo_slot=k+1,license='cc-by',attribution=x['attribution'],url=x['url'].replace('/square.','/medium.'),original_url=x['url'].replace('/square.','/original.'),split='flowering_new')
        g.append(r);rows.append(r)
    groups.append(g)
    if len(groups)>=12:break
def fetch(r):
    f=C/'images'/f"{r['photo_id']}.jpg"
    if not f.exists():
        resp=requests.get(r['url'],timeout=35);resp.raise_for_status();f.write_bytes(resp.content)
    data=f.read_bytes();im=ImageOps.exif_transpose(Image.open(io.BytesIO(data)));r['sha256']=hashlib.sha256(data).hexdigest();r['size']=list(im.size)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:list(ex.map(fetch,rows))
font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',14)
for n in range(0,len(groups),4):
    sheet=Image.new('RGB',(780,1120),'white');d=ImageDraw.Draw(sheet)
    for i,g in enumerate(groups[n:n+4]):
        for j,r in enumerate(g):
            im=ImageOps.exif_transpose(Image.open(C/'images'/f"{r['photo_id']}.jpg")).convert('RGB');im.thumbnail((250,250));x=j*260+(260-im.width)//2;y=i*280+25+(250-im.height)//2
            sheet.paste(im,(x,y));d.text((j*260+3,i*280+3),f"{r['ordinal']} | obs {r['obs_id']} | #{j+1}",font=font,fill='black')
            r.update(sheet=n//4+8,sheet_x=x,sheet_y=y,sheet_w=im.width,sheet_h=im.height)
    sheet.save(C/'contact'/f'sheet{n//4+8}.jpg',quality=90)
(D/'flowering_roster.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False));print(len(groups),len(rows))
