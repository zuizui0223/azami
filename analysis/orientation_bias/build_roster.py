"""Species-stratified fresh orientation bias audit, frozen before photo review.
Take one first CC BY photo per unused observation. Select by hashed ID, up to
10 records/species in flowering-annotated recent 100 record search, then
fill shortfall from unfiltered research-grade 100 record search. Distinguish
sampling frame. Not a random draw from the manuscript's native cohort.
"""
import json,csv,hashlib,io,time,requests,concurrent.futures
from pathlib import Path
from PIL import Image,ImageOps,ImageDraw,ImageFont
D=Path(__file__).resolve().parent;ROOT=D.parents[1];C=ROOT/'pose_bias';(C/'api').mkdir(parents=True,exist_ok=True);(C/'images').mkdir(exist_ok=True);(C/'contact').mkdir(exist_ok=True)
used=set()
for p in ['analysis/orientation_pose/manifest.json','analysis/orientation_pose/confirmation_manifest.json','analysis/orientation_validation/fresh_manifest.json','analysis/outline_ecology/anatomy_v2_independent/manifest.json','analysis/orientation_view_pose/roster.json','analysis/orientation_view_pose/flowering_roster.json']:
    used.update(r['obs_id'] for r in json.loads((ROOT/p).read_text()))
taxa=[(r['taxon_name'],r['literature_state']) for r in csv.DictReader((D/'literature_panel.csv').open()) if r['strict_include']=='true']+[('Cirsium arvense','focal_unclassified'),('Cirsium vulgare','focal_unclassified')]
def query(taxon,annot):
    path=C/'api'/(taxon.replace(' ','_')+('_flowering' if annot else '_all')+'.json')
    if path.exists():return json.loads(path.read_text())
    par=dict(taxon_name=taxon,quality_grade='research',photos='true',photo_license='cc-by',per_page=100,page=1,order='desc',order_by='id')
    if annot:par.update(term_id=12,term_value_id=13)
    for i in range(3):
        try:
            res=requests.get('https://api.inaturalist.org/v1/observations',params=par,timeout=55);res.raise_for_status();data=res.json();break
        except requests.RequestException:
            if i==2:raise
            time.sleep(2*(i+1))
    # persist minimal listing (no observer metadata, no coordinates) with provenance
    data=dict(source_request=res.url,total_results=data['total_results'],results=[dict(id=r['id'],taxon=r['taxon']['name'],taxon_id=r['taxon']['id'],photos=[{k:p.get(k) for k in ['id','url','license_code','attribution','hidden']} for p in r['photos']]) for r in data['results']])
    path.write_text(json.dumps(data,ensure_ascii=False));return data
def key(r):return hashlib.sha256(('20261229|'+str(r['id'])).encode()).hexdigest()
rows=[];receipts=[]
for taxon,state in taxa:
    n=0;rec=[]
    for annot in [True,False]:
        q=query(taxon,annot);rec.append(dict(frame='flowering_annotated' if annot else 'research_grade_all',request=q['source_request'],total=q['total_results'],returned=len(q['results'])))
        for o in sorted(q['results'],key=key):
            if o['id'] in used:continue
            p=next((p for p in o['photos'] if p['license_code']=='cc-by' and not p['hidden']),None)
            if p is None:continue
            used.add(o['id']);n+=1
            rows.append(dict(ordinal=len(rows)+1,obs_id=o['id'],photo_id=p['id'],taxon=o['taxon'],target_taxon=taxon,literature_state=state,taxon_id=o['taxon_id'],frame='flowering_annotated' if annot else 'research_grade_all',license='cc-by',attribution=p['attribution'],url=p['url'].replace('/square.','/medium.'),split='species_bias'))
            if n==10:break
        if n==10:break
    receipts.append(dict(taxon=taxon,literature_state=state,n=n,queries=rec));print(taxon,n,flush=True)
def fetch(r):
    f=C/'images'/f"{r['photo_id']}.jpg"
    if not f.exists():
        for i in range(3):
            try:
                res=requests.get(r['url'],timeout=30);res.raise_for_status();f.write_bytes(res.content);break
            except requests.RequestException:
                if i==2:raise
                time.sleep(i+1)
    data=f.read_bytes();im=ImageOps.exif_transpose(Image.open(io.BytesIO(data)));r['sha256']=hashlib.sha256(data).hexdigest();r['size']=list(im.size)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:list(ex.map(fetch,rows))
font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',15)
for start in range(0,len(rows),12):
    q=rows[start:start+12];sheet=Image.new('RGB',(1040,840),'white');d=ImageDraw.Draw(sheet)
    for i,r in enumerate(q):
        im=ImageOps.exif_transpose(Image.open(C/'images'/f"{r['photo_id']}.jpg")).convert('RGB');im.thumbnail((250,250));x=i%4*260+(260-im.width)//2;y=i//4*280+25+(250-im.height)//2
        sheet.paste(im,(x,y));d.text((i%4*260+3,i//4*280+3),f"{r['ordinal']} | {r['target_taxon'].replace('Cirsium ','C. ')}",font=font,fill='black')
        r.update(sheet=start//12+1,sheet_x=x,sheet_y=y,sheet_w=im.width,sheet_h=im.height)
    sheet.save(C/'contact'/f'sheet{start//12+1}.jpg',quality=92)
(D/'roster.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False));(D/'roster_receipt.json').write_text(json.dumps(receipts,indent=2));print('total',len(rows),flush=True)
