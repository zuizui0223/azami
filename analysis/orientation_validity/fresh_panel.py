"""Create a strictly blinded image-only review packet. The only decrypted
material leaving Actions is an encrypted, metadata-stripped crop packet for
the authorized workspace recipient. No source record/URL/ID or predicted
values are included. The original roster is retained in the original seal.
"""
import argparse, collections, csv, hashlib, io, json, os, re, sys, zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from PIL import Image
from cryptography.hazmat.primitives import hashes, serialization
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'orientation_production'))
try:
    from production import unseal,BOX,KEY
except ImportError:
    sys.path.insert(0,str(Path.cwd()/'analysis/orientation_production'))
    from production import unseal,BOX,KEY

AAD=b'azami-blind-crop-review-v1'
def envelope(data,public):
    session=AESGCM.generate_key(bit_length=256);nonce=os.urandom(12)
    wrapped=public.encrypt(session,padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=AAD))
    return len(wrapped).to_bytes(2,'big')+wrapped+nonce+AESGCM(session).encrypt(nonce,data,AAD)

def crop(row):
    rid=row['review_id']
    assert re.fullmatch(r'F[0-9]{5}',rid)
    o=dict(review_id=rid,status='download_failed')
    try:
        r=requests.get(row['selected_image_url'],timeout=(10,30),
                       headers={'User-Agent':'Cirsium-photo-research/1.0 (blind internal reference review)'})
        r.raise_for_status()
        im=Image.open(io.BytesIO(r.content));im.load()
    except Exception:return o,None
    # Only existence counts; never export GPS coordinates, timestamps or XMP.
    try:
        ex=im.getexif()
        gps=ex.get_ifd(34853) if 34853 in ex else {}
        o.update(exif_present=bool(ex),exif_orientation_present=274 in ex,
                 gps_image_direction_present=17 in gps)
        raw=im.info.get('xmp') or im.info.get('XML:com.adobe.xmp') or b''
        if isinstance(raw,str):raw=raw.encode()
        o['xmp_attitude_fields_present']=bool(re.search(rb'(PosePitchDegrees|PoseRollDegrees|GimbalPitchDegree|GimbalRollDegree|FlightPitchDegree|FlightRollDegree)',raw,re.I))
    except Exception:
        o.update(exif_present=False,exif_orientation_present=False,gps_image_direction_present=False,xmp_attitude_fields_present=False)
    o['status']='box_failed'
    try:
        x,y,X,Y=map(float,[row[k] for k in BOX])
        dx=X-x;dy=Y-y;w,h=im.size
        if dx<=0 or dy<=0 or x<0 or y<0 or X>w+1 or Y>h+1:raise ValueError()
        # Exactly the candidate's original-view crop. Do not auto-rotate EXIF.
        crop=im.convert('RGB').crop((max(0,int(x-.12*dx)),max(0,int(y-.12*dy)),
                    min(w,int(X+.12*dx)),min(h,int(Y+.12*dy))))
        if min(crop.size)<8:raise ValueError()
        # Cap resolution without upsampling; no metadata copied from originals.
        crop.thumbnail((640,640),Image.Resampling.LANCZOS)
        safe=Image.new('RGB',crop.size);safe.paste(crop)
        out=io.BytesIO();safe.save(out,'JPEG',quality=91,optimize=True)
        o.update(status='ready',width=safe.width,height=safe.height)
        return o,out.getvalue()
    except Exception:return o,None

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--input',type=Path,required=True);ap.add_argument('--recipient',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    old=unseal(a.input/'blind-review-roster.aesgcm','orientation-blind-review-v1',{k:str for k in KEY})
    assert len(old)==447
    roster=pd.concat([unseal(a.input/f'roster-{i:02d}.aesgcm',f'orientation-roster-{i}',{'obs_id':str}) for i in range(16)],ignore_index=True)
    heads=pd.concat([unseal(a.input/f'heads-{i:02d}.aesgcm',f'orientation-heads-{i}',{k:str for k in KEY}) for i in range(16)],ignore_index=True)
    assert len(roster)==3020 and len(heads)==11790
    exclude=set(old.obs_id)
    for path in [Path('analysis')/v for v in [
        'orientation_pose/manifest.json','orientation_pose/confirmation_manifest.json',
        'orientation_validation/fresh_manifest.json','outline_ecology/anatomy_v2_independent/manifest.json',
        'orientation_view_pose/roster.json','orientation_view_pose/flowering_roster.json',
        'orientation_bias/manifest.json']]:
        exclude.update(str(r['obs_id']) for r in json.loads(path.read_text()))
    r=roster[~roster.obs_id.isin(exclude)].copy()
    r['stratum']=pd.cut(r['orientation_image_vertical_angle'],[-1,60,120,181],right=False,labels=['up','lateral','down'])
    def h(x):return hashlib.sha256(('validity_holdout_20261229|'+str(x)).encode()).hexdigest()
    r['_hash']=r.obs_id.map(h);r['_taxhash']=r.accepted_key.map(h)
    r=r.sort_values('_hash');r['_rank']=r.groupby(['stratum','accepted_key'],observed=True).cumcount()
    r=r.sort_values(['_rank','_taxhash','_hash'])
    picks=[]
    quota={'up':100,'lateral':100,'down':160}
    for cat,n in quota.items():
        v=r[r.stratum==cat].head(n);assert len(v)==n
        picks.append(v)
    r=pd.concat(picks)
    d=heads[heads.obs_id.isin(r.obs_id)&~heads.photo_id.isin(old.photo_id)].copy()
    d['_hash']=(d.queue_id+':'+d.det_index).map(h)
    d=d.sort_values('_hash').drop_duplicates('obs_id').drop(columns=['_hash','shard'])
    assert len(d)==360 and d.obs_id.is_unique
    assert not (set(d.obs_id)&set(old.obs_id)) and not (set(d.photo_id)&set(old.photo_id))
    d['review_id']=['F%05d'%i for i in range(1,len(d)+1)]
    a.output.mkdir(parents=True,exist_ok=True)
    from production import seal
    seal(d,a.output/'fresh-roster.aesgcm','orientation-validity-fresh-v1')
    assert set(d.review_id)=={f'F{i:05d}' for i in range(1,len(d)+1)}
    p=serialization.load_pem_public_key(a.recipient.read_bytes())
    reports=[];buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
        with ThreadPoolExecutor(max_workers=8) as pool:
            # Fixed roster and ordering; never replace failed cases.
            for i,(o,b) in enumerate(pool.map(crop,d.sort_values('review_id').to_dict('records')),1):
                reports.append(o)
                if b is not None:z.writestr('crops/'+o['review_id']+'.jpg',b)
                if i%50==0:print('blind crops processed',i,flush=True)
        # Per-review only outcome and PNG/JPEG dimensions, no provenance rows.
        z.writestr('review_manifest.json',json.dumps([{k:o[k] for k in ('review_id','status','width','height') if k in o} for o in reports],indent=2))
    packet=envelope(buf.getvalue(),p)
    (a.output/'review-crops.envelope').write_bytes(packet)
    fields=['exif_present','exif_orientation_present','gps_image_direction_present','xmp_attitude_fields_present']
    counts=collections.Counter(o['status'] for o in reports)
    s=dict(selection_by_archived_direction=quota,excluded_previous_blind_observations=len(old),selected_taxa=int(r.accepted_key.nunique()),n_roster=len(reports),status_counts=dict(counts),orientation_metadata_counts={k:sum(o.get(k,False) for o in reports) for k in fields},
        image_plane_reference_only=True,physical_camera_attitude_validated=False,
        no_source_ids_urls_or_prediction_fields_exported=True,encrypted_sha256=hashlib.sha256(packet).hexdigest())
    (a.output/'receipt.json').write_text(json.dumps(s,indent=2));print(json.dumps(s),flush=True)
if __name__=='__main__':main()
