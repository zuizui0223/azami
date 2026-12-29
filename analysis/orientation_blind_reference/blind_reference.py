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
    assert re.fullmatch(r'B[0-9]{5}',rid)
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
    d=unseal(a.input/'blind-review-roster.aesgcm','orientation-blind-review-v1',{k:str for k in KEY})
    rec=json.loads((a.input/'roster_receipt.json').read_text())
    assert len(d)==rec['blind_review_n']==447 and d.review_id.is_unique and not d.obs_id.duplicated().any()
    assert set(d.review_id)=={f'B{i:05d}' for i in range(1,len(d)+1)}
    a.output.mkdir(parents=True,exist_ok=True)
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
    s=dict(n_roster=len(reports),status_counts=dict(counts),orientation_metadata_counts={k:sum(o.get(k,False) for o in reports) for k in fields},
        image_plane_reference_only=True,physical_camera_attitude_validated=False,
        no_source_ids_urls_or_prediction_fields_exported=True,encrypted_sha256=hashlib.sha256(packet).hexdigest())
    (a.output/'receipt.json').write_text(json.dumps(s,indent=2));print(json.dumps(s),flush=True)
if __name__=='__main__':main()
