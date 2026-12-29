"""Audit camera roll/pitch availability in saved thumbnails and original header.
EXIF Orientation is display orientation, not camera level. GPS heading isn't roll."""
import json,re,requests,concurrent.futures,io,glob,sys
from pathlib import Path
from PIL import Image,ExifTags
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
manifest=json.loads((D/'roster.json').read_text())
patterns=rb'(?:CameraRoll|CameraPitch|GimbalRollDegree|GimbalPitchDegree|PoseRollDegrees|PosePitchDegrees|FlightRollDegree|FlightPitchDegree|RollAngle|PitchAngle|GravityVector|Accelerometer)'
def examine(data):
    exif=[]
    try:
        im=Image.open(io.BytesIO(data));e=im.getexif()
        exif=[ExifTags.TAGS.get(k,str(k)) for k in e]
        try:
            exif+=['GPS:'+ExifTags.GPSTAGS.get(k,str(k)) for k in e.get_ifd(34853)]
        except Exception:pass
        try:
            exif+=['EXIF:'+ExifTags.TAGS.get(k,str(k)) for k in e.get_ifd(34665)]
        except Exception:pass
    except Exception as v:return dict(parse='failed',error=type(v).__name__,gravity_field_markers=[])
    return dict(parse='ok',exif_tag_names=sorted(exif),gravity_field_markers=sorted({m.decode() for m in re.findall(patterns,data,re.I)}))
def fetch(r):
    try:
        with requests.get(r['original_url'],headers={'Range':'bytes=0-262143'},stream=True,timeout=25) as s:
            s.raise_for_status();data=b''
            for chunk in s.iter_content(32768):
                data+=chunk
                if len(data)>=262144:break
            return dict(photo_id=r['photo_id'],status=s.status_code,bytes=len(data),**examine(data))
    except Exception as e:return dict(photo_id=r['photo_id'],parse='download_failed',error=type(e).__name__)
thumbs=[]
for p in ['pose_data/images','pose_confirm/images','flower','photos','pose_multiview/images']:
    for f in sorted((ROOT/p).glob('*.jpg')):
        if not f.stem.isdigit():continue
        thumbs.append(dict(photo_id=f.stem,cache=p,**examine(f.read_bytes())))
# First image from each fixed multiview observation: no result-based sampling
r=[r for r in manifest if r['photo_slot']==1]
if '--reuse-originals' in sys.argv:
    orig=json.loads((D/'exif_audit.json').read_text())['originals'];assert [x['photo_id'] for x in orig]==[x['photo_id'] for x in r]
else:
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:orig=list(ex.map(fetch,r))
out=dict(thumbnail_n=len(thumbs),thumbnail_unique_n=len({r['photo_id'] for r in thumbs}),thumbnail_exif_n=sum(bool(r.get('exif_tag_names')) for r in thumbs),thumbnail_gravity_marker_n=sum(bool(r.get('gravity_field_markers')) for r in thumbs),original_requested=len(r),original_parsed=sum(x['parse']=='ok' for x in orig),original_exif_n=sum(bool(x.get('exif_tag_names')) for x in orig),original_gravity_marker_n=sum(bool(x.get('gravity_field_markers')) for x in orig),originals=orig,thumbnail_details=thumbs)
(D/'exif_audit.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items() if not isinstance(v,list)})
