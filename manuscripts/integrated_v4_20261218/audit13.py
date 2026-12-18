"""Read original ZIPs without loading model objects. Emit aggregate diagnostics only."""
import sys, zipfile, hashlib, json
import numpy as np
import pandas as pd
def archive(path, sha):
    with open(path,'rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==sha
    return zipfile.ZipFile(path)
model=archive(sys.argv[1],'2bc7cc49c2f213d4a5c5dab96e42fcdda7ceda23ffc3130520a5dd44b8c76c05')
weights=model.read('recovery/model/weights/best.pt')
digest=hashlib.sha256(weights).hexdigest()
training=json.loads(model.read('recovery/model/bootstrap_training_provenance.json'))
assert digest==training['best_weight_sha256']=='4078e0510532852681b65ee529cd82237b649ec99b17c4ca5f1da460a62d2bed'
dataset=json.loads(model.read('recovery/dataset/bootstrap_dataset_provenance.json'))
z=archive(sys.argv[2],'5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b')
base='exhaustive_merged/'
report=json.loads(z.read(base+'exhaustive_continuous_merge_report.json'))
out={'weight_bytes':len(weights),'weight_sha256':digest,'training':{k:training[k] for k in ['target','epochs','initialization','batch','device','imgsz','ultralytics_version','training_labels']},'pseudo_labels':dataset,'summary':{k:v for k,v in report.items() if k.startswith('n_')},'merge_git':z.read(base+'git_sha.txt').decode().strip(),'traits':{}}
traits={'orientation_angle_degrees':'orientation','corolla_lab_chroma':'colour','shape_aspect_ratio':'shape'}
def frame(level,columns):
    with z.open(base+'exhaustive_continuous_'+level+'_level.csv') as f:
        parts=[]
        for batch in pd.read_csv(f,usecols=columns,encoding='utf-8-sig',dtype={'obs_id':'int64','photo_id':'int64'},chunksize=25000):
            if level=='head':
                assert batch.orientation_reference.eq('exif_oriented_image_vertical').all()
                batch=batch.drop(columns='orientation_reference')
                for k,v in traits.items():
                    batch[k]=batch[k].where(batch[v+'_status'].eq('usable'))
                    batch=batch.drop(columns=v+'_status')
            parts.append(batch)
        return pd.concat(parts,ignore_index=True)
h=frame('head',['obs_id','photo_id','yolo_conf','orientation_reference',*traits,*[v+'_status' for v in traits.values()]])
o=frame('observation',['obs_id','n_heads_observation','n_photos_observation']+[k+s for k in traits for s in ['_median','_n_usable_heads']]).set_index('obs_id',verify_integrity=True).sort_index()
assert len(h)==report['n_detected_heads'] and len(o)==report['n_observations_with_detected_heads']
assert h.groupby('obs_id').size().equals(o.n_heads_observation)
assert h.groupby('obs_id').photo_id.nunique().equals(o.n_photos_observation)
out['multiple_detected_photos']=int((o.n_photos_observation>1).sum())
out['min_stored_confidence']=float(h.yolo_conf.min())
out['orientation_reference']='exif_oriented_image_vertical'
for k,v in traits.items():
    x=h[['obs_id','photo_id',k]].dropna(subset=[k])
    by=x.groupby('obs_id')[k]
    med=by.median().reindex(o.index)
    count=by.count().reindex(o.index,fill_value=0)
    matched=np.isclose(med,o[k+'_median'],rtol=0,atol=1e-10,equal_nan=True)
    assert matched.all() and count.equals(o[k+'_n_usable_heads']),k
    pm=x.groupby(['obs_id','photo_id'])[k].median().groupby(level=0)
    diff=(pm.median()-med).abs()
    out['traits'][k]={'numeric_heads':len(x),'obs_with_value':int(med.notna().sum()),'obs_with_multiple_usable_photos':int((pm.size()>1).sum()),'different_from_median_of_photo_medians':int((diff>1e-10).sum()),'obs_checked_including_missing':len(o),'count_or_median_mismatches':0}
print(json.dumps(out,indent=2))
