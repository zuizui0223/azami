"""Check the frozen independent packet. Score only a complete adjudicated return."""
from pathlib import Path
from zipfile import ZipFile
import sys, hashlib, json, tempfile, subprocess
import pandas as pd
from PIL import Image
import numpy as np

def require(ok,msg):
    if not ok: raise ValueError(msg)

def check(ann,pred,qc):
    archives=[]
    for path,digest in zip([ann,pred,qc],['1ebc0dac5316fa6b3c394f014f055facef6fa15c6b52c437932fdf62e60ea35c','94e7582a795d88251bb32534b0a60ed8b66459f4eb8bbe133dafb5f3adff7642','4c39fe51b155d0eb09038e470088ababce4367f740a476dc38127d801d2e0087']):
        with open(path,'rb') as f: require(hashlib.file_digest(f,'sha256').hexdigest()==digest,'archive mismatch')
        archives.append(ZipFile(path))
    a,p,q=archives
    def read(z,name):return pd.read_csv(z.open(name),keep_default_na=False)
    d=read(a,'image_dimensions.csv').set_index('audit_id',verify_integrity=True)
    tasks=read(a,'detector_independent_audit_assignments.csv')
    k=read(q,'detector_independent_audit_private_key.csv')
    s=read(p,'screening_results.csv').set_index('queue_id',verify_integrity=True)
    boxes=read(p,'yolo_crop_metadata.csv')
    meta=json.loads(p.read('detector_audit_model_provenance.json'))
    require(meta['weight_sha256']==json.load(open('audit13.json'))['weight_sha256'],'checkpoint mismatch')
    require(len(d)==1000 and set(s.index)==set(d.index)==set(k.audit_id) and k.photo_id.nunique()==1000,'photo mismatch')
    require(set(s.screen_status)<= {'detected','no_detection'},'screen failure')
    require(set(boxes.queue_id)<=set(d.index) and (boxes.groupby('queue_id').size().reindex(s.index,fill_value=0)==s.n_detections).all(),'box count')
    require(not tasks.duplicated(['annotator_id','audit_id']).any() and set(tasks.audit_id)==set(d.index),'assignments')
    for row in d.itertuples():
        with Image.open(a.open('images/'+row.filename)) as im:
            require(im.size==(row.width,row.height),'size')
            im.verify()
    print(json.dumps(dict(images=len(d),species=k.taxon_name.nunique(),blocks=k.spatial_block.nunique(),assignments=tasks.groupby('annotator_id').size().to_dict(),double=int((tasks.groupby('audit_id').size()==2).sum()),template_rows=len(read(a,'detector_independent_audit_annotation_template.csv')),audit_threshold=meta['audit_inference_minimum_confidence'],production_threshold=meta['production_confidence_threshold'],checkpoint_matches=True,dimensions_verified=True),indent=2))
    for z in archives:z.close()
    return d,boxes

def prepare(g,d):
    require(set(g.audit_id)==set(d.index),'incomplete or unmatched IDs')
    require(g.annotation_status.isin(['accepted','adjudicated']).all(),'not final')
    coords=['gt_x1','gt_y1','gt_x2','gt_y2']
    for i,t in g.groupby('audit_id'):
        kind=t.assessability.iloc[0]
        require(t.assessability.nunique()==1 and kind in ['assessable','no_target','unassessable'],'invalid state')
        if kind!='assessable':
            require(len(t)==1 and t[coords+['gt_label','gt_index']].eq('').all().all(),'unexpected box')
        else:
            require(t.gt_label.eq('visible_capitulum').all() and t.gt_index.ne('').all() and t.gt_index.is_unique and not t.duplicated(coords).any(),'invalid label')
            for x,y,r,b in t[coords].to_numpy(float):
                require(0<=x<r<=d.loc[i,'width'] and 0<=y<b<=d.loc[i,'height'],'invalid coordinates')
    # The legacy evaluator expects an assessable row with no box for a true negative.
    out=g.copy()
    out.loc[out.assessability=='no_target','assessability']='assessable'
    return out

def score(g,d,boxes,engine,dest):
    with tempfile.TemporaryDirectory() as tmp:
        a=Path(tmp)/'a.csv';p=Path(tmp)/'p.csv'
        prepare(g,d).to_csv(a,index=False);boxes.to_csv(p,index=False)
        subprocess.run([sys.executable,str(engine),'--predictions',str(p),'--annotations',str(a),'--min-yolo-conf','0.25','--iou-threshold','0.5','--out-dir',str(dest)],check=True)

if __name__=='__main__':
    require(len(sys.argv) in [4,7],'python detector14.py ann.zip pred.zip qc.zip [final.csv evaluator.py private_output]')
    d,b=check(*sys.argv[1:4])
    if len(sys.argv)==7:score(pd.read_csv(sys.argv[4],dtype=str,keep_default_na=False),d,b,*sys.argv[5:])
