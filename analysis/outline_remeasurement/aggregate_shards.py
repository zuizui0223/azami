"""Verify every original archived row and output encrypted observation medians."""
from pathlib import Path
import io,gzip,json,sys
import pandas as pd,numpy as np
from remeasure_outline import unseal,seal,EXPECTED_HEADS,EXPECTED_PHOTOS,KEY
def main(root,out):
 out.mkdir(parents=True,exist_ok=True)
 data=[];receipts=[]
 for i in range(512):
  p=root/f'outline-shard-group-{i//2}'/str(i)/f'outline-{i:04d}.aesgcm'
  d=pd.read_csv(io.BytesIO(gzip.decompress(unseal(p,f'azami-outline-output-{i}'))),dtype={'photo_id':str,'obs_id':str,'queue_id':str})
  r=json.loads((p.parent/'receipt.json').read_text());assert r['shard']==i and r['limit']==0 and r['n_input']==len(d)
  data.append(d);receipts.append(r)
 d=pd.concat(data,ignore_index=True)
 assert len(d)==EXPECTED_HEADS and not d.duplicated(KEY).any() and d.photo_id.nunique()==EXPECTED_PHOTOS
 assert len({(r['method'],r['model_revision']) for r in receipts})==1
 d['ratio']=d.projected_axis_extent_ratio.where(d.status.eq('measured'))
 obs=d.groupby('obs_id').agg(n_heads=('status','size'),n_shape_measured=('ratio','count'),projected_axis_extent_ratio_median=('ratio','median'))
 seal(gzip.compress(obs.to_csv().encode(),mtime=0),out/'observation-outline.aesgcm','azami-outline-observation-v1')
 report=dict(heads=len(d),observations=len(obs),photos=d.photo_id.nunique(),statuses=d.status.value_counts().to_dict(),observations_with_shape=int(obs.n_shape_measured.gt(0).sum()),method=receipts[0]['method'],model_revision=receipts[0]['model_revision'],note='New projected ratio; no overwriting frozen traits; old eligibility not assumed.')
 (out/'aggregate_receipt.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
