from pathlib import Path
import cv2,numpy as np,pandas as pd
from matched_boxes import load_matches
from remeasure_outline import grab,crop,projected,seeded
from PIL import Image
def main():
 cv2.setNumThreads(1);rows=[]
 for i,full,r,b,_ in load_matches(Path('private')):
  if b is None:continue
  c,box=crop(full,b);x,y,X,Y=b;w,h=full.size
  l=max(0,int(x-.12*(X-x)));t=max(0,int(y-.12*(Y-y)));ref=r[t:t+c.height,l:l+c.width]
  old=grab(c,box);fallback=seeded(c,box)
  for method,m in [('original',old),('seeded',fallback),('cascade',old if np.isfinite(projected(old)) else fallback)]:
   rr=projected(ref);v=projected(m);rows.append(dict(i=i,method=method,valid=np.isfinite(v),iou=(m&ref).sum()/(m|ref).sum(),logerr=abs(np.log(v/rr)) if np.isfinite(v) else np.nan))
 d=pd.DataFrame(rows);print(d.groupby('method').agg(valid=('valid','sum'),iou=('iou','mean'),logerr=('logerr','median')).to_string())
 bad=d[(d.method=='original')&~d.valid].i;print('failure subset',len(bad));print(d[d.i.isin(bad)].groupby('method').agg(valid=('valid','sum'),iou=('iou','mean'),logerr=('logerr','median')).to_string())
 d.to_csv('private/fallback_benchmark_private.csv',index=False)
if __name__=='__main__':main()
