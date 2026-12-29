"""Frozen validity gate evaluation on same 11,790 archived production heads.
No raw identifiers, coordinates, URLs, images or unsealed measurements in outputs.
"""
import argparse,hashlib,io,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
sys.path.insert(0,str(Path.cwd()/'analysis/orientation_production'))
from production import unseal,seal,KEY,BOX,ANGLE,CLIM
MODEL_SHA='df031a080c14a82c35a905ab3d2fef0e801fbfbb79f5b7404250defdd6df7cb8'
METHODS=['legacy_replay','pose','view_gate','tta_pose','tta_gate','validity_only','flowering_only']
def measure(a):
    from concurrent.futures import ThreadPoolExecutor
    import requests,torch
    from PIL import Image
    from validity_model import encoder,infer
    torch.set_num_threads(2)
    assert hashlib.sha256(a.model.read_bytes()).hexdigest()==MODEL_SHA
    model=json.loads(a.model.read_text());enc=encoder()
    df=unseal(a.input/f'heads-{a.shard:02d}.aesgcm',f'orientation-heads-{a.shard}',{k:str for k in KEY})
    a.output.mkdir(parents=True,exist_ok=True)
    def get(g):
        try:
            urls=g.selected_image_url.unique();assert len(urls)==1
            r=requests.get(urls[0],timeout=(8,25),headers={'User-Agent':'Cirsium-photo-research/1.0 (validity audit)'})
            r.raise_for_status();im=Image.open(io.BytesIO(r.content)).convert('RGB');im.load()
            return g,im
        except Exception:return g,None
    rows=[]
    groups=[g for _,g in df.groupby('photo_id',sort=False)]
    with ThreadPoolExecutor(max_workers=8) as pool:
        for off in range(0,len(groups),32):
            for g,im in pool.map(get,groups[off:off+32]):
                for r in g.to_dict('records'):
                    z={k:r[k] for k in KEY};z['validity_status']='download_failed'
                    if im is None:rows.append(z);continue
                    try:
                        x,y,X,Y=map(float,[r[k] for k in BOX]);dx=X-x;dy=Y-y;w,h=im.size
                        if dx<=0 or dy<=0 or x<0 or y<0 or X>w+1 or Y>h+1:raise ValueError()
                        crop=im.crop((max(0,int(x-.12*dx)),max(0,int(y-.12*dy)),min(w,int(X+.12*dx)),min(h,int(Y+.12*dy))))
                        if min(crop.size)<8:raise ValueError()
                        # Match development and fresh blind render exactly.
                        crop.thumbnail((640,640),Image.Resampling.LANCZOS)
                        safe=Image.new('RGB',crop.size);safe.paste(crop)
                        b=io.BytesIO();safe.save(b,'JPEG',quality=91,optimize=True);b.seek(0)
                        rgb=np.array(Image.open(b).convert('RGB'))
                        p,q=infer(enc,model,rgb);z.update(validity_p=p,flowering_p=q,validity_status='measured')
                    except Exception as e:z['validity_status']='measurement_failed';z['failure_type']=type(e).__name__
                    rows.append(z)
            if off%128==0:print('shard',a.shard,'photos finished',min(off+32,len(groups)),'/',len(groups),flush=True)
    out=pd.DataFrame(rows);assert len(out)==len(df) and not out.duplicated(KEY).any()
    seal(out,a.output/f'validity-{a.shard:02d}.aesgcm',f'orientation-validity-{a.shard}')
    receipt=dict(shard=a.shard,n=len(out),statuses=out.validity_status.value_counts().to_dict())
    (a.output/f'receipt-{a.shard:02d}.json').write_text(json.dumps(receipt))
    print(json.dumps(receipt),flush=True)
def within_cell_diag(d,methods):
    """Pilot only — never title 'R2 replay'. Same cell/taxon support per comparison.
    Equal taxon weights; fixed cell median climate and within-taxon centering.
    No 24 rarefactions, section or spatial covariance. Cluster-robust taxon SE.
    """
    import statsmodels.api as sm
    cols=CLIM+methods
    a=d.dropna(subset=cols).groupby(['accepted_key','cell_y','cell_x'],as_index=False)[cols].median()
    a=a[a.groupby('accepted_key').accepted_key.transform('size')>=3].copy()
    w=1/a.groupby('accepted_key').accepted_key.transform('size').to_numpy()
    centered=a[cols]-a.groupby('accepted_key')[cols].transform('mean')
    sd=np.sqrt(np.average(centered[CLIM]**2,axis=0,weights=w))
    assert np.all(sd>0)
    x=centered[CLIM]/sd
    out={'n_observations_before_cell_collapse':int(len(d.dropna(subset=cols))),'n_cells':len(a),'n_taxa':int(a.accepted_key.nunique()),'method_results':{}}
    for m in methods:
        y=centered[m];s=np.sqrt(np.average(y*y,weights=w))
        if s<=0:continue
        res=sm.WLS(y/s,x,weights=w).fit(cov_type='cluster',cov_kwds={'groups':a.accepted_key})
        ci=res.conf_int()
        out['method_results'][m]={c:dict(beta=float(res.params[c]),ci95=[float(v) for v in ci.loc[c]],deg_per_climate_sd=float(res.params[c]*s)) for c in CLIM}
    return out
def summarize(a):
    from statsmodels.stats.proportion import proportion_confint
    h=unseal(a.aggregate/'head-comparisons.aesgcm','orientation-head-comparisons-v1',{k:str for k in KEY})
    o=unseal(a.aggregate/'observation-comparisons.aesgcm','orientation-observation-comparisons-v1',{'obs_id':str})
    v=pd.concat([unseal(a.input/f'validity-{i:02d}.aesgcm',f'orientation-validity-{i}',{k:str for k in KEY}) for i in range(16)],ignore_index=True)
    assert len(h)==len(v)==11790 and len(o)==3020 and not v.duplicated(KEY).any()
    h=h.merge(v,on=KEY,validate='one_to_one')
    h['validity_only']=h.tta_pose.where(h.validity_p>=.5)
    h['flowering_only']=h.tta_pose.where((h.validity_p>=.5)&(h.flowering_p>=.5))
    dp=o.drop(columns=[m for m in METHODS if m in o]).join(h.groupby('obs_id')[METHODS].median(),on='obs_id',validate='one_to_one')
    assert len(dp)==3020
    a.output.mkdir(parents=True,exist_ok=True)
    s=dict(n_heads=len(h),n_photos=int(h.photo_id.nunique()),n_observations=len(dp),n_taxa=int(dp.accepted_key.nunique()),model_sha=MODEL_SHA,head_statuses=v.validity_status.value_counts().to_dict(),methods={},by_archived_direction={},climate_balance={},matched_sample_diagnostic={})
    for m in METHODS:
        q=dp[dp[m].notna()];e=q[m]-q[ANGLE]
        s['methods'][m]=dict(n=len(q),n_heads=int(h[m].notna().sum()),n_taxa=int(q.accepted_key.nunique()),n_cells=int(q.groupby(['accepted_key','cell_y','cell_x']).ngroups),median_difference=float(e.median()),median_abs_difference=float(e.abs().median()))
        s['climate_balance'][m]={c:float((q[c].mean()-dp[c].mean())/dp[c].std()) for c in CLIM}
    for k,mask in [('up',dp[ANGLE]<60),('lateral',dp[ANGLE].between(60,120,inclusive='left')),('down',dp[ANGLE]>=120)]:
        q=dp[mask];s['by_archived_direction'][k]={'n':len(q),'retained':{m:int(q[m].notna().sum()) for m in METHODS}}
    # Same cells for primary validity-only vs legacy, then same cells for two gates.
    # Not the full 157493-observation R2 model; post-gate selection affects support.
    s['matched_sample_diagnostic']['primary_validity_vs_legacy']=within_cell_diag(dp,['legacy_replay','tta_pose','validity_only'])
    s['matched_sample_diagnostic']['all_gates']=within_cell_diag(dp,['legacy_replay','tta_pose','validity_only','flowering_only','tta_gate'])
    seal(h,a.output/'validity-head-comparisons.aesgcm','orientation-validity-head-comparison-v1')
    (a.output/'production-validity-summary.json').write_text(json.dumps(s,indent=2,allow_nan=False))
    print(json.dumps(s,allow_nan=False),flush=True)
def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='mode',required=True)
    m=sub.add_parser('measure')
    for k in ['input','output','model']:m.add_argument('--'+k,type=Path,required=True)
    m.add_argument('--shard',type=int,required=True)
    s=sub.add_parser('summarize')
    for k in ['input','output','aggregate']:s.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();{'measure':measure,'summarize':summarize}[a.mode](a)
if __name__=='__main__':main()
