"""Production orientation audit. Raw observation IDs, coordinates and photo URLs
stay in authenticated ciphertext; public outputs are only pooled diagnostics.
Original angles are archived observation values, NOT reference truth.
"""
import argparse, hashlib, gzip, io, json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

D=Path(__file__).resolve().parent
SEED='20261229'
ANGLE='orientation_image_vertical_angle'
CLIM=['chelsa_bio12','chelsa_bio01','chelsa_rsds_mean','chelsa_bio04','chelsa_bio15']
BOX=['bbox_x1','bbox_y1','bbox_x2','bbox_y2']
METHODS=['legacy_replay','pose','view_gate','tta_pose','tta_gate']
KEY=['queue_id','det_index','photo_id','obs_id']
SHARDS=16

def hashkey(s):return hashlib.sha256((SEED+'|'+str(s)).encode()).hexdigest()
def cipher():return AESGCM(bytes.fromhex(os.environ['AZAMI_METADATA_KEY']))
def seal(df,path,aad):
    nonce=os.urandom(12);path.write_bytes(nonce+cipher().encrypt(nonce,gzip.compress(df.to_csv(index=False).encode(),mtime=0),aad.encode()))
def unseal(path,aad,dtypes=None):
    b=path.read_bytes()
    return pd.read_csv(io.BytesIO(gzip.decompress(cipher().decrypt(b[:12],b[12:],aad.encode()))),dtype=dtypes,low_memory=False)
def read_axis(root):
    meta=json.loads((root/'aggregate_receipt.json').read_text())
    assert meta['method']=='legacy_axis' and (meta['heads'],meta['photos'])==(1255791,637745)
    d=unseal(root/'observation-outline.aesgcm','azami-outline-observation-v1',{'obs_id':str})
    x=d.set_index('obs_id',verify_integrity=True)['projected_axis_extent_ratio_median']
    assert len(x)==meta['observations'] and x.notna().sum()==meta['observations_with_shape']
    return x

def balanced(frame,n):
    """Round-robin across hash-ordered occupied cells, fixed within-cell hash.
    Small taxa include all observations. No phenotype or climate in ordering."""
    d=frame.copy()
    assert d.obs_id.is_unique
    d['cell_y']=np.floor(d.latitude+90).clip(0,179).astype(int)
    d['cell_x']=np.floor(d.longitude+180).clip(0,359).astype(int)
    d['_cell']=d.cell_y.astype(str)+':'+d.cell_x.astype(str)
    d['_cell_hash']=d._cell.map(hashkey)
    d['_hash']=d.obs_id.map(hashkey)
    d=d.sort_values(['_cell_hash','_hash'],kind='stable')
    d['_rank']=d.groupby('_cell',sort=False).cumcount()
    return d.sort_values(['_rank','_cell_hash','_hash'],kind='stable').head(n).drop(columns=['_hash','_cell','_cell_hash','_rank'])

def roster(args):
    # The pinned upstream checkout supplies the exact historical cohort loader.
    from analysis.v4.s1_climate_trait_hypervolume import load_source
    d,_=load_source(args.source,args.receipt,tuple(CLIM[-2:]))
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(args.source,usecols=['obs_id'],dtype={'obs_id':str},low_memory=False)
    d['obs_id']=raw.loc[d.index,'obs_id']
    assert d.obs_id.is_unique
    x=d.obs_id.map(read_axis(args.axis));d=d.loc[np.isfinite(x)&x.gt(0)].copy()
    assert (len(d),d.accepted_key.nunique())==(157493,241)
    d['source_population_n']=d.groupby('accepted_key').obs_id.transform('size')
    d['range_state']='native'
    d['frame']='R1_R2_native_complete_case'
    picked=pd.concat([balanced(g,args.n) for _,g in d.groupby('accepted_key',sort=True)],ignore_index=True)
    assert picked.obs_id.is_unique and picked.accepted_key.nunique()==241
    assert len(picked)==int(d.groupby('accepted_key').size().clip(upper=args.n).sum())
    # exclude all development and earlier independent reference observations from
    # manual blind accuracy panels later; retain them in production coverage.
    picked['shard']=picked.obs_id.map(lambda s:int(hashkey(s)[:16],16)%SHARDS)
    ids=set(picked.obs_id)
    args.out.mkdir(parents=True,exist_ok=True)
    rows=[];nh=0;npht=0
    receipt=json.loads((args.manifests/'partition_receipt.json').read_text())
    assert receipt['heads']==1255791 and receipt['photos']==637745 and receipt['nshards']==512
    for i in range(512):
        z=unseal(args.manifests/f'head-{i:04d}.aesgcm',f'azami-outline-input-{i}',{k:str for k in KEY})
        nh+=len(z);npht+=z.photo_id.nunique()
        rows.append(z.loc[z.obs_id.isin(ids),KEY+['selected_image_url']+BOX])
    heads=pd.concat(rows,ignore_index=True)
    assert (nh,npht)==(1255791,637745) and not heads.duplicated(['queue_id','det_index']).any()
    assert heads.selected_image_url.str.startswith('https://').all()
    assert set(heads.obs_id)<=ids
    heads=heads.merge(picked[['obs_id','shard']],on='obs_id',validate='many_to_one')
    for j in range(SHARDS):
        p=picked[picked.shard==j];h=heads[heads.shard==j]
        seal(p,args.out/f'roster-{j:02d}.aesgcm',f'orientation-roster-{j}')
        seal(h,args.out/f'heads-{j:02d}.aesgcm',f'orientation-heads-{j}')
    # Pre-prediction blind reference panel: at most two observations per taxon,
    # one pre-selected detection per observation. No scores, angle or climate
    # in the review input. Prior development/validation observation IDs excluded.
    exclude=set()
    for path in [
        D.parent/'orientation_pose'/'manifest.json',
        D.parent/'orientation_pose'/'confirmation_manifest.json',
        D.parent/'orientation_validation'/'fresh_manifest.json',
        D.parent/'outline_ecology'/'anatomy_v2_independent'/'manifest.json',
        D.parent/'orientation_view_pose'/'roster.json',
        D.parent/'orientation_view_pose'/'flowering_roster.json',
        D.parent/'orientation_bias'/'manifest.json',
    ]:
        exclude.update(str(r['obs_id']) for r in json.loads(path.read_text()))
    avail=picked[picked.obs_id.isin(heads.obs_id)&~picked.obs_id.isin(exclude)]
    blind=pd.concat([balanced(g,2) for _,g in avail.groupby('accepted_key',sort=True)],ignore_index=True)
    review=heads[heads.obs_id.isin(blind.obs_id)].copy()
    review['_hash']=(review.queue_id+':'+review.det_index).map(hashkey)
    review=review.sort_values('_hash').drop_duplicates('obs_id').drop(columns=['_hash','shard'])
    review['review_id']=['B%05d'%i for i in range(1,len(review)+1)]
    assert len(review)==len(blind) and review.obs_id.is_unique
    seal(review,args.out/'blind-review-roster.aesgcm','orientation-blind-review-v1')
    summary=dict(status='authenticated_native_full_cohort_sampled',source_observations=len(d),source_taxa=241,
                 selected_observations=len(picked),selected_taxa=int(picked.accepted_key.nunique()),
                 selected_cells=int(picked[['accepted_key','cell_y','cell_x']].drop_duplicates().shape[0]),
                 observations_with_boxes=int(heads.obs_id.nunique()),selected_photos=int(heads.photo_id.nunique()),
                 selected_heads=len(heads),archived_heads=nh,archived_photos=npht,observations_without_boxes=len(picked)-heads.obs_id.nunique(),
                 planned_max_per_taxon=args.n,shards=SHARDS,seed=SEED,blind_review_n=len(review),blind_review_taxa=int(blind.accepted_key.nunique()),blind_reference_label_status='not_yet_labeled',
                 focal_range_extension='not_in_native_stage')
    (args.out/'roster_receipt.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary),flush=True)

def measure(args):
    import cv2,torch,requests
    from PIL import Image
    from concurrent.futures import ThreadPoolExecutor
    sys.path.insert(0,str(D.parent/'orientation_pose'))
    sys.path.insert(0,str(D.parent/'orientation_view_pose'))
    sys.path.insert(0,str(D.parent/'orientation_validation'))
    from model import PoseNet
    from train_eval import pred,exact_pca
    from view_gate import encoder,features,probability
    from axis import angle
    torch.set_num_threads(2);cv2.setNumThreads(1)
    # Restore exact float32 learned tensor bytes; encoder is original frozen
    # ImageNet v1. Verified tensor-for-tensor locally vs full checkpoint.
    model=PoseNet(pretrained=True)
    b=b''.join(p.read_bytes() for p in sorted((D/'weights').glob('head-*.bin')))
    assert hashlib.sha256(b).hexdigest()=='d73fead408de6178da15e1516dc070ae2b0ca7902b45603db1d7dc937bfe7f44'
    h=torch.load(io.BytesIO(b),weights_only=True,map_location='cpu')
    st=model.state_dict()
    assert set(h)=={k for k in st if not k.startswith(('stem.','low.','high.'))}
    st.update(h);model.load_state_dict(st);model.eval()
    enc=encoder()
    vm=D.parent/'orientation_view_pose'/'view_model.json'
    assert hashlib.sha256(vm.read_bytes()).hexdigest()=='366d46db9b45a0b052738c01fee8c2524447f427ea9204063a1de9eda4bd6c2f'
    clf=json.loads(vm.read_text())
    j=args.shard
    df=unseal(args.input/f'heads-{j:02d}.aesgcm',f'orientation-heads-{j}',{k:str for k in KEY})
    args.out.mkdir(parents=True,exist_ok=True)
    def get(g):
        try:
            urls=g.selected_image_url.unique();assert len(urls)==1
            r=requests.get(urls[0],timeout=(8,25),headers={'User-Agent':'Cirsium-photo-research/1.0 (archived image replay)'})
            r.raise_for_status()
            im=Image.open(io.BytesIO(r.content)).convert('RGB');im.load()
            return g,im
        except Exception:return g,None
    def unit(v):
        l=np.linalg.norm(v)
        return v/l if l>1e-6 else np.array([np.nan,np.nan])
    def inverse(v,k):
        x,y=v;return np.array([(x,y),(-y,x),(-x,-y),(y,-x)][k])
    rows=[]
    groups=[g for _,g in df.groupby('photo_id',sort=False)]
    with ThreadPoolExecutor(max_workers=8) as pool:
        # Bounded batch to avoid queuing decoded full frames for the whole shard.
        for off in range(0,len(groups),32):
            for g,im in pool.map(get,groups[off:off+32]):
                for r in g.to_dict('records'):
                    z={k:r[k] for k in KEY};z['status']='download_failed'
                    if im is None:rows.append(z);continue
                    z['status']='box_failed'
                    try:
                        x,y,X,Y=map(float,[r[k] for k in BOX]);dx=X-x;dy=Y-y;w,h=im.size
                        if dx<=0 or dy<=0 or x<0 or y<0 or X>w+1 or Y>h+1:raise ValueError()
                        head=im.crop((max(0,int(x-.12*dx)),max(0,int(y-.12*dy)),min(w,int(X+.12*dx)),min(h,int(Y+.12*dy))))
                        # Original production crops were JPEG decoded; pose was
                        # validated on crops before JPEG re-encoding, use raw
                        # pixels for pose and an original-style JPEG for legacy.
                        rgb=np.array(head);hh,ww=rgb.shape[:2]
                        if min(hh,ww)<8:raise ValueError()
                        z.update(width=ww,height=hh)
                    except Exception:rows.append(z);continue
                    z['status']='measurement_failed'
                    try:
                        ctx=im.crop((max(0,int(x-.6*dx)),max(0,int(y-.6*dy)),min(w,int(X+.6*dx)),min(h,int(Y+.6*dy))))
                        buff=io.BytesIO();head.save(buff,'JPEG');buff.seek(0)
                        legacy=cv2.cvtColor(np.asarray(Image.open(buff).convert('RGB')),cv2.COLOR_RGB2BGR)
                        q,status=exact_pca(legacy,cv2.cvtColor(np.asarray(ctx),cv2.COLOR_RGB2BGR))
                        z.update(legacy_replay=q,legacy_status=status)
                        f=features(enc,rgb);vp=probability(f,clf['view']);ap=float(probability(f,clf['axis'])[1])
                        a=[];b=[]
                        for k in range(4):
                            kp,*_=pred(model,np.rot90(rgb,k).copy())
                            va=kp[1]-kp[0];vb=kp[1]-kp[2]
                            if k==0:
                                p=angle(va);g=angle(va,vb)
                                z.update(pose=p,view_gate=p if ap>=.5 and g is not None and g<=30 else None,
                                         visibility_p=ap,view_class=int(vp.argmax()),view0_p=float(vp[0]),view1_p=float(vp[1]),view2_p=float(vp[2]),disagreement=g,
                                         base_x=float(kp[0,0]),base_y=float(kp[0,1]),crown_x=float(kp[1,0]),crown_y=float(kp[1,1]),junction_x=float(kp[2,0]),junction_y=float(kp[2,1]))
                            a.append(unit(inverse(va,k)));b.append(unit(inverse(vb,k)))
                        a=np.mean(a,axis=0);b=np.mean(b,axis=0)
                        if np.isfinite(a).all() and np.isfinite(b).all():
                            pa=angle(a);gg=angle(a,b);ra=float(np.linalg.norm(a));rb=float(np.linalg.norm(b))
                            z.update(tta_pose=pa,tta_r_base=ra,tta_r_junction=rb,tta_disagreement=gg,
                                     tta_gate=pa if ap>=.5 and gg is not None and gg<=30 and min(ra,rb)>=np.cos(np.deg2rad(30)) else None)
                        z['status']='measured'
                    except Exception as e:z['failure_type']=type(e).__name__
                    rows.append(z)
            if off%128==0:print('shard',j,'photos finished',min(off+32,len(groups)),'/',len(groups),flush=True)
    out=pd.DataFrame(rows)
    if out.empty:out=pd.DataFrame(columns=KEY+['status'])
    assert len(out)==len(df) and not out.duplicated(['queue_id','det_index']).any()
    seal(out,args.out/f'result-{j:02d}.aesgcm',f'orientation-result-{j}')
    receipt=dict(shard=j,n_input=len(df),photos=int(df.photo_id.nunique()),statuses={k:int(v) for k,v in out.status.value_counts().items()})
    (args.out/f'receipt-{j:02d}.json').write_text(json.dumps(receipt));print(json.dumps(receipt),flush=True)

def summarize(args):
    ro=[];res=[]
    for j in range(SHARDS):
        ro.append(unseal(args.input/f'roster-{j:02d}.aesgcm',f'orientation-roster-{j}',{'obs_id':str}))
        res.append(unseal(args.results/f'result-{j:02d}.aesgcm',f'orientation-result-{j}',{k:str for k in KEY}))
    d=pd.concat(ro,ignore_index=True);h=pd.concat(res,ignore_index=True)
    receipt=json.loads((args.input/'roster_receipt.json').read_text())
    assert len(d)==receipt['selected_observations'] and len(h)==receipt['selected_heads'] and d.obs_id.is_unique
    assert not h.duplicated(['queue_id','det_index']).any() and set(h.obs_id)<=set(d.obs_id)
    args.out.mkdir(parents=True,exist_ok=True)
    for m in METHODS:
        if m not in h:h[m]=np.nan
    # Original pipeline observation aggregation is a head median. Also report
    # photo-equal median to assess the effect of multiple heads per photograph.
    obs=h.groupby('obs_id')[METHODS].median()
    photo=h.groupby(['obs_id','photo_id'])[METHODS].median()
    dp=d.join(obs,on='obs_id',validate='one_to_one').join(photo.groupby('obs_id')[METHODS].median().add_suffix('_photo_equal'),on='obs_id',validate='one_to_one')
    counts=h.groupby('obs_id')[METHODS].count().add_suffix('_n_heads')
    dp=dp.join(counts,on='obs_id',validate='one_to_one')
    def finite(s):return pd.to_numeric(s,errors='coerce').dropna()
    def qq(s):
        a=finite(s)
        return [float(v) for v in a.quantile([0,.1,.25,.5,.75,.9,1])] if len(a) else None
    def comp(g,m):
        q=g[g[m].notna()];e=q[m]-q[ANGLE]
        return dict(n=int(len(q)),median_delta=float(e.median()) if len(q) else None,
                    median_abs_delta=float(e.abs().median()) if len(q) else None,
                    selected_original_angle_median=float(q[ANGLE].median()) if len(q) else None)
    s=dict(**receipt,head_statuses={k:int(v) for k,v in h.status.value_counts().items()},methods={},
           angle_comparison='difference from archived observation medians; NOT error against ground truth',
           gravity_correction='not applied; physical reference unavailable',
           by_original_direction={},climate_selection={})
    tax=d.accepted_key.value_counts()
    cell_total=dp.groupby(['accepted_key','cell_y','cell_x']).size()
    # Report standardized within-taxon covariate changes separately from
    # pooled differences. No individual taxon/cell identifiers public.
    dp['_taxon_n']=dp.groupby('accepted_key').obs_id.transform('size')
    for c in CLIM:
        g=dp.groupby('accepted_key')[c]
        dp['_within_'+c]=(dp[c]-g.transform('mean'))/g.transform('std').replace(0,np.nan)
    
    for m in METHODS:
        valid=dp[m].notna();cnt=dp[valid].accepted_key.value_counts().reindex(tax.index,fill_value=0)
        s['methods'][m]=dict(**comp(dp,m),heads=int(h[m].notna().sum()),photos=int(photo[m].notna().sum()),
            taxa_with_any=int((cnt>0).sum()),taxa_with_ge3=int((cnt>=3).sum()),taxon_retention_quantiles=qq(cnt/tax),
            photo_equal_median_abs_delta=comp(dp,m+'_photo_equal')['median_abs_delta'],
            occupied_sample_cells_with_any=int(dp[valid].groupby(['accepted_key','cell_y','cell_x']).ngroups),
            cell_retention_quantiles=qq(dp[valid].groupby(['accepted_key','cell_y','cell_x']).size().reindex(cell_total.index,fill_value=0)/cell_total))
        sel=dp[valid]
        s['climate_selection'][m]={c:dict(roster_median=float(dp[c].median()),accepted_median=float(sel[c].median()) if len(sel) else None,
                                    standardized_mean_difference=float((sel[c].mean()-dp[c].mean())/dp[c].std()) if len(sel) and dp[c].std()>0 else None) for c in CLIM}
        for c in CLIM:
            x=sel['_within_'+c].dropna()
            s['climate_selection'][m][c]['within_taxon_standardized_mean_selected']=float(x.mean()) if len(x) else None
    for name,mask in [('up',dp[ANGLE]<60),('lateral',dp[ANGLE].between(60,120,inclusive='left')),('down',dp[ANGLE]>=120)]:
        f=dp[mask];s['by_original_direction'][name]=dict(n=len(f),methods={m:comp(f,m) for m in METHODS})
    for m in METHODS:
        a=dp.groupby('accepted_key')[m].median();b=dp.groupby('accepted_key')[ANGLE].median()
        s['methods'][m]['taxon_median_abs_delta_quantiles']=qq((a-b).abs())
    # Cell/observation/taxon-detail records are authenticated, never public.
    seal(dp,args.out/'observation-comparisons.aesgcm','orientation-observation-comparisons-v1')
    seal(h,args.out/'head-comparisons.aesgcm','orientation-head-comparisons-v1')
    (args.out/'summary.json').write_text(json.dumps(s,indent=2,allow_nan=False))
    print(json.dumps(s),flush=True)

def test():
    d=pd.DataFrame({'obs_id':[str(i) for i in range(10)],'latitude':[0]*5+[1]*5,'longitude':[0]*10})
    q=balanced(d,4);assert len(q)==4 and q.cell_y.nunique()==2 and q.groupby('cell_y').size().eq(2).all()
    assert balanced(d.sample(frac=1,random_state=1),4).obs_id.tolist()==q.obs_id.tolist()
    assert len(balanced(d,20))==10
    print('PASS deterministic cell-balanced sampler, small taxa and reordered inputs')

def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('roster')
    for k in ['source','receipt','axis','manifests','out']:a.add_argument('--'+k,type=Path,required=True)
    a.add_argument('--n',type=int,default=20)
    a=sub.add_parser('measure')
    for k in ['input','out']:a.add_argument('--'+k,type=Path,required=True)
    a.add_argument('--shard',type=int,required=True)
    a=sub.add_parser('summarize')
    for k in ['input','results','out']:a.add_argument('--'+k,type=Path,required=True)
    sub.add_parser('test');a=p.parse_args()
    {'roster':roster,'measure':measure,'summarize':summarize,'test':lambda a:test()}[a.mode](a)
if __name__=='__main__':main()
