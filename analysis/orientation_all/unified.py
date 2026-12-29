"""Join complementary observation results, with exact archive coverage validation."""
import argparse,json,sys
from pathlib import Path
import pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal
METHODS=['tta_pose','validity_only','flowering_only']
FIELDS=['obs_id']+METHODS+[m+'_n_heads' for m in METHODS]

def combine(r,c,expected):
    for z in (r,c):
        assert z.obs_id.notna().all() and z.obs_id.is_unique
        for m in METHODS:
            assert z[m].dropna().between(0,180).all()
            assert (z[m+'_n_heads'].fillna(0)>=0).all()
            assert (z[m].notna()==z[m+'_n_heads'].fillna(0).gt(0)).all()
    assert not set(r.obs_id)&set(c.obs_id)
    d=pd.concat([r[FIELDS],c[FIELDS]],ignore_index=True)
    assert len(d)==expected and d.obs_id.is_unique
    return d

def main():
    p=argparse.ArgumentParser()
    for k in ('r2','complement','roster','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();s=json.loads((a.roster/'receipt.json').read_text())
    r=unseal(a.r2/'r2-orientation-observations.aesgcm','orientation-r2-observation-comparison-v1',{'obs_id':str})[FIELDS]
    c=unseal(a.complement/'complement-observations.aesgcm','orientation-all-complement-obs-v1',{'obs_id':str})[FIELDS]
    v=json.loads((a.r2/'coverage.json').read_text());w=json.loads((a.complement/'coverage.json').read_text())
    assert (v['n_heads'],w['n_heads'],v['n_photos'],w['n_photos'])==(551147,704644,264313,373432)
    assert len(r)==s['r2_observations'] and len(c)==s['complement_observations']
    d=combine(r,c,s['all_observations']);a.out.mkdir(parents=True,exist_ok=True)
    seal(d,a.out/'orientation-all-observations.aesgcm','orientation-all-observations-v1')
    out=dict(archive_heads=1255791,archive_photos=637745,archive_observations=len(d),methods={m:{'observations':int(d[m].notna().sum()),'heads':int(d[m+'_n_heads'].sum())} for m in METHODS},physical_camera_attitude_corrected=False)
    (a.out/'unified_receipt.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
if __name__=='__main__':main()
