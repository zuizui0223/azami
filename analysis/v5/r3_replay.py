"""Replay original rankings from the authenticated, block-aligned HV inputs."""
from analysis.v5.r3_bridge import density,rank_test,native_splits,OUT,EXPECTED,EXPECTED_RHO
from analysis.v5.phenotype_native_calibration import distances
from analysis.v5 import r3_followup as tests
from pathlib import Path
import pandas as pd
import numpy as np
import hashlib,json

def read(f,group):
    d=f[f.group==group]
    a=d[d.space=='climate_raw'].reset_index(drop=True)
    b=d[d.space=='trait'].reset_index(drop=True)
    assert len(a)>0 and a.block.equals(b.block)
    x=a[['x1','x2','x3','x4','x5']].to_numpy()
    y=b[['x1','x2','x3']].to_numpy()
    assert np.isfinite(x).all() and np.isfinite(y).all()
    return a,x,y

def main():
    root=Path('work/submission/private/archive')
    r,=root.rglob('block_alignment_receipt.json')
    p=r.parent/'r_hypervolume_inputs.csv'
    assert hashlib.sha256(p.read_bytes()).hexdigest()==json.loads(r.read_text())['block_input_sha256']
    frame=pd.read_csv(p)
    out={'rank':[]}
    for sp,f in frame[frame.design=='native_all'].groupby('species'):
        n,x,y=read(f,'native')
        i,xx,yy=read(f,'introduced')
        assert (len(n),len(i))==EXPECTED[sp][:2]
        splits=native_splits(n.block.to_numpy())
        assert len(splits)==32
        ev={key:{'climate':[],'trait':[]} for key in ['heldout_native','introduced']}
        scores=[];knn=[]
        for k,A,B in [('climate',x,xx),('trait',y,yy)]:
            ds=[]
            for tr,cal in splits:
                ref=A[tr]
                ds.append(distances(ref,B)/np.quantile(distances(ref,A[cal]),.95))
                mu=ref.mean(0);sd=ref.std(0)
                for name,Z in [('heldout_native',A[cal]),('introduced',B)]:
                    # Each log threshold is constant for a given split and space.
                    val=-density((ref-mu)/sd,(Z-mu)/sd)[0]
                    ev[name][k].append({'rarity':val})
            scores.append(np.mean([v['rarity'] for v in ev['introduced'][k]],axis=0))
            knn.append(np.mean(ds,axis=0))
        old=rank_test(sp,'knn',*knn,i.block.to_numpy())
        np.testing.assert_allclose(old['rho_within_region'],EXPECTED_RHO[(sp,3)],atol=6e-7,rtol=0)
        out['rank'].extend([old,rank_test(sp,'geographic_32_splits',*scores,i.block.to_numpy())])
        from analysis.v5 import r3_structure
        r3_structure.run(sp,y,yy,i.block.to_numpy(),splits,scores,out)
        tests.run(sp,n,i,x,y,xx,yy,splits,ev,out)
    tests.adjust(out)
    r3_structure.finish(out)
    OUT.mkdir(parents=True,exist_ok=True)
    for key,rows in out.items():
        pd.DataFrame(rows).to_csv(OUT/(key+'.csv'),index=False)
if __name__=='__main__':main()
