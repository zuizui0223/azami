"""Aggregate-only regional composition and chroma variance audit; no raw refits."""
import argparse, hashlib, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
SHA='6d5418c2c3d178f41b018b6251fbe401c8173a7cfb632120ccab35e6f6eb9ba4'

def audit(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('local_profiles.csv'))
    a=d[(d.subset=='all_local')&(d.group_type=='destination')]
    regions=[]; summaries=[]; decompositions=[]
    for (sp,definition),g in a.groupby(['species','definition']):
        # Reuse prior support gate, not select regions based on color changes.
        keep=[k for k,h in g[g.weight=='records'].groupby('group') if h.records.min()>=20 and h.blocks.min()>=3]
        assert len(keep)>=2
        for weight,h in g[g.group.isin(keep)].groupby('weight'):
            def p(col):return h.pivot(index='group',columns='novel',values=col).loc[keep,[0,1]].to_numpy(float)
            count=p('records');w=count/count.sum(0);blocks=p('blocks');lo=p('chroma_low');hi=p('chroma_high');mid=1-lo-hi
            mu=p('chroma_mean');sd=p('chroma_sd');var=sd**2
            meta=dict(species=sp,definition=definition,weight=weight)
            for j,k in enumerate(keep):
                regions.append(dict(**meta,group=k,analogous=int(count[j,0]),novel=int(count[j,1]),analogous_blocks=int(blocks[j,0]),novel_blocks=int(blocks[j,1]),mean_change=mu[j,1]-mu[j,0],sd_ratio=sd[j,1]/sd[j,0],low_diff_pp=100*(lo[j,1]-lo[j,0]),middle_diff_pp=100*(mid[j,1]-mid[j,0]),high_diff_pp=100*(hi[j,1]-hi[j,0])))
            delta=100*(mid[:,1]-mid[:,0]);m=mu.mean(0);within=var.mean(0);between=((mu-m)**2).mean(0)
            leave=np.array([delta[np.arange(len(keep))!=i].mean() for i in range(len(keep))])
            summaries.append(dict(**meta,regions=len(keep),analogous=int(count[:,0].sum()),novel=int(count[:,1].sum()),equal_region_middle_diff_pp=delta.mean(),equal_region_mean_diff=m[1]-m[0],equal_region_within_variance_ratio=within[1]/within[0],equal_region_total_variance_ratio=(within[1]+between[1])/(within[0]+between[0]),leave_one_middle_min=leave.min(),leave_one_middle_max=leave.max(),regions_sd_decreased=int((sd[:,1]<sd[:,0]).sum())))
            if weight=='records':
                for tail,q in [('low',lo),('middle',mid),('high',hi)]:
                    pooled=100*np.diff((w*q).sum(0)).item()
                    # Exact symmetric Kitagawa decomposition on retained regions.
                    within=100*(w.mean(1)*(q[:,1]-q[:,0])).sum()
                    composition=100*((w[:,1]-w[:,0])*q.mean(1)).sum()
                    np.testing.assert_allclose(pooled,within+composition,atol=1e-10)
                    decompositions.append(dict(**meta,tail=tail,pooled_diff_pp=pooled,within_region_diff_pp=within,region_composition_diff_pp=composition))
    out={k:pd.DataFrame(v) for k,v in [('regions',regions),('summary',summaries),('decomposition',decompositions)]}
    assert [len(v) for v in out.values()]==[30,12,12]
    for _,g in out['decomposition'].groupby(['species','definition']):
        np.testing.assert_allclose(g[['pooled_diff_pp','within_region_diff_pp','region_composition_diff_pp']].sum(),0,atol=1e-10)
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('zip',type=Path);p.add_argument('output_dir',type=Path);a=p.parse_args()
    a.output_dir.mkdir(parents=True,exist_ok=True)
    for k,v in audit(a.zip).items():
        v.to_csv(a.output_dir/(k+'.csv'),index=False)
        print(k,v.to_string(index=False))
