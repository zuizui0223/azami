"""Post-output sensitivity: equal shared/excess mass, preserving each conditional table."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from jtnm_pairwise_threeway import BUNDLE,KEY,STATES,close,common_sort

def run(bundle,out):
    assert hashlib.sha256(bundle.read_bytes()).hexdigest()==BUNDLE
    with ZipFile(bundle) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('metrics.csv'));s=pd.read_csv(z.open('states.csv'))
    t={}
    for key,g in s.groupby(KEY,sort=True):
        g=g.set_index('endpoint').loc[STATES]
        t[key]=(g.actual.to_numpy(),g.transported_native.to_numpy())
    rows=[]
    for key,g in d.groupby(KEY[:-1],sort=True):
        row=dict(zip(KEY[:-1],key));row['status']='complete' if g.status.eq('complete').all() else 'incomplete_components'
        if row['status']=='complete':
            sh,ex=t[key+('shared',)],t[key+('excess',)]
            P=np.stack([sh[0],ex[0]])/2;Q=np.stack([sh[1],ex[1]])/2
            close(P.sum(1),[.5,.5]);close(Q.sum(1),[.5,.5])
            row.update(common_sort(P,Q))
        rows.append(row)
    x=pd.DataFrame(rows);assert len(x)==960 and x.status.eq('complete').sum()==490
    out.mkdir(parents=True,exist_ok=True);x.to_csv(out/'balanced_context.csv',index=False)
    print(x.query('measure=="D1_PC3" and representation=="BIO15_RSDS" and resolution=="quintile" and floor=="represented"')[['species','comparison','background','weight','TV_common_sort_residual','KL_context_residual','context_residual_fraction']].to_string(index=False))
    k=[v for v in KEY[:-1] if v!='comparison'];a=x[x.status=='complete'];b=a[a.comparison=='introduced_vs_native'].merge(a[a.comparison=='native_split_observer'],on=k,suffixes=('_intro','_native'),validate='one_to_one');rows=[]
    for sp,g in b.groupby('species'):
        rows.append(dict(species=sp,paired_settings=len(g),intro_larger_TV=int((g.TV_common_sort_residual_intro>g.TV_common_sort_residual_native).sum()),intro_larger_KL=int((g.KL_context_residual_intro>g.KL_context_residual_native).sum())))
    pd.DataFrame(rows).to_csv(out/'balanced_context_summary.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--bundle',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.bundle,a.out)
