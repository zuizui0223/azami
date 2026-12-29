"""All hierarchical within/between effects with prespecified familywise correction."""
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np
from statsmodels.stats.multitest import multipletests

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    paths=list(a.root.glob('**/hierarchical_coefficients.csv'));assert len(paths)==15, len(paths)
    d=pd.concat([pd.read_csv(v) for v in paths],ignore_index=True);assert len(d)==225 and not d.duplicated(['arm','support','trait','level','axis']).any()
    d['holm15']=np.nan
    for _,g in d.groupby(['arm','support','level']):
        assert len(g)==15
        if g.p.notna().all():d.loc[g.index,'holm15']=multipletests(g.p,method='holm')[1]
    dg=pd.DataFrame([json.loads(v.read_text()) for v in a.root.glob('**/diagnostics.json')])
    assert len(dg)==15
    d.to_csv(a.out/'hierarchical_all.csv',index=False);dg.to_csv(a.out/'diagnostics_all.csv',index=False)
    focal=d[d.level.eq('within_taxon')&(((d.axis=='annual_rain')|(d.axis=='radiation'))&d.trait.eq('angle')|d.axis.eq('precipitation_seasonality')&d.trait.eq('chroma'))]
    assert len(focal)==15
    focal.to_csv(a.out/'focal_within.csv',index=False)
    print('FOCAL_WITHIN_HIERARCHICAL\n'+focal.to_csv(index=False),flush=True)
    print('OPTIMIZATION_DIAGNOSTICS\n'+dg.to_csv(index=False),flush=True)
if __name__=='__main__':main()
