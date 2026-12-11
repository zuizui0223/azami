"""Continuous floral mean contrasts on original BIO15 moments (PR258)."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA='4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9'
KEY=['species','comparison','scale','region','continent','background','weight','adjustment','scenario']
TOL=1e-9

def run(source,out):
    assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with ZipFile(source) as z:
        assert z.testzip() is None
        rec=json.load(z.open('receipt.json'));s=pd.read_csv(z.open('slopes.csv'));t=pd.read_csv(z.open('thresholds.csv'))
    assert rec['source']==161089 and len(s)==144 and len(t)==48
    assert not s.duplicated(KEY+['trait']).any() and not t.duplicated(KEY).any()
    d=s.merge(t[KEY+['q05','q50','q95','alpha']],on=KEY,validate='many_to_one');assert len(d)==144
    close=lambda a,b:np.testing.assert_allclose(a,b,atol=TOL,rtol=0)
    close(d.common_mass,d.alpha)
    d['mean_difference']=d.target_mean-d.reference_mean
    d['climate_mean_difference']=d.target_bio15_mean-d.reference_bio15_mean
    d['native_mean_shift']=d.reference_slope*d.climate_mean_difference
    d['native_linear_residual']=d.mean_difference-d.native_mean_shift
    d['symmetric_mean_shift']=(d.reference_slope+d.target_slope)/2*d.climate_mean_difference
    d['midpoint_residual']=d.mean_difference-d.symmetric_mean_shift
    d['shared_mean_difference']=d.common_target_mean-d.common_reference_mean
    d['native_intercept']=d.reference_mean-d.reference_slope*d.reference_bio15_mean
    d['target_intercept']=d.target_mean-d.target_slope*d.target_bio15_mean
    d['slope_difference']=d.target_slope-d.reference_slope
    d['midpoint_climate']=(d.reference_bio15_mean+d.target_bio15_mean)/2
    close(d.native_intercept+d.reference_slope*d.reference_bio15_mean,d.reference_mean)
    close(d.target_intercept+d.target_slope*d.target_bio15_mean,d.target_mean)
    close(d.midpoint_residual,d.target_intercept-d.native_intercept+d.slope_difference*d.midpoint_climate)
    close(d.native_mean_shift+d.native_linear_residual,d.mean_difference)
    # Line display only within each native q05/q95 range; not empirical conditional curves.
    rows=[]
    for r in d.to_dict('records'):
        for x in np.linspace(r['q05'],r['q95'],41):
            rows.append(dict(**{k:r[k] for k in KEY+['trait']},BIO15_native_SD=x,reference_linear_mean=r['native_intercept']+r['reference_slope']*x,target_linear_mean=r['target_intercept']+r['target_slope']*x))
    lines=pd.DataFrame(rows);assert len(lines)==5904
    out.mkdir(parents=True,exist_ok=True)
    d.to_csv(out/'continuous_mean_decomposition.csv',index=False);lines.to_csv(out/'continuous_linear_display.csv',index=False)
    (out/'continuous_mean_receipt.json').write_text(json.dumps(dict(status='COMPLETE',source=161089,source_sha256=SHA,mean_rows=len(d),line_rows=len(lines),aggregate_only=True,not_empirical_nonlinear_curve=True,no_causal_inference=True),indent=2)+'\n')
    keep='trait=="chroma" and adjustment=="common_availability" and comparison=="introduced_vs_native"'
    print(d.query(keep)[['species','background','weight','scenario','reference_slope','target_slope','mean_difference','climate_mean_difference','native_mean_shift','native_linear_residual','shared_mean_difference']].to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.source,a.out)
