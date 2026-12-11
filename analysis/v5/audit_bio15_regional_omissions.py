"""Fixed-weight omission bounds from PR256 aggregate only; no individual records."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
SHA='58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9'
TOL=1e-8
KEY=['species','comparison','scale','region','continent','background','weight','adjustment','label','variable']
FIELDS=['mass','record_low_tail','record_high_tail','record_anchor_low','record_anchor_high']

def bounds(p,low,high,mu,remaining_low,remaining_high):
    rem=1-p
    if rem<=TOL: raise ValueError('empty retained mass')
    # Mu and moments are relative to the SAME fixed native center.
    lo=max((mu-np.sqrt(max(0,p*high)))/rem,-np.sqrt(max(0,remaining_low/rem)))
    hi=min((mu+np.sqrt(max(0,p*low)))/rem,np.sqrt(max(0,remaining_high/rem)))
    assert lo<=hi+TOL
    moment=(remaining_low+remaining_high)/rem
    smin=0 if lo<=0<=hi else min(lo*lo,hi*hi)
    return lo,hi,max(0,moment-max(lo*lo,hi*hi)),max(0,moment-smin)

def self_test():
    rng=np.random.default_rng(1724)
    for _ in range(300):
        x=rng.normal(size=27)+rng.normal();w=rng.random(len(x));w/=w.sum()
        take=rng.random(len(x))<.3
        if take.all() or not take.any():continue
        mu=w@x; low=w*np.minimum(x,0)**2;high=w*np.maximum(x,0)**2
        lo,hi,vl,vu=bounds(w[take].sum(),low[take].sum(),high[take].sum(),mu,low[~take].sum(),high[~take].sum())
        v=w[~take]/w[~take].sum();mean=v@x[~take];var=v@((x[~take]-mean)**2)
        assert lo-TOL<=mean<=hi+TOL and vl-TOL<=var<=vu+TOL

def run(source,out):
    self_test();assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(source) as z:
        assert z.testzip() is None
        rec=json.loads(z.read('receipt.json'));assert rec['status']=='COMPLETE' and rec['source']==161089
        d=pd.read_csv(z.open('direction.csv'),dtype={'region':str,'continent':str})
        r=pd.read_csv(z.open('regional.csv'),dtype={'region':str,'continent':str,'region_code':str,'parent_code':str})
    assert len(d)==1984 and len(r)==13280
    d=d[(d.kind=='summary')&(d.label=='unconditional')&(d.comparison=='introduced_vs_native')].copy()
    r=r[(r.label=='unconditional')&(r.comparison=='introduced_vs_native')&(r.arm=='target')&(r.geography=='TDWG3')].copy()
    assert len(d)==32 and not d.duplicated(KEY).any() and not r.duplicated(KEY+['region_code']).any()
    d=d.set_index(KEY);rows=[];err=0.
    for key,g in r.groupby(KEY,sort=True):
        a=d.loc[key];total=g[FIELDS].sum();expected=np.array([a['target_'+k] for k in FIELDS]);err=max(err,float(np.max(np.abs(total-expected))))
        assert abs(total.mass-1)<TOL
        mu=a.target_mean-a.reference_native_center
        assert abs(total.record_anchor_low+total.record_anchor_high-a.target_total-mu*mu)<TOL
        # Normalize by actual exported total to remove negligible CSV roundoff.
        v=g[FIELDS]/total.mass; tt=v.sum()
        for idx,row in g.iterrows():
            x=v.loc[idx];rem=tt-x;p=float(x.mass)
            if rem.mass<=TOL:continue
            lo,hi,vl,vu=bounds(p,x.record_anchor_low,x.record_anchor_high,mu,rem.record_anchor_low,rem.record_anchor_high)
            tl=rem.record_low_tail/rem.mass;th=rem.record_high_tail/rem.mass
            rows.append(dict(zip(KEY,key),omitted_region=row.region_code,pooled_sparse=bool(row.pooled_sparse),omitted_mass=p,
                native_low=a.reference_record_low_tail,native_high=a.reference_record_high_tail,native_variance=a.reference_total,
                full_low=a.target_record_low_tail,full_high=a.target_record_high_tail,full_variance=a.target_total,
                retained_low=tl,retained_high=th,mean_lower_relative_native=lo,mean_upper_relative_native=hi,
                variance_lower=vl,variance_upper=vu,low_delta=tl-a.reference_record_low_tail,
                high_delta=th-a.reference_record_high_tail,variance_delta_lower=vl-a.reference_total,variance_delta_upper=vu-a.reference_total))
    assert err<TOL
    e=pd.DataFrame(rows);assert not e.duplicated(KEY+['omitted_region']).any()
    s=[]
    for key,g in e.groupby(KEY,sort=True):
        s.append(dict(zip(KEY,key),omissions=len(g),both_tails_positive=int(((g.low_delta>TOL)&(g.high_delta>TOL)).sum()),
            variance_lower_positive=int((g.variance_delta_lower>TOL).sum()),
            min_low_delta=float(g.low_delta.min()),min_high_delta=float(g.high_delta.min()),min_variance_delta_lower=float(g.variance_delta_lower.min()),
            min_variance_omitted_region=g.loc[g.variance_delta_lower.idxmin(),'omitted_region']))
    s=pd.DataFrame(s);assert len(s)==32
    out.mkdir(parents=True,exist_ok=True)
    e.to_csv(out/'omissions.csv',index=False);s.to_csv(out/'summary.csv',index=False)
    (out/'receipt.json').write_text(json.dumps(dict(source_SHA256=SHA,source_observations=161089,source_direction_rows=len(pd.read_csv(zipfile.ZipFile(source).open('direction.csv'))),omission_rows=len(e),summary_rows=len(s),aggregate_replay_error=err,synthetic_cases=300,fixed_original_weights=True,not_confidence_intervals=True),indent=2)+'\n')
    print(s[(s.variable=='chelsa_bio15')&(s.adjustment=='common_availability')].to_string(index=False))
    print(e[(e.variable=='chelsa_bio15')&(e.adjustment=='common_availability')&(e.omitted_region=='CAL')][['species','background','weight','omitted_mass','retained_low','retained_high','variance_lower','variance_upper','variance_delta_lower']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args();run(a.source,a.out)
