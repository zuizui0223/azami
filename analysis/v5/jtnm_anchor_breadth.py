"""Part II: paired native/introduced conditional HDR extent from verified PR228.
Retrospective aggregate analysis. No availability correction or new raw-data fit.
"""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

SOURCES={
    'arvense':(86452,24,'fbaa45d2d75838adc94c1170ef7c4371c5683456a2cd158d77e97cfe2522db6c'),
    'vulgare':(74637,44,'6c23d3d39c8289a692f70cf1e2690a6d317ef0ab3e2f4e9df62a9f1c9f0eb1fe')}
KEY=['species','half','anchor']
TOL=1e-10

def read(path,name):
    count,n,sha=SOURCES[name]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None and len(z.namelist())==8
        a=pd.read_csv(z.open('anchor_support.csv'))
        h=pd.read_csv(z.open('hypervolume.csv'))
        r=json.load(z.open('summary.json'))
    assert r['source_marks']==count and len(h)==n and len(a)==32
    assert not a.duplicated(KEY+['range']).any() and not h.duplicated(KEY+['range','rep']).any()
    assert a.groupby(['species','range','half']).size().eq(8).all()
    np.testing.assert_allclose(a.groupby(['species','range','half']).mass.sum(),1.,rtol=0,atol=TOL)
    assert h.mc_status.eq('pilot_mc_stable').all()
    assert (h[['comparison_volume','reference_volume']]>0).all().all()
    np.testing.assert_allclose(h.conditional_volume_ratio,h.comparison_volume/h.reference_volume,rtol=TOL,atol=TOL)
    eligible=a[a.eligible].merge(h,on=KEY+['range'],validate='one_to_many')
    assert len(eligible)==len(h)==2*len(a[a.eligible])
    assert eligible.groupby(KEY+['range']).rep.apply(lambda x:set(x)=={0,1}).all()
    np.testing.assert_allclose(eligible.mass,eligible.anchor_mass,rtol=0,atol=TOL)
    return a,h

def analyze(a,h):
    p=a.pivot(index=KEY,columns='range',values='mass').reset_index()
    e=a.pivot(index=KEY,columns='range',values='eligible').reset_index()
    e=e.rename(columns={'native':'eligible_native','introduced':'eligible_introduced'})
    p=p.merge(e,on=KEY,validate='one_to_one')
    p['common_mass']=np.minimum(p.native,p.introduced)
    p['both_eligible']=p.eligible_native & p.eligible_introduced
    n=h[h.range=='native'];i=h[h.range=='introduced']
    # Rep IDs denote separate numerical replicates, not shared MC draws.
    # Cross all 2 x 2 combinations, then average volumes before taking primary ratio.
    j=n.merge(i,on=KEY,suffixes=('_N','_I'),validate='many_to_many')
    assert len(j)==4*int(p.both_eligible.sum()) and not j.duplicated(KEY+['rep_N','rep_I']).any()
    j['conditional_volume_ratio_I_N']=j.comparison_volume_I/j.comparison_volume_N
    j['marginal_volume_ratio_I_N']=j.reference_volume_I/j.reference_volume_N
    j['relative_conditional_volume_ratio']=j.conditional_volume_ratio_I_N/j.marginal_volume_ratio_I_N
    j['common_mass']=np.minimum(j.anchor_mass_N,j.anchor_mass_I)
    rows=[]
    for k,g in j.groupby(KEY,sort=True):
        assert len(g)==4 and set(zip(g.rep_N,g.rep_I))=={(0,0),(0,1),(1,0),(1,1)}
        cn,ci=g.comparison_volume_N.mean(),g.comparison_volume_I.mean()
        bn,bi=g.reference_volume_N.mean(),g.reference_volume_I.mean()
        r=dict(zip(KEY,k));r.update(native_conditional_volume=cn,introduced_conditional_volume=ci,
            native_marginal_volume=bn,introduced_marginal_volume=bi,conditional_ratio=ci/cn,
            marginal_ratio=bi/bn,relative_ratio=(ci/cn)/(bi/bn),
            mc_min_ratio=g.conditional_volume_ratio_I_N.min(),mc_max_ratio=g.conditional_volume_ratio_I_N.max(),
            all_four_MC_combinations_increase=bool((g.conditional_volume_ratio_I_N>1).all()),common_mass=g.common_mass.iloc[0])
        rows.append(r)
    q=pd.DataFrame(rows)
    flags=p.merge(q.drop(columns='common_mass'),on=KEY,how='left',validate='one_to_one')
    assert flags.conditional_ratio.notna().equals(flags.both_eligible)
    summary=[]
    for (sp,half),g in flags.groupby(['species','half'],sort=True):
        b=g[g.both_eligible];w=b.common_mass.to_numpy()
        alpha=g.common_mass.sum();coverage=w.sum();assert len(b)>0 and 0<coverage<=alpha<=1+TOL
        ratio=float(w@b.introduced_conditional_volume.to_numpy()/(w@b.native_conditional_volume.to_numpy()))
        base=float(w@b.introduced_marginal_volume.to_numpy()/(w@b.native_marginal_volume.to_numpy()))
        positive=b[b.all_four_MC_combinations_increase.astype(bool)]
        summary.append(dict(species=sp,half=half,total_anchors=len(g),both_supported=len(b),
            native_covered_mass=b.native.sum(),introduced_covered_mass=b.introduced.sum(),common_mass=alpha,
            supported_common_mass=coverage,share_of_common_mass_supported=coverage/alpha,
            supported_common_weighted_conditional_ratio=ratio,supported_common_weighted_marginal_ratio=base,
            relative_ratio=ratio/base,all_MC_positive_anchors=len(positive),
            share_common_mass_MC_positive=positive.common_mass.sum()/alpha,
            min_MC_ratio=b.mc_min_ratio.min(),max_MC_ratio=b.mc_max_ratio.max()))
    return flags,j,pd.DataFrame(summary)

def test():
    # Matched composition compares the same weights, regardless of range frequencies.
    p=np.array([.8,.2]);q=np.array([.2,.8]);m=np.minimum(p,q)
    b=np.array([1.,4.]);c=2*b
    assert np.isclose((m@c)/(m@b),2.) and not np.isclose((q@c)/(p@b),2.)
    print('PASS same-composition arithmetic')

def run(ca,cv,out):
    a,h=zip(read(ca,'arvense'),read(cv,'vulgare'))
    a=pd.concat(a,ignore_index=True);h=pd.concat(h,ignore_index=True)
    f,j,s=analyze(a,h)
    assert (len(a),len(h),len(f),len(j),len(s))==(64,68,32,48,4)
    assert s.both_supported.tolist()==[1,1,5,5]
    assert s.all_MC_positive_anchors.tolist()==[1,0,5,5]
    out.mkdir(parents=True,exist_ok=True)
    for n,v in [('anchor_support_and_ratios',f),('cross_MC_ratios',j),('summary',s)]:
        v.to_csv(out/(n+'.csv'),index=False)
    rec=dict(status='COMPLETE',source_marks=161089,source_hashes={n:v[2] for n,v in SOURCES.items()},
        original_HDR_rows=len(h),support_rows=len(f),cross_MC_rows=len(j),summary_rows=len(s),
        all_original_source_gates_retained=True,retrospective=True,aggregate_only=True,
        availability_adjusted=False,no_new_fit=True,MC_ranges_not_confidence_intervals=True)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(s.to_string(index=False));print(json.dumps(rec))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--ca',type=Path,required=True);p.add_argument('--cv',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();test();run(a.ca,a.cv,a.out)
