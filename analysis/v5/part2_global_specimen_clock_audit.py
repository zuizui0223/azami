"""Independent aggregate-only verification and documentary clock reliability audit.
Read the four original PR311 archives. No new raw data, model fit or clock threshold.
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
PINS={
 'arvense':((16653901587,'94f34ba6021a3474b55a9d08c203ec2e91687c361ebd519399965dd954e46b5b'),(16653553089,'43463eabf350c55e0065dba0b9c5805bbaaf824d0e5f61b0ee0f87015ff0ec90')),
 'vulgare':((16653831860,'f2ff4ddc0c22c6f65707d190c273aa3c1369f9350cd5cfcdc69e23a9578a82e5'),(16653816326,'9b2650ef5bdea6ef6170855a6d26ed974506fd470ce613912d1b63be7816aa39'))}
KEY=['species','grain','quality','split','range_state']
CLOCK_KEYS=['range_state','region','gx','gy']
STATES=['early','late','ambiguous','insufficient','undocumented']
TOL=1e-10

def read(source,item):
 i,sha=item;p=source/f'github-actions-artifact-{i}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
 with ZipFile(p) as z:
  assert z.testzip() is None
  return {n[:-4]:pd.read_csv(z.open(n),keep_default_na=False,na_values=['']) for n in z.namelist() if n.endswith('.csv')}, {n[:-5]:json.loads(z.read(n)) for n in z.namelist() if n.endswith('.json')},len(z.namelist())

def audit(source,out):
 checks=0;err=0.;members=0;tables={k:[] for k in ('clock_reliability','clock_prevalence','clock_transitions','coverage','support','effects','regional_effects','effect_stability','documentation_regions')}; summary={}
 def close(a,b):
  nonlocal checks,err
  a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float));assert np.isfinite(a).all() and np.isfinite(b).all();d=np.abs(a-b);checks+=d.size;err=max(err,float(d.max(initial=0)));assert np.all(d<TOL)
 for sp,(p0,p1) in PINS.items():
  pub,pj,n=read(source,p0);fit,fj,m=read(source,p1);members+=n+m;r=pj['receipt'];s=fj['summary'];d=pub['clock_cells'].copy();d['region']=d.region.fillna('');q=pub['query_counts'];reg=pub['regional_chronology'].copy();reg['region']=reg.region.fillna('');family=pub['family_reference'];c=fit['coverage'];a=fit['support'];e=fit['effects'];re=fit['regional_effects'];
  assert r['species']==s['species']==sp and r['source']['snapshot_sha256']==s['public_snapshot_sha256'];assert r['family_reference_status']==s['public_family_reference_status']=='complete';assert r['family_cells']==len(family) and not family.duplicated(['parent_x','parent_y']).any()
  for k,v in r['rows'].items():assert len(pub[k])==v
  for k,v in s['rows'].items():assert len(fit[k])==v
  close(q.coordinate_filtered.sum(),r['source']['source_rows']);close(r['source']['quality_counts']['eligible_record_rows']-r['source']['duplicates_removed'],r['source']['event_rows']);assert (q.total>=q.coordinate_filtered).all();assert (d.events>=d.distinct_years).all() and (d['first']<=d['last']).all()
  assert not d.duplicated(['quality','grain']+CLOCK_KEYS).any()
  expected=np.where(d.distinct_years<3,'insufficient',np.where(d.third<1950,'early',np.where(d['first']>=1950,'late','ambiguous')))
  assert np.array_equal(d.documentation,expected)
  close(d.parent_x,d.gx//(200//d.grain));close(d.parent_y,d.gy//(200//d.grain))
  d1=d.merge(family,on=['parent_x','parent_y'],how='left',suffixes=('','_ref'),validate='many_to_one')
  for k in ('family_pre1950','family_post1949'):
   assert np.array_equal(d1[k].isna(),d1[k+'_ref'].isna());v=d1[k].notna();close(d1.loc[v,k],d1.loc[v,k+'_ref'])
  assert np.array_equal(d.family_support,(d.family_pre1950>=30)&(d.family_post1949>=30))
  for quality,gg in reg.groupby('quality'):
   n_expected=r['source']['event_rows'] if quality=='all_eligible' else r['source']['known_accuracy_events'];close(gg.events.sum(),n_expected)
   for grain in (100,200):close(d[(d.quality==quality)&(d.grain==grain)].events.sum(),n_expected)
  # All clocks are constructed before current photo period. Stability is descriptive;
  # known accuracy is a subset, not an independent measurement of residence age.
  for grain in (100,200):
   x=d[(d.grain==grain)&(d.quality=='all_eligible')&d.range_state.isin(['native','introduced'])];y=d[(d.grain==grain)&(d.quality=='known_accuracy')];v=x.merge(y,on=CLOCK_KEYS,how='left',suffixes=('_all','_known'),validate='one_to_one');v['documentation_known']=v.documentation_known.fillna('undocumented');
   both=v.events_known.notna();assert (v.loc[both,'events_known']<=v.loc[both,'events_all']).all();assert (v.loc[both,'first_known']>=v.loc[both,'first_all']).all();assert (v.loc[both,'last_known']<=v.loc[both,'last_all']).all()
   for rs in ('native','introduced'):
    for qual in ('all_eligible','known_accuracy'):
     u=d[(d.grain==grain)&(d.quality==qual)&(d.range_state==rs)&d.family_support&d.documentation.isin(['early','late'])];n=len(u);nlate=int((u.documentation=='late').sum());tables['clock_prevalence'].append(dict(species=sp,grain=grain,quality=qual,range_state=rs,qualified_cells=n,early_cells=n-nlate,late_cells=nlate,late_fraction=nlate/n if n else np.nan,regions=u.region.nunique()))
    p=v[(v.range_state==rs)&v.family_support_all&v.documentation_all.isin(['early','late'])]
    for label,g in p.groupby('documentation_all'):
     n=len(g);same=int((g.documentation_known==label).sum());flip=int(g.documentation_known.isin(['early','late']).sum())-same;meta=dict(species=sp,grain=grain,range_state=rs,all_class=label,cells=n);tables['clock_reliability'].append(dict(**meta,same=same,opposite=flip,no_decisive_class=n-same-flip,retained_fraction=same/n))
     for k in STATES:
      tables['clock_transitions'].append(dict(**meta,known_class=k,count=int((g.documentation_known==k).sum())))
    for (region,label),g in p.groupby(['region','documentation_all']):
     tables['documentation_regions'].append(dict(species=sp,grain=grain,range_state=rs,region=region,all_class=label,cells=len(g),retained=int((g.documentation_known==label).sum())))
  # Verify every declared modern partition, matching support and effect gate.
  assert not c.duplicated(['species','grain','quality','range_state','period','status']).any()
  for k,g in c.groupby(['species','grain','quality','range_state','period']):
   assert len(g)==6 and g.arm_records.nunique()==1;close(g.records.sum(),g.arm_records.iloc[0]);close(g.fraction,g.records/g.arm_records);close(g.fraction.sum(),1)
   if k[-1]=='all':close(g.arm_records.iloc[0],s[k[-2]+'_records'])
  assert not a.duplicated(KEY).any();assert len(a)==24;assert (a.cell_pairs<=a[['early_candidate','late_candidate']].min(axis=1)).all();assert (a.regions<=a.cell_pairs).all();assert (a.edges>=a.cell_pairs).all();assert (a.matched_contexts>=2*a.cell_pairs).all();assert (a.early_records>=20*a.cell_pairs).all() and (a.late_records>=20*a.cell_pairs).all()
  assert not e.duplicated(KEY+['weight','endpoint']).any()
  for k,g in e.groupby(KEY):
   assert len(g)==18
   z=a.set_index(KEY).loc[k];assert z.cell_pairs>0
   for name in ['cell_pairs','regions','early_records','late_records','matched_contexts','early_cells','late_cells','early_candidate','late_candidate','edges','average_climate_rms','average_distance_km']:close(g[name],z[name])
   eligible=z.regions>=8 and z.cell_pairs>=20
   assert (g.lo.notna()==eligible).all() and (g.hi.notna()==eligible).all()
   assert (g.status==('conditional_region_bootstrap' if eligible else 'descriptive_only')).all()
   assert (g.positive_regions<=z.regions).all()
  assert len(e)==18*int((a.cell_pairs>0).sum())
  assert not re.duplicated(KEY+['region','weight','endpoint']).any();assert (re.cell_pairs>=2).all()
  for (rs,endpoint),g in e.groupby(['range_state','endpoint']):
   for weight,h in g.groupby('weight'):
    v=h.late_minus_early.to_numpy();tables['effect_stability'].append(dict(species=sp,range_state=rs,endpoint=endpoint,weight=weight,specifications=len(v),positive=int((v>0).sum()),negative=int((v<0).sum()),zero=int((v==0).sum()),min=float(v.min()),max=float(v.max()),intervals=int(h.lo.notna().sum())))
  for k in ('coverage','support','effects','regional_effects'):tables[k].extend(fit[k].to_dict('records'))
  summary[sp]=dict(specimen_total=int(q.total.sum()),coordinate_filtered=int(q.coordinate_filtered.sum()),events=r['source']['event_rows'],known_events=r['source']['known_accuracy_events'],modern_records=s['modern_records'],cohort=s['records'],interval_rows=int(e.lo.notna().sum()),reference_cells=r['family_cells'])
 out.mkdir(parents=True,exist_ok=True)
 for k,v in tables.items():pd.DataFrame(v).to_csv(out/(k+'.csv'),index=False)
 rec=dict(archives=4,crc_members=members,numeric_checks=checks,max_error=err,species=summary,rows={k:len(v) for k,v in tables.items()});(out/'audit_receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);args=p.parse_args();audit(args.source,args.out)
