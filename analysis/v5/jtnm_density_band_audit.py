"""Independent arithmetic audit of completed JTNM native-density band aggregates."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

BAND_SHA='0abee432de5b27bd1a1c5094d6c8b530a6e7ef53ba54dbcce2db82a547debbbb'
STATE_SHA='b0a4a66079052ec857976f5e3dd07728c6c31260090bff649c9fe249f7578027'
KEY=['species','comparison','scale','region','continent','background','weight','adjustment']
ZONES=['core50','ring50_95','outside95']
LEVELS=['low','middle','high']
TOL=1e-9

def main(bands,states,out):
    for p,sha in [(bands,BAND_SHA),(states,STATE_SHA)]:
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(bands) as z:
        assert z.testzip() is None
        b=pd.read_csv(z.open('bands.csv'))
        r=json.load(z.open('receipt.json'))
    with zipfile.ZipFile(states) as z:
        assert z.testzip() is None
        s=pd.read_csv(z.open('states.csv'))
        p=pd.read_csv(z.open('partitions.csv'))
    assert len(b)==288 and r['cohort']==161089 and r['specifications']==32
    assert set(b.zone)==set(ZONES) and set(b.level)==set(LEVELS)
    assert not b.duplicated(KEY+['zone','level']).any()
    assert b.zone_adequate.all() and b.common_adequate.all()
    assert np.isfinite(b.select_dtypes(include=[np.number])).all().all()
    err={}
    def check(name,a,c):
        v=float(np.max(np.abs(np.asarray(a)-np.asarray(c))))
        err[name]=max(err.get(name,0.),v);assert v<TOL,(name,v)
    for arm in ('reference','target'):
        check(arm+'_joint',b[arm+'_joint_mass'],b[arm+'_zone_mass']*b[arm+'_frequency'])
    check('delta',b.frequency_delta,b.target_frequency-b.reference_frequency)
    check('shared_delta',b.common_frequency_delta,b.common_target_frequency-b.common_reference_frequency)
    check('joint_delta',b.joint_mass_delta,b.target_joint_mass-b.reference_joint_mass)
    check('composition',b.composition_component,(b.target_zone_mass-b.reference_zone_mass)*(b.target_frequency+b.reference_frequency)/2)
    check('within',b.within_zone_component,(b.target_zone_mass+b.reference_zone_mass)*(b.target_frequency-b.reference_frequency)/2)
    check('decomp',b.joint_mass_delta,b.composition_component+b.within_zone_component)
    for tag in ('1e4','1e3'):
        check('missing_width_'+tag,b['transport_residual_upper_'+tag]-b['transport_residual_lower_'+tag],1-b['represented_mass_'+tag])
    sr=s[s.partition.eq('chroma')].set_index(KEY+['state']);pr=p[p.partition.eq('chroma')].set_index(KEY)
    assert len(sr)==96 and len(pr)==32
    summaries=[];zones=[]
    for key,g in b.groupby(KEY,sort=True):
        assert len(g)==9
        for zone,v in g.groupby('zone'):
            for arm in ('reference','target'):
                check('band_freq_sum',v[arm+'_frequency'].sum(),1.)
                check('shared_freq_sum',v['common_'+arm+'_frequency'].sum(),1.)
                check('band_mass',v[arm+'_joint_mass'].sum(),v[arm+'_zone_mass'].iloc[0])
        h=g[g.level.eq('high')];sm=float(h.common_climate_mass.sum())
        check('shared_tv',sm,1-pr.loc[key,'climate_TV'])
        for level,v in g.groupby('level'):
            row=dict(zip(KEY,key),level=level)
            for arm in ('reference','target'):
                mass=float(v[arm+'_joint_mass'].sum());row[arm+'_mass']=mass
                check('original_state_mass',mass,sr.loc[key+(level,),arm+'_state_mass'])
            for col in ('joint_mass_delta','composition_component','within_zone_component'):
                row[col]=float(v[col].sum())
            row['common_climate_mass']=sm
            row['shared_climate_frequency_delta']=float(v.common_climate_mass@v.common_frequency_delta/sm)
            for tag in ('1e4','1e3'):
                for side in ('lower','upper'):
                    row['transport_residual_'+side+'_'+tag]=float(v.target_zone_mass@v['transport_residual_'+side+'_'+tag])
            summaries.append(row)
            total=row['within_zone_component']
            for _,a in v.iterrows():
                zones.append(dict(zip(KEY,key),level=level,zone=a.zone,within_zone_component=a.within_zone_component,within_zone_share=a.within_zone_component/total if abs(total)>TOL else np.nan,shared_climate_mass=a.common_climate_mass,shared_climate_frequency_delta=a.common_frequency_delta))
    assert len(summaries)==96 and len(zones)==288
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(summaries).to_csv(out/'whole_range.csv',index=False)
    pd.DataFrame(zones).to_csv(out/'band_contributions.csv',index=False)
    (out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE_AGGREGATE_AUDIT',cohort=161089,band_rows=288,summary_rows=96,specifications=32,band_sha256=BAND_SHA,state_sha256=STATE_SHA,errors=err,max_error=max(err.values()),no_new_fit=True),indent=2)+'\n')
    print(json.dumps(err,indent=2))

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--bands',type=Path,required=True);a.add_argument('--states',type=Path,required=True);a.add_argument('--out',type=Path,required=True);p=a.parse_args();main(p.bands,p.states,p.out)
