"""Descriptive reanalysis of Warren & Mackenzie (2001), Table 2.
Source DOI: 10.1046/j.1469-8137.2001.00159.x.
Numbers transcribed from the publisher table, five species in ONE experiment.
No focal-species fitness estimates, inference or meta-analysis.
"""
import csv, json, math
from pathlib import Path

# Order: white wet, pigmented wet, white dry, pigmented dry.
# Published group means, not individual data. Seed counts are estimates.
DATA = [
 ('Cirsium palustre', (1262,1078,259,488), (15.34,15.18,5.14,7.47)),
 ('Digitalis purpurea', (1474,1260,839,1011), (16.31,15.00,11.97,9.44)),
 ('Holcus lanatus', (642,567,342,432), (5.03,4.90,2.72,3.30)),
 ('Polygonum persicaria', (2152,1954,1258,1510), (2.68,2.78,1.13,1.49)),
 ('Vicia sepium', (252,225,114,157), (1.92,1.82,1.03,1.39)),
]
DOI='10.1046/j.1469-8137.2001.00159.x'

def recurrence(p,f,rw,rd):
    return (1-f)*p*rw/(1-p+p*rw)+f*p*rd/(1-p+p*rd)

def describe(y):
    ww,pw,wd,pd=y
    rw,rd=pw/ww,pd/wd
    return dict(white_wet=ww,pigmented_wet=pw,white_dry=wd,pigmented_dry=pd,
        wet_relative=rw,dry_relative=rd,dry_to_wet_relative_ratio=rd/rw,
        log_ratio_interaction=math.log(rd/rw),white_dry_retention=wd/ww,pigmented_dry_retention=pd/pw,
        crossover=rw<1<rd)

def thresholds(y):
    ww,pw,wd,pd=y
    rw,rd=pw/ww,pd/wd
    assert 0<rw<1<rd
    soft_low=(1-rw)/(rd-rw)
    soft_high=(1/rw-1)/(1/rw-1/rd)
    hard=(ww-pw)/(ww-pw+pd-wd)
    temporal=-math.log(rw)/(math.log(rd)-math.log(rw))
    assert 0<soft_low<soft_high<1 and 0<hard<1 and 0<temporal<1
    # Interior equilibrium formula and reciprocal-invasion check.
    # p*= ((1-f)*rw+f*rd-1) / ((1-rw)*(rd-1)) for rw<1<rd.
    # The linear numerator follows after clearing the two denominators.
    for f in (soft_low, (soft_low+soft_high)/2, soft_high):
        p=((1-f)*rw+f*rd-1)/((1-rw)*(rd-1))
        assert -1e-9<=p<=1+1e-9
        assert abs(recurrence(p,f,rw,rd)-p)<1e-12
    assert abs((1-soft_low)*rw+soft_low*rd-1)<1e-12
    assert abs((1-soft_high)/rw+soft_high/rd-1)<1e-12
    return dict(soft_dry_fraction_lower=soft_low,soft_dry_fraction_upper=soft_high,
                hard_dry_patch_fraction_crossover=hard,temporal_dry_generation_fraction_crossover=temporal)

def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    rows=[];scenarios=[]
    for sp,seed,mass in DATA:
        for endpoint,y in [('seed_number_estimate',seed),('shoot_dry_mass_g',mass)]:
            rows.append(dict(species=sp,endpoint=endpoint,source_doi=DOI,source_table='2',n_per_cell=50,**describe(y)))
        t=thresholds(seed);r=describe(seed)
        scenarios.append(dict(species=sp,**t,relative_seed_wet=r['wet_relative'],relative_seed_dry=r['dry_relative']))
    assert len(rows)==10 and len(scenarios)==5 and all(r['crossover'] for r in rows if r['endpoint']=='seed_number_estimate')
    for name,x in [('experimental_contrasts',rows),('hypothetical_selection_thresholds',scenarios)]:
        with (out/(name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(x[0]));w.writeheader();w.writerows(x)
    receipt=dict(source_doi=DOI,source_table=2,source_studies=1,species=5,reported_plants_per_group=50,rows=len(rows),scenario_rows=len(scenarios),individual_data_available=False,inference=False,thresholds_are_hypothetical=True)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(rows,indent=2));print(json.dumps(scenarios,indent=2))

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);run(p.parse_args().out)
