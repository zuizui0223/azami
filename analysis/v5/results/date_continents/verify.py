"""Check archived contrasts using only the Python standard library."""
from pathlib import Path
from csv import DictReader
from math import isclose,isfinite

def read(name):
    with Path(__file__).with_name(name).open() as f:
        return list(DictReader(f))

def eq(a,b):
    if not isclose(a,b,abs_tol=1e-8,rel_tol=1e-8):
        raise ValueError((a,b))

p=read('factorial.csv')
d=read('omissions.csv')
v={(r['stage'],r['metric'],r['arm']):float(r['estimate']) for r in p}
eq(len(v),144)
eq(len(p),144)
for r in p:
    if not float(r['low'])<=float(r['high']) or not 190<=int(r['refits'])<=199:
        raise ValueError(r)
    s,k=r['stage'],r['metric']
    eq(v[s,k,'difference'],v[s,k,'introduced']-v[s,k,'native'])
keys=['between','between_month_adjusted','within_month','within_month_year']
for k in keys:
    for side in ['native','introduced','difference']:
        def get(s):
            return v[s,k,side]
        a,b,c,h=map(get,['global','Europe_native','NA_introduced','Europe_NA'])
        for stage,y in zip(['EU_first','NA_first','EU_after_NA','NA_after_EU','total_change','interaction'],
                           [b-a,c-a,h-c,h-b,h-a,h-b-c+a]):
            eq(get(stage),y)
        eq(get('EU_average'),(b-a+h-c)/2)
        eq(get('NA_average'),(c-a+h-b)/2)
        eq(get('EU_average')+get('NA_average'),get('total_change'))
for row in d:
    assert all(isfinite(float(x)) for name,x in row.items() if name!='stage')
    for k in keys:
        eq(float(row[k+'_difference']),float(row[k+'_introduced'])-float(row[k+'_native']))
        if not row['stage'].startswith('remove_'):
            for side in ['native','introduced','difference']:
                eq(float(row[k+'_'+side]),v[row['stage'],k,side])
for arm,n in [('native',37104),('introduced',52706)]:
    dropped=[n-int(r[arm+'_n']) for r in d if r['stage'].startswith('remove_'+arm+'_')]
    assert min(dropped)>0
    eq(sum(dropped),n)
print('Verified all 144 contrasts and the continental omissions.')
out=read('outside.csv')
support=read('sensitivity.csv')
base,=[r for r in d if r['stage']=='remove_introduced_7']
eq(len(out),12)
eq(len(support),16)
for r in out:
    eq(float(base[r['metric']+'_'+r['arm']]),float(r['estimate']))
    assert 380<=int(r['draws'])<=399 and float(r['low'])<=float(r['high'])
for r in support:
    assert 0<=int(r['positive'])<=int(r['n'])
    assert float(r['minimum'])<=float(r['maximum'])
    if r['unit']=='tdwg_level3_code':
        eq(int(r['n']),int(base['introduced_regions']))
print('Verified the non-Northern-American follow-up.')

curve=read('curve.csv')
limits=read('limits.csv')
stages={'global','remove_introduced_7'}
grid=set(range(0,101,5))|{1,2,3,4,96,97,98,99}
arms={'native','introduced','difference'}
eq(len(curve),58)
eq(len(limits),48)
assert {(r['stage'],int(r['pct'])) for r in curve}=={(s,k) for s in stages for k in grid}
assert {(r['stage'],int(r['pct']),r['arm']) for r in limits}=={
    (s,k,a) for s in stages for k in [0,25,50,75,90,95,99,100] for a in arms}
for r in curve:
    s,k=r['stage'],int(r['pct'])
    ref=next(row for row in d if row['stage']==s)
    eq(float(r['introduced'])-float(r['native']),float(r['difference']))
    for side in ('native','introduced'):
        assert 0<float(r[side+'_max'])<=1 and float(r[side+'_eff'])>=1
    if k==100:
        assert 0<=float(r['imbalance'])<=.001
        for side in arms:
            eq(float(r[side]),float(ref['between_month_adjusted_'+side]))
    if k==0 and s=='remove_introduced_7':
        for row in out:
            if row['metric']=='between_month_adjusted':
                eq(float(r[row['arm']]),float(row['raw']))
for r in limits:
    assert 180<=int(r['draws'])<=199 and 0<=int(r['positive'])<=int(r['draws'])
    assert float(r['low'])<=float(r['high'])
print('Verified 58 weighting scenarios and 48 spatial intervals.')

calendar=read('calendar.csv')
coverage=read('coverage.csv')
eq(len(calendar),30)
eq(len(coverage),2)
assert {r['arm']:int(r['n']) for r in coverage}=={'native':37104,'introduced':52706}
for r in coverage:
    assert 0<int(r['cell_n'])<=int(r['region_n'])<=int(r['n2016_25'])<=int(r['n'])
    assert 2<=int(r['years'])<=int(r['last'])-int(r['first'])+1
for r in calendar:
    assert 190<=int(r['draws'])<=199 and float(r['low'])<=float(r['high'])
    assert all(isfinite(float(r[k])) for k in ('estimate','low','high'))
for mode,pct in [('raw',0),('overlap',100)]:
    ref=next(r for r in curve if r['stage']=='global' and int(r['pct'])==pct)
    est={(r['metric'],r['arm']):float(r['estimate']) for r in calendar if r['weight']==mode}
    for arm in arms:
        eq(est['month',arm],float(ref[arm]))
        eq(est['month_year',arm]-est['month',arm],est['year_adjustment',arm])
    for key in ['month','month_year','year_adjustment','region_month_per_year','cell_month_per_year']:
        eq(est[key,'introduced']-est[key,'native'],est[key,'difference'])
print('Verified calendar contrasts, repeated-area coverage and reference slopes.')
