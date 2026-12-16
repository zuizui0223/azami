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
