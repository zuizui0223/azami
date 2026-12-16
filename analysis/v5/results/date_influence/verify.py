"""Check exported aggregate contrasts, including paired differences."""
import csv
import math
from pathlib import Path

def read(name):
    with (Path(__file__).parent / name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

def match(x,y):
    if not math.isclose(float(x),float(y),abs_tol=1e-8,rel_tol=1e-8):
        raise ValueError((x,y))

metrics=['between','between_month_adjusted','within_month','within_month_year']
arms=['native','introduced','difference']
d=read('deletions.csv')
p=read('paired.csv')
match(len(d),147)
match(len(p),72)
for arm,n in zip(arms,[57,90]):
    match(sum(r['removed_from']==arm for r in d),n)
for r in d:
    for m in metrics:
        match(r[m+'_difference'],float(r[m+'_introduced'])-float(r[m+'_native']))
z={(r['stage'],r['metric'],r['arm']):float(r['estimate']) for r in p}
for r in p:
    if not (float(r['low'])<=float(r['high']) and 190<=int(r['refits'])<=199):
        raise ValueError(r)
    k,m=r['stage'],r['metric']
    match(z[k,m,'difference'],z[k,m,'introduced']-z[k,m,'native'])
for m in metrics:
    for arm in arms:
        for key,a,b in [('selection','restricted','global'),('weight_change','refitted','restricted'),('total_change','refitted','global')]:
            match(z[key,m,arm],z[a,m,arm]-z[b,m,arm])
    print(m)
    for arm in arms:
        vs=[float(r[m+'_'+arm]) for r in d]
        print(arm, min(vs),max(vs))
    print('negative native, positive introduced',sum(float(r[m+'_native'])<0<float(r[m+'_introduced']) for r in d))
