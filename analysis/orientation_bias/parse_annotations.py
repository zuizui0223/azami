"""Convert manually marked sheet pixel coordinates. No predicted values visible
during manual reference creation. Missing axes remain unreferenceable."""
import json
from pathlib import Path
D=Path(__file__).resolve().parent
rows=json.loads((D/'roster.json').read_text());a={}
for l in (D/'annotation.txt').read_text().splitlines():
    if l.startswith('#') or not l.strip():continue
    z=l.split();i=int(z[0]);assert i not in a
    if z[1]=='exclude':a[i]=None;continue
    a[i]=(z[1],z[2],list(map(int,z[3:])))
assert set(a)=={r['ordinal'] for r in rows},(set(a),len(rows))
for r in rows:
    i=r['ordinal'];r.update(view='excluded',bbox_normalized=None,keypoints=None,identity=None,condition=None)
    if a[i] is None:continue
    v,condition,z=a[i];assert v in ['side','oblique','frontal_or_uncertain'];assert len(z)==10
    x,y,w,h=[r['sheet_'+k] for k in ['x','y','w','h']]
    def f(x0,y0):return [(x0-x)/w,(y0-y)/h]
    b=f(*z[:2])+f(*z[2:4]);k=[None if z[j]==-1 else f(*z[j:j+2]) for j in (4,6,8)]
    assert all(0<=q<=1 for q in b),(i,b)
    assert all(p is None or all(lo<=c<=hi for lo,c,hi in zip(b[:2],p,b[2:])) for p in k),(i,b,k)
    assert b[2]>b[0] and b[3]>b[1]
    r.update(view=v,bbox_normalized=b,keypoints=k,condition=condition)
(D/'manifest.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False))
print(len(rows),sum(r['bbox_normalized'] is not None for r in rows),sum(r['keypoints'] is not None and all(x is not None for x in r['keypoints'][:2]) for r in rows))
