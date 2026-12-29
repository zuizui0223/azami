import json
from pathlib import Path
D=Path(__file__).resolve().parent
for prefix in ['', 'flowering_']:
    p=D/f'{prefix}roster.json';rows=json.loads(p.read_text());a={}
    for l in (D/f'{prefix}annotation.txt').read_text().splitlines():
        if l.startswith('#') or not l.strip():continue
        s=l.split();i=int(s[0]);a[i]=(s[1],s[2],s[3],list(map(int,s[4:])))
    for r in rows:
        i=r['ordinal'];r.update(view='excluded',bbox_normalized=None,keypoints=None,identity=None,condition=None)
        if i not in a:continue
        v,identity,condition,z=a[i];x,y,w,h=[r['sheet_'+k] for k in ['x','y','w','h']]
        def f(x0,y0):return [(x0-x)/w,(y0-y)/h]
        b=f(*z[:2])+f(*z[2:4]);k=[None if z[j]==-1 else f(*z[j:j+2]) for j in (4,6,8)]
        assert all(0<=q<=1 for q in b),(i,b)
        assert all(p is None or all(lo<=c<=hi for lo,c,hi in zip(b[:2],p,b[2:])) for p in k),(i,b,k)
        r.update(view=v,bbox_normalized=b,keypoints=k,identity=None if identity=='-' else identity,condition=condition)
    (D/f'{prefix}manifest.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False))
    print(prefix,len(rows),len(a),sum(r['keypoints'] is not None and all(x is not None for x in r['keypoints'][:2]) for r in rows))
