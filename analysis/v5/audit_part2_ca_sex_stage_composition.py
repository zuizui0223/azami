"""CA angle mixture diagnostic from frozen aggregate ZIPs; no raw observation access.
Usage: python audit.py PR279.zip PR257.zip [output.csv]
"""
import csv, hashlib, io, math, sys, zipfile
from collections import defaultdict
from pathlib import Path

H279='1a4ba752c033bf46eb8f139a2a63a58aab26e484227cfb2e39c059325672d9a8'
H257='9a95613b71447066cd4b6d723ab38153792ad95f71601b2d7af3262995c70ed3'
CA='Cirsium arvense'
CATS=('low','middle','high')
TOL=1e-10

def read(path,sha,member,n):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==sha
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        rows=list(csv.DictReader(io.TextIOWrapper(z.open(member),encoding='utf-8-sig')))
    assert len(rows)==n
    return rows

def bound(p,q):
    """TV lower bound for arbitrary class mixtures; exact for two classes
    using three-category probabilities alone. Conditional distributions unobserved.
    """
    assert min(p+q)>=-TOL and abs(sum(p)-1)<TOL and abs(sum(q)-1)<TOL
    d=[b-a for a,b in zip(p,q)]
    tv=.5*sum(map(abs,d))
    if tv<TOL: return tv,0.
    # full intersection of p+t(q-p) with probability simplex
    lo=max(-a/v for a,v in zip(p,d) if v>0)
    hi=min(-a/v for a,v in zip(p,d) if v<0)
    assert lo<=TOL and hi>=1-TOL
    delta=1/(hi-lo)
    assert delta>=tv-TOL and delta<=1+TOL
    # reconstruct both mixtures from extremal conditional probability vectors
    l=[a+lo*v for a,v in zip(p,d)]; r=[a+hi*v for a,v in zip(p,d)]
    assert min(l+r)>=-TOL
    for t,want in [(0,p),(1,q)]:
        w=(t-lo)/(hi-lo)
        assert max(abs((1-w)*a+w*b-c) for a,b,c in zip(l,r,want))<TOL
    return tv,delta

def row(source,key,p,q,m0,m1,v0,v1):
    tv,binary=bound(p,q)
    d=[b-a for a,b in zip(p,q)]
    return dict(source=source,key=key,low_delta=d[0],middle_delta=d[1],high_delta=d[2],
                mean_delta=m1-m0,variance_delta=v1-v0,TV_min_any_composition=tv,
                min_binary_composition=binary,
                middle_contrast_if_10pp=abs(d[1])/.10,
                middle_contrast_if_20pp=abs(d[1])/.20)

def main(a,b,out):
    # synthetic checks: identical, disjoint, known nontrivial collinear endpoints
    assert bound([.2,.6,.2],[.2,.6,.2])==(0.,0.)
    assert bound([1.,0.,0.],[0.,1.,0.])==(1.,1.)
    t,v=bound([.6,.3,.1],[.4,.4,.2]); assert abs(t-.2)<TOL and abs(v-.25)<TOL
    g=defaultdict(dict)
    for x in read(a,H279,'traits.csv',1560):
        if x['species']==CA and x['trait']=='angle':
            k=tuple(x[k] for k in ('distance_km','target_component','weight','hdr'))
            assert x['metric'] not in g[k]; g[k][x['metric']]=x
    assert len(g)==36
    result=[]
    for k,x in sorted(g.items()):
        assert set(x)==set(CATS+('mean','variance'))
        for z in x.values():
            assert abs(float(z['target_exterior'])-float(z['target_core'])-float(z['exterior_minus_core']))<TOL
        def f(metric,band):return float(x[metric]['target_'+band])
        result.append(row('PR279','|'.join(k),[f(c,'core') for c in CATS],[f(c,'exterior') for c in CATS],f('mean','core'),f('mean','exterior'),f('variance','core'),f('variance','exterior')))
    # all archived CA count/calendar sensitivities; no outcome-based exclusion
    for x in read(b,H257,'contrasts.csv',128):
        if x['species']!=CA: continue
        def f(metric,arm):return float(x[metric+'_'+arm])
        for c in CATS+('mean','variance'):
            assert abs(f(c,'I')-f(c,'N')-float(x[c+'_delta']))<TOL
        k='|'.join(x[k] for k in ('panel','weight','subset','scheme','distribution'))
        result.append(row('PR257',k,[f(c,'N') for c in CATS],[f(c,'I') for c in CATS],f('mean','N'),f('mean','I'),f('variance','N'),f('variance','I')))
    assert len(result)==120
    with open(out,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]));w.writeheader();w.writerows(result)
    return result

def common_direction(rows,out):
    g=defaultdict(list)
    for a in rows:
        if a['source']=='PR279':
            dist,component,weight,hdr=a['key'].split('|')
            g[(dist,weight,hdr)].append(a)
    assert len(g)==12
    r=[]
    for k,v in sorted(g.items()):
        assert len(v)==3
        low=[a['low_delta'] for a in v]; mid=[a['middle_delta'] for a in v]
        mean=[a['mean_delta'] for a in v]
        # A common binary class mixture implies one common direction for all
        # three category changes; positive middle forces the same sign of low.
        assert min(mid)>0
        ratio=[a/b for a,b in zip(low,mid)]
        r.append(dict(distance=k[0],weight=k[1],hdr=k[2],all_middle_positive=True,
                      low_mixed=min(low)<0<max(low),mean_mixed=min(mean)<0<max(mean),
                      min_low_middle_ratio=min(ratio),max_low_middle_ratio=max(ratio)))
    with open(out,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
    return r

if __name__=='__main__':
    out=Path(sys.argv[3] if len(sys.argv)>3 else 'bounds.csv')
    r=main(sys.argv[1],sys.argv[2],out)
    c=common_direction(r,out.with_name('common_binary_direction.csv'))
    for s in ['PR279','PR257']:
        x=[a for a in r if a['source']==s];print(s,len(x),'TV',min(a['TV_min_any_composition'] for a in x),max(a['TV_min_any_composition'] for a in x),'binary',min(a['min_binary_composition'] for a in x),max(a['min_binary_composition'] for a in x))
    print('Common binary direction inconsistent',sum(x['low_mixed'] for x in c),'of',len(c))
