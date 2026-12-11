"""Targeted robustness of PR265 chroma cross-level moderator; no new discovery search."""
import argparse
import gc
import json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_v18_precipitation_components as C

R,D,V,H,M,G,B,S=C.R,C.D,C.V,C.H,C.M,C.G,C.B,C.S
METHODS=C.METHODS
OTHER=[i for i in range(5) if i not in (R.P,R.SAX)]
NAMES=(*C.NAMES,*(f"mean_{B.AXES[i]}_x_within_{B.AXES[j]}" for i in OTHER for j in (R.P,R.SAX)),
       "mean_geo_x","mean_geo_y","mean_geo_z",
       *(f"mean_geo_{a}_x_within_{B.AXES[j]}" for a in ("x","y","z") for j in (R.P,R.SAX)))
FOCAL=20
P0=22
P1=28
P2=37
SPECS={"C0_original":P0,"C1_mean_climate":P1,"C2_mean_climate_geography":P2}
# Historical PR265 aggregate rows, actual independent archived replay.
BASE_REF=np.array([
[-.1382573444,.000538184155,.00349881506],
[.04358295006,.01133283616,.01732316757],
[-.1818402945,8.173352366e-06,.0001088092548],
[.1381419803,.003219024273,.005279489026],
[-.03613984542,.01074266912,.01893554936],
[.1742818257,.0006626708828,.001296501345],
[-.3229616949,1.386881869e-09,1.057959013e-07],
[-.01468511968,.439803332,.4561635043],
[-.3082765752,1.393413111e-08,3.182849291e-07],
[-.04904271476,.4984126575,.561575365],
[-.1102657404,.0392486993,.1098948765],
[.06122302559,.2208099011,.2728767235],
[.1052296089,.06466341727,.09708265592],
[.04571756877,.04533832053,.1292461236],
[.05951204016,.3222160492,.3858640091]])
COMP_REF=np.array([[.000197134341,.9964096646,.9971498681],
                   [-.1050484929,.0002522859851,.003386795647],
                   [.04403096348,.2374166567,.3693983248]])


def augment(a,xyz):
    old=C.augment(a)
    w=a[:,6:11]
    g=np.asarray(xyz).mean(0)
    extra=[a[0,1+i]*w[:,j] for i in OTHER for j in (R.P,R.SAX)]
    ge=[g[k]*w[:,j] for k in range(3) for j in (R.P,R.SAX)]
    out=np.column_stack([old[:,:-1],*extra,np.broadcast_to(g,(len(a),3)),*ge,a[:,-1]])
    assert out.shape==(len(a),P2+1)
    np.testing.assert_array_equal(out[:,[*range(P0),P2]],old)
    return out


def region(geo):
    lon=geo[:,1];lat=geo[:,0]
    assert np.isfinite(geo).all() and (abs(lon)<=180).all() and (abs(lat)<=90).all()
    return 3*(lat>=0).astype(int)+np.digitize(lon,[-60,60])


def geometry(t,points):
    n=len(points);nn=H.predecessors(points,H.M);chunks=[]
    for start in range(0,n,1024):
        end=min(n,start+1024);idx=nn[start:end];ok=idx>=0
        near=points[np.maximum(idx,0)]
        d=np.linalg.norm(points[start:end,None,:]-near,axis=-1)*H.EARTH
        dd=np.linalg.norm(near[:,:,None,:]-near[:,None,:,:],axis=-1)*H.EARTH
        chunks.append((start,end,idx,ok,d,dd))
    return dict(n=n,label=t["label"],group=t["group"],chunks=chunks)


def project(grams,p):
    ix=[*range(p),P2]
    return [(g[np.ix_(ix,ix)],ld) for g,ld in grams]


def fit(T,grams,p,ratios):
    bl,ld=V.blocks(T,project(grams,p),ratios)
    det=V.fit(bl,ld,sum(t["n"] for t in T))
    if not np.isfinite(det["condition"]) or det["condition"]>=1e10:
        raise np.linalg.LinAlgError("Fixed design ill-conditioned")
    return det


def check_ref(det,indices,reference):
    actual=[]
    for j in indices:
        u=np.eye(len(det["beta"]))[j]
        actual.append([det["beta"][j],*(R.contrast(det,u,m)["p"] for m in METHODS)])
    np.testing.assert_allclose(actual,reference,rtol=1e-6,atol=5.1e-7)


def selftest():
    C.selftest()
    rng=np.random.default_rng(991)
    truth=rng.normal(size=P2)
    ts=[];gs=[]
    for i in range(60):
        x=rng.normal(size=(65,5))+rng.normal(size=5)
        m=x.mean(0)
        a=np.column_stack([np.ones(len(x)),np.broadcast_to(m,x.shape),x-m,np.full(len(x),i%2),np.zeros(len(x))])
        xyz=rng.normal(size=(len(a),3))*.15+rng.normal(size=3)
        xyz/=np.linalg.norm(xyz,axis=1)[:,None]
        z=augment(a,xyz)
        z[:,-1]=z[:,:-1]@truth+rng.normal(scale=.0001,size=len(x))
        t=dict(n=len(x),label="unmapped",group=("unknown",i))
        ts.append(t);gs.append((z.T@z,0.))
    det=fit(ts,gs,P2,[.4,.2,.5,.3])
    np.testing.assert_allclose(det["beta"],truth,atol=.001)
    # Reconstruct original spatial graph in its exact original observation order.
    x=rng.normal(size=(25,6));geo=np.column_stack([rng.uniform(-80,80,25),rng.uniform(-175,175,25)])
    T=H.prepare([dict(z=x,geo=geo)],["unmapped"],42,H.M)[0]
    order=np.random.default_rng(42).permutation(25)
    pts=B.xyz(geo)[order]
    orig,ld=H.vecchia_gram(T,.4,700.)
    got,ld2=V.whiten_gram(geometry(T,pts),T["A"],.4,700.)
    np.testing.assert_allclose(orig,got,atol=1e-10)
    np.testing.assert_allclose(ld,ld2,atol=1e-10)
    np.testing.assert_array_equal(region(np.array([[-1,-180],[-1,-60],[-1,60],[0,-180],[0,-60],[0,180]])),np.arange(6))
    print("PASS expanded synthetic recovery, rebuilt graph identity, sector boundaries",flush=True)


def emit(det,spec,omission,retained,rows,full):
    ids=range(len(det["beta"])) if full else (FOCAL,)
    for j in ids:
        for method in METHODS:
            rows.append(dict(spec=spec,omission=omission,axis=NAMES[j],method=method,
                retained_taxa=len(retained),retained_records=det["n"],modeled_blocks=det["g"],
                condition=det["condition"],status="ok",**R.contrast(det,np.eye(len(det["beta"]))[j],method)))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):parser.add_argument("--"+k,type=Path)
    a=parser.parse_args();selftest()
    if a.self_test:return
    assert all(x is not None for x in (a.source,a.receipt,a.out))
    D.frozen_reference()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=set(d.accepted_key);_,mean,sd=B.prepare(d,"photo_equal")
    single,_=D.trait_cohorts(a.source)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    _,old_v=M.reference_tables()
    trait="chroma";i=list(R.TRAITS).index(trait)
    df=single[trait];taxa,_=G.prepare(df,trait,mean,sd)
    keys=list(df.groupby("accepted_key",sort=True).groups)
    lab=D.resolve(raw,keys,mp);seed=20261208+10000*i
    T=H.prepare(taxa,lab,seed,H.M)
    theta=M.reference_theta(old_v,trait,"vecchia15")
    ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
    retained=[];grams=[];cache=[];original=[];old=[];c0=[]
    for k,(t,key,rawt) in enumerate(zip(T,keys,taxa,strict=True)):
        if key not in roster:continue
        order=np.random.default_rng(seed+k).permutation(t["n"])
        geo=rawt["geo"][order];pts=B.xyz(rawt["geo"])[order]
        z=augment(t["A"],pts)
        g,ld=V.whiten_gram(t,z,ratio,scale)
        g0,ld0=H.vecchia_gram(t,ratio,scale)
        g3,ld3=V.whiten_gram(t,R.augment(t["A"]),ratio,scale)
        gc0,ldc=V.whiten_gram(t,C.augment(t["A"]),ratio,scale)
        ix=[*range(P0),P2]
        np.testing.assert_allclose(g[np.ix_(ix,ix)],gc0,rtol=1e-9,atol=1e-7)
        np.testing.assert_allclose(C.PROJ.T@gc0@C.PROJ,g3,rtol=1e-9,atol=1e-7)
        np.testing.assert_allclose(g3[np.ix_(C.BASE,C.BASE)],g0,rtol=1e-9,atol=1e-7)
        np.testing.assert_allclose([ld,ld3,ldc],[ld0]*3,rtol=1e-10,atol=1e-9)
        slim={q:t[q] for q in ("n","label","group")}
        retained.append(slim);grams.append((g,ld));original.append((g0,ld0));old.append((g3,ld3));c0.append((gc0,ldc))
        cache.append((pts,z,region(geo)))
    del T,taxa,single,raw;gc.collect()
    n=sum(t["n"] for t in retained)
    assert len(retained)==242 and n==186436
    bl,ld=V.blocks(retained,original,ratios);base=V.fit(bl,ld,n);assert base["g"]==152
    re=pd.DataFrame(V.emit(base,trait,"common242_original"))
    actual=[]
    for axis in B.AXES:
        for level in ("among_taxa","within_taxon","among_minus_within"):
            q=re[(re.axis==axis)&(re.level==level)].set_index("uncertainty")
            actual.append([q.loc["block_score","beta"],*(q.loc[m,"p"] for m in METHODS)])
    np.testing.assert_allclose(actual,BASE_REF,rtol=1e-6,atol=1e-10)
    bl,ld=V.blocks(retained,old,ratios);m3=V.fit(bl,ld,n)
    check_ref(m3,[14,17],C.REF[trait])
    bl,ld=V.blocks(retained,c0,ratios);d0=V.fit(bl,ld,n)
    check_ref(d0,[19,20,21],COMP_REF)
    np.testing.assert_allclose([C.equal_test(d0,m)["p"] for m in METHODS],[.003650422368,.03237126937],rtol=1e-6,atol=1e-10)
    rows=[];support=[]
    for spec,p in SPECS.items():
        det=fit(retained,grams,p,ratios)
        if p==P0:np.testing.assert_allclose(det["beta"],d0["beta"],rtol=1e-8,atol=1e-9)
        emit(det,spec,"none",retained,rows,True)
    print("PASS original chroma replay and three full-support fits",flush=True)
    for sector in range(6):
        tg=[];gg=[];removed=0
        for t,gr,(pts,z,reg) in zip(retained,grams,cache,strict=True):
            keep=reg!=sector;nr=int(keep.sum());removed+=t["n"]-nr
            if nr==0:continue
            if nr==t["n"]:tg.append(t);gg.append(gr);continue
            q=geometry(t,pts[keep])
            u=V.whiten_gram(q,z[keep],ratio,scale)
            tg.append({k:q[k] for k in ("n","label","group")});gg.append(u)
        assert sum(t["n"] for t in tg)+removed==n
        support.append(dict(omission=sector,removed_records=removed,retained_taxa=len(tg),
                            retained_records=n-removed,dropped_taxa=242-len(tg)))
        try:
            det=fit(tg,gg,P2,ratios)
            emit(det,"C2_mean_climate_geography",str(sector),tg,rows,False)
        except (np.linalg.LinAlgError,FloatingPointError,AssertionError,ValueError) as e:
            for method in METHODS:
                rows.append(dict(spec="C2_mean_climate_geography",omission=str(sector),axis=NAMES[FOCAL],
                    method=method,retained_taxa=len(tg),retained_records=n-removed,status=type(e).__name__))
        print("Sector",sector,"complete; removed",removed,"retained taxa",len(tg),flush=True)
    f=pd.DataFrame(rows);sup=pd.DataFrame(support)
    assert len(f)==2*(P0+P1+P2+6) and len(sup)==6
    a.out.mkdir(parents=True,exist_ok=False)
    f.to_csv(a.out/"coefficients.csv",index=False)
    sup.to_csv(a.out/"omission_support.csv",index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V18_CHROMA_MODERATOR_ROBUSTNESS_COMPLETE",
        original_chroma_coefficients=15,original_m3=2,original_components=3,source=prov,
        limitations="Post-discovery conditional robustness, original fixed covariance and modeled-block intervals. Omit actual sector observations and rebuild graph, freeze original taxon means. No independent geographic inference, causal mechanism or new significance family."),indent=2)+"\n")
    print(f[f.axis==NAMES[FOCAL]].to_csv(index=False),flush=True)

if __name__=="__main__":main()
