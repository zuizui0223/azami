"""Grid-free native Part I distribution pilot. No 1/5-degree comparisons.
One fixed 250 km neighbourhood radius, centres separated by >=500 km within
taxa. Anchor-based regional estimates and all-record signed probabilities
are distinct estimands. Native photos only; no estimated selection correction.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from statsmodels.stats.multitest import multipletests
from analysis.v5 import probability_distribution_pilot as P
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_bidirectional_distance as D
from analysis.v5 import part1_all_eligible as A
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

RADIUS=250.
MIN_RECORDS=10
CANDIDATES=1024
MAX_ANCHORS=64
BOOT=1999
SIGNED_BOOT=3999
SEED=20261208
METRICS=("distinct_l2","tv_plugin","median_distance")
ENDS=("joint","angle","chroma","outline")
CLIM=B.CLIMATE+B.EXTRA
TRAITS=B.TRAITS
AXES=B.AXES
EARTH=6371.0088

def unit(geo):
    a,b=np.radians(geo).T
    return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])

def chord(km):return 2*np.sin(km/(2*EARTH))

def anchors(geo,seed):
    v=unit(geo); tree=cKDTree(v)
    cand=np.unique(geo,axis=0)
    rng=np.random.default_rng(seed)
    if len(cand)>CANDIDATES:
        cand=cand[np.sort(rng.choice(len(cand),CANDIDATES,replace=False))]
    u=unit(cand)
    if not len(u):return []
    cnt=tree.query_ball_point(u,chord(RADIUS),return_length=True)
    active=np.flatnonzero(cnt>=MIN_RECORDS)
    if not len(active):return []
    # Random first eligible anchor; subsequent farthest geographic anchors.
    # Candidate/anchor caps are computational approximations, not cell sizes.
    first=int(rng.choice(active));best=np.full(len(u),np.inf);chosen=[]
    j=first
    while len(chosen)<MAX_ANCHORS:
        chosen.append(j)
        best=np.minimum(best,np.linalg.norm(u-u[j],axis=1))
        eligible=active[best[active]>chord(2*RADIUS)+1e-12]
        if not len(eligible):break
        j=int(eligible[np.argmax(best[eligible])])
    result=[(cand[j],np.asarray(tree.query_ball_point(u[j],chord(RADIUS)),int)) for j in chosen]
    ix=np.concatenate([a[1] for a in result])
    assert len(ix)==len(np.unique(ix)) and all(len(a[1])>=MIN_RECORDS for a in result)
    return result

def prepare(d,cut,mean,sd):
    taxa=[]
    for it,(_,g) in enumerate(d.groupby("accepted_key",sort=True)):
        geo=g[["latitude","longitude"]].to_numpy(float)
        xx=(g[list(CLIM)].to_numpy(float)-mean[:5])/sd[:5]
        v=g[list(B.PHENOTYPE)].to_numpy(float)
        z=(v-mean[5:])/sd[5:]
        rel=np.quantile(v,[.2,.8],axis=0)
        _,absolute,_=P.codes(v,cut);_,relative,_=P.codes(v,rel)
        probs=np.stack([absolute==0,absolute==2],axis=2).reshape(len(v),6).astype(float)
        rp=np.stack([relative==0,relative==2],axis=2).reshape(len(v),6).astype(float)
        aa=anchors(geo,SEED+it)
        counts=[];cx=[];med=[];loc=[];ap=[];rr=[];ns=[];cs=[]
        for center,ix in aa:
            counts.append(P.counts(v[ix],cut))
            cx.append(xx[ix].mean(0));med.append(np.median(z[ix],axis=0))
            loc.append(center);ap.append(probs[ix].mean(0));rr.append(rp[ix].mean(0))
            ns.append(len(ix));cs.append(float(np.sqrt(np.mean(xx[ix].var(0)))))
        if aa:
            rg=dict(x=np.stack(cx),y=np.stack(med),geo=np.stack(loc),
                counts=[np.stack([c[j] for c in counts]) for j in range(4)],
                absolute=np.stack(ap),relative=np.stack(rr),n=np.asarray(ns),climate_spread=cs)
        else:rg=None
        taxa.append(dict(x=xx,absolute=probs,relative=rp,n=len(v),region=rg,
             sector=int(np.bincount(geographic_sector(geo[:,1]),minlength=3).argmax()),
             tied_relative=int((rel[0]>=rel[1]).sum())))
    assert sum(t["n"] for t in taxa)==len(d)
    return taxa

def group(a,b,within):
    na,nb=len(a["x"]),len(b["x"])
    if within:i,j=np.triu_indices(na,1)
    else:i,j=np.indices((na,nb)).reshape(2,-1)
    if len(i)<2:return None
    delta=np.abs(a["x"][i]-b["x"][j])
    geo=np.log1p(D.great_circle(a["geo"][i],b["geo"][j])/100)
    clim=np.linalg.norm(delta,axis=1)/np.sqrt(5)
    x=np.column_stack([clim,geo])
    ax=np.column_stack([delta,geo])
    med=np.abs(a["y"][i]-b["y"][j])
    med=np.column_stack([np.linalg.norm(med,axis=1),med])
    ys=[np.column_stack([fun(c[i],e[j]) for c,e in zip(a["counts"],b["counts"])])
        for fun in (P.distinct_l2,P.tv)]+[med]
    xc=x-x.mean(0); ac=ax-ax.mean(0)
    ret=dict(xx=xc.T@xc/len(x),ax=ac.T@ac/len(x),pairs=len(i),near=int((clim<=D.ANALOGUE_RMS).sum()),
             xy=[],yy=[],axy=[],matched=[],contrast=[],distance_mean=[])
    for y in ys:
        yc=y-y.mean(0)
        ret["xy"].append(xc.T@yc/len(x));ret["yy"].append((yc**2).mean(0))
        ret["axy"].append(ac.T@yc/len(x));ret["distance_mean"].append(y.mean(0))
        match=A.nearest_match(geo,y,clim<=D.ANALOGUE_RMS,D.GEO_TOL)
        ret["contrast"].append(match[0] if match else np.full(4,np.nan))
        ret["matched"].append(match[1] if match else 0)
    return ret

def stdslopes(M,C,V):
    b=A.safe_slopes(M,C)
    sx=np.sqrt(np.maximum(np.diagonal(M,axis1=1,axis2=2),0))
    sy=np.sqrt(np.maximum(V,0))
    return np.divide(b*sx[:,:,None],sy[:,None,:],out=np.full_like(b,np.nan),where=sy[:,None,:]>1e-12)

def infer(v):
    B.BOOT=BOOT
    return B.report(v,True)

def distance(taxa,out,axisout,support):
    t=[x for x in taxa if x["region"] is not None]
    sec=np.array([x["sector"] for x in t])
    for within in (True,False):
        lev="within_taxon" if within else "cross_sector_taxon_pair"
        records=[];aa=[];bb=[]
        for i in range(len(t)):
            for j in ([i] if within else range(i+1,len(t))):
                if not within and sec[i]==sec[j]:continue
                g=group(t[i]["region"],t[j]["region"],within)
                if g is not None:records.append(g);aa.append(i);bb.append(j)
        i,j=np.asarray(aa,int),np.asarray(bb,int)
        base=np.ones(len(i),bool)
        gate=len(i)>0 and D.support(i,j,base)
        if len(i):
            W=D.taxon_weights(sec,BOOT,np.random.default_rng(SEED))
            def agg(x,mask=base):
                return A.weighted_groups(np.asarray(x),W,i,j,within,mask)
            M=agg([g["xx"] for g in records]);Z=agg([g["ax"] for g in records])
        support.append(dict(level=lev,taxa=len(np.unique(np.r_[i,j])),groups=len(i),
            anchor_taxa=len(t),anchors=sum(len(v["region"]["n"]) for v in t),
            covered_records=sum(int(v["region"]["n"].sum()) for v in t),
            pairs=sum(g["pairs"] for g in records),analogue_pairs=sum(g["near"] for g in records),
            status="supported" if gate else "insufficient_groups"))
        for m,metric in enumerate(METRICS):
            slopes=np.full((BOOT+1,2,4),np.nan);axes=np.full((BOOT+1,6,4),np.nan)
            con=np.full((BOOT+1,4),np.nan);dist=np.full((BOOT+1,4),np.nan)
            matched=0
            if len(i):
                V=agg([g["yy"][m] for g in records])
                dist=agg([g["distance_mean"][m] for g in records])
                if gate:
                    slopes=stdslopes(M,agg([g["xy"][m] for g in records]),V)
                    axes=stdslopes(Z,agg([g["axy"][m] for g in records]),V)
                mask=np.array([g["matched"][m]>0 for g in records])
                matched=sum(g["matched"][m] for g in records)
                if D.support(i,j,mask):
                    con=agg([g["contrast"][m] for g in records],mask)
            for h,name in enumerate(("climate_distance","geographic_distance","analogue_minus_control","mean_distance")):
                for k,ep in enumerate(ENDS):
                    v=slopes[:,h,k] if h<2 else con[:,k] if h==2 else dist[:,k]
                    B.BOOT=BOOT
                    f=B.report(v,metric=="distinct_l2" and h<3)
                    out.append(dict(level=lev,metric=metric,effect=name,endpoint=ep,matched_pairs=matched,**f))
            for h,name in enumerate((*AXES,"geographic_distance")):
                for k,ep in enumerate(ENDS):
                    B.BOOT=BOOT
                    axisout.append(dict(level=lev,metric=metric,axis=name,endpoint=ep,
                         **B.report(axes[:,h,k],metric=="distinct_l2")))

def signed(taxa,mode,scope,rows):
    selected=[t if scope=="all_records" else t["region"] for t in taxa]
    selected=[t for t in selected if t is not None]
    if not len(selected):return
    m=[];mu=[]
    for t in selected:
        z=np.column_stack([t["x"],t[mode]])
        w=np.full(len(z),1/len(z))
        m.append(B.cov(z,w));mu.append(w@z)
    W=A.norm_rows(np.vstack([np.ones(len(selected)),np.random.default_rng(SEED+5).multinomial(
         len(selected),np.full(len(selected),1/len(selected)),size=SIGNED_BOOT)]))
    V=B.aggregate(np.stack(m),W);M=B.batched_cov(np.stack(mu),W)
    wi=A.safe_slopes(V[:,:5,:5],V[:,:5,5:])
    be=A.safe_slopes(M[:,:5,:5],M[:,:5,5:])
    levels={"within_taxon":wi}
    if mode=="absolute":levels.update(among_taxa=be,among_minus_within=be-wi)
    for lev,b in levels.items():
        for i,axis in enumerate(AXES):
            for j,trait in enumerate(TRAITS):
                for k,tail in enumerate(("low","high")):
                    B.BOOT=SIGNED_BOOT
                    # Units are probability points per global climate SD, not a bounded forecast.
                    f=B.report(b[:,i,2*j+k],scope=="all_records" and mode=="absolute")
                    rows.append(dict(scope=scope,mode=mode,level=lev,axis=axis,trait=trait,tail=tail,
                       taxa=len(selected),records=sum(int(np.sum(t["n"])) for t in selected),**f))

def adjust(df,mask):
    p=df.loc[mask,"p"]
    if "holm" not in df:df["holm"]=np.nan
    if len(p):df.loc[mask,"holm"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)

def self_test():
    P.self_test()
    rng=np.random.default_rng(123)
    geo=np.vstack([rng.normal([0,0],.05,(30,2)),rng.normal([0,8],.05,(30,2)),rng.normal([0,16],.05,(30,2))])
    a=anchors(geo,4);assert len(a)==3 and sum(len(x[1]) for x in a)==90
    v=rng.normal(size=(90,3));c=np.quantile(v,[.2,.8],axis=0)
    counts=[P.counts(v[ix],c) for _,ix in a]
    q=dict(x=np.array([[0.]*5,[1.]*5,[2.]*5]),y=np.array([[0.]*3,[1.]*3,[2.]*3]),
           geo=np.stack([x[0] for x in a]),counts=[np.stack([z[k] for z in counts]) for k in range(4)])
    z=group(q,q,True);assert z["pairs"]==3 and np.asarray(z["xy"]).shape==(3,2,4)
    print("PASS nonoverlapping continuous neighbourhood and distribution dyads")

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    w=d.accepted_key.map(1/d.accepted_key.value_counts()).to_numpy(float)
    cut=P.cuts(d[list(B.PHENOTYPE)].to_numpy(float),[.2,.8],w)
    taxa=prepare(d,cut,mean,sd)
    dist=[];axis=[];freq=[];sup=[]
    distance(taxa,dist,axis,sup)
    for scope in ("all_records","regional_neighbourhood"):
        for mode in ("absolute","relative"):signed(taxa,mode,scope,freq)
    Df=pd.DataFrame(dist);Xf=pd.DataFrame(axis);Ff=pd.DataFrame(freq)
    for joint in (True,False):
        adjust(Df,Df.metric.eq("distinct_l2")&Df.effect.ne("mean_distance")&(Df.endpoint.eq("joint")==joint))
        adjust(Xf,Xf.metric.eq("distinct_l2")&(Xf.endpoint.eq("joint")==joint))
    adjust(Ff,Ff.scope.eq("all_records")&Ff["mode"].eq("absolute"))
    a.out.mkdir(parents=True,exist_ok=True)
    frames={"R1_distance":Df,"R1_climate_axes":Xf,"R1_support":pd.DataFrame(sup),"R2_frequency":Ff}
    for key,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude"}
        f.to_csv(a.out/(key+".csv"),index=False)
        if key=="R1_support":print(f.to_string(index=False),flush=True)
        elif key=="R1_distance":print(f[(f.endpoint=="joint")&(f.metric=="distinct_l2")].to_string(index=False),flush=True)
        elif key=="R2_frequency":print(f[(f.trait=="chroma")&f["mode"].eq("absolute")].to_string(index=False),flush=True)
    summary=dict(source=prov,status="COMPLETE",no_geographic_cells=True,
       neighbourhood_radius_km=RADIUS,minimum_records=MIN_RECORDS,candidate_cap=CANDIDATES,anchor_cap=MAX_ANCHORS,
       radius_role="single geographic support for empirical distributions; no spatial-grain comparison",
       native_cutpoints=cut.tolist(),native_cutpoint_target="equal taxon 20/80 percentiles",traits=TRAITS,
       all_records=len(d),taxa=len(taxa),relative_degenerate_taxon_traits=sum(t["tied_relative"] for t in taxa),
       anchored_taxa=sum(t["region"] is not None for t in taxa),boot=BOOT,signed_boot=SIGNED_BOOT,
       primary_R1="distinct-record categorical squared L2; can be negative under finite sampling; not biological distance correction",
       primary_R2="all-record equal-taxon linear probability projections; regional sensitivity on disjoint neighbourhoods",
       no_fitted_observation_bias_correction=True,conditional_taxon_uncertainty=True,aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(summary,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
