"""Fixed support-first native versus introduced climate displacement contrasts.
Same annual-core label, observation cohort, scales. No new significance search.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.stats import t
from analysis.v5 import part2_frequency_climate_geography as G
A,F,R,N,C,P=G.A,G.F,G.R,G.N,G.C,G.P
OUT=A.ROOT/"r4_native_introduced_direction"
MIN_PAIRS=25
MIN_BLOCKS=8
MIN_RECORDS=20
CAL=.9/np.sqrt(3)
COS=.5
SEED=20261209

def assign(cost, valid):
    """Maximum-cardinality then minimum-cost, with a unique dummy per row."""
    n,m=cost.shape
    if not n or not m:return np.empty((0,2),int)
    assert np.isfinite(cost[valid]).all() and (cost[valid]>=0).all()
    L=(n+1)*(1+float(cost[valid].max(initial=0)))
    mat=np.column_stack((np.where(valid,cost,2*L),np.full((n,n),L)))
    a,b=linear_sum_assignment(mat)
    keep=b<m
    assert valid[a[keep],b[keep]].all()
    return np.column_stack((a[keep],b[keep]))

def make_pairs(f,lab,x,range_state):
    """1-degree cell x class, without trait outcomes in matching.
    Geographic nearest center within same 20-degree block, and within
    historical destination in introduced range; disjoint cells within class.
    """
    bl=R.block(f)
    region=R.region(f) if range_state=="introduced" else np.repeat("native",len(f))
    geo=R.unit(f.latitude,f.longitude)
    # Retain coordinates only in RAM. Use original 1-degree cell identifiers.
    cells=pd.DataFrame(dict(block=bl,destination=region,cell=f["_cell"].astype(str).to_numpy(),label=lab))
    result=[];coverage=[]
    for (dest,b),gg in cells[cells.label>=0].groupby(["destination","block"],sort=True):
        parts=[[],[]]
        for (cell,k),v in gg.groupby(["cell","label"],sort=True):
            ix=v.index.to_numpy(int)
            center=geo[ix].mean(0);center=center/np.linalg.norm(center)
            parts[int(k)].append(dict(idx=ix,center=center,climate=x[ix].mean(0)))
        a,z=parts
        if not a or not z:continue
        distance=R.km(cdist(np.stack([q["center"] for q in a]),np.stack([q["center"] for q in z])))
        matches=assign(distance/100,distance<=100+1e-8)
        for i,j in matches:
            result.append(dict(core=a[i]["idx"],edge=z[j]["idx"],block=int(b),
                x0=a[i]["climate"],x1=z[j]["climate"],distance=float(distance[i,j])))
        coverage.append((len(a),len(z),len(matches)))
    return result,coverage

def displacement_match(a,b):
    if not a or not b:return np.empty((0,2),int),0,0,0,{}
    x0=np.stack([q["x0"] for q in a]);x1=np.stack([q["x1"] for q in a])
    y0=np.stack([q["x0"] for q in b]);y1=np.stack([q["x1"] for q in b])
    dx=x1-x0;dy=y1-y0;d=x0.shape[1]
    r0=cdist(x0,y0)/np.sqrt(d);r1=cdist(x1,y1)/np.sqrt(d)
    rd=cdist(dx,dy)/np.sqrt(d)
    m0=cdist(x0,y0,"chebyshev");m1=cdist(x1,y1,"chebyshev")
    norms=np.linalg.norm(dx,axis=1)[:,None]*np.linalg.norm(dy,axis=1)[None,:]
    cos=np.divide(dx@dy.T,norms,out=np.full_like(rd,-1.),where=norms>1e-12)
    climate=(r0<=CAL)&(r1<=CAL)&(m0<=1)&(m1<=1)
    valid=climate&(rd<=CAL)&(cos>=COS)
    m=assign(r0+r1+rd,valid)
    info={}
    if len(m):
        i,j=m.T
        for k,v in (("baseline_RMS",r0[i,j]),("peripheral_RMS",r1[i,j]),("displacement_RMS",rd[i,j]),("direction_cosine",cos[i,j])):
            info[k+"_mean"]=float(v.mean());info[k+"_max"]=float(v.max());info[k+"_min"]=float(v.min())
    return m,int(climate.sum()),int(valid.sum()),int(valid.any(1).sum()),info|{"introduced_pairs_with_candidate":int(valid.any(0).sum())}

def support(q):
    n=len(q);blocks=len({v["block"] for v in q})
    return dict(pairs=n,blocks=blocks,core_records=sum(len(v["core"]) for v in q),
        peripheral_records=sum(len(v["edge"]) for v in q))

def gate(q):
    s=support(q)
    return s["pairs"]>=MIN_PAIRS and s["blocks"]>=MIN_BLOCKS and min(s["core_records"],s["peripheral_records"])>=MIN_RECORDS

def wclass(f,ix,observer):
    if not observer:return np.full(len(ix),1/len(ix))
    _,u,c=np.unique(f.user_id.to_numpy()[ix],return_inverse=True,return_counts=True)
    w=1/c[u];return w/w.sum()

def diffs(q,f,y,observer):
    return np.stack([np.average(y[v["edge"]],axis=0,weights=wclass(f,v["edge"],observer))-
        np.average(y[v["core"]],axis=0,weights=wclass(f,v["core"],observer)) for v in q])

def meat(u,g):
    groups,inv=np.unique(g,return_inverse=True,axis=0)
    s=np.zeros((len(groups),u.shape[1]));np.add.at(s,inv,u)
    return (s*s).sum(0)*len(groups)/max(1,len(groups)-1)

def interval(est,u,a,b=None):
    """Conditional cluster sandwich. Two-way for the directly matched contrast;
    report no interval for negative variance (no arbitrary clipping)."""
    va=meat(u,a)
    k=len(np.unique(a))
    if b is not None:
        # Separate range clusters; same-cell cross-range geography is a limitation.
        va=va+meat(u,b)-meat(u,np.column_stack((a,b)))
        k=min(k,len(np.unique(b)))
    ok=np.isfinite(va)&(va>=0)
    se=np.where(ok,np.sqrt(np.maximum(va,0)),np.nan)
    cr=t.ppf(.975,k-1)
    return est-cr*se,est+cr*se

def curve(q,f,z,observer):
    ff=[];pp=[];yy=[];ww=[]
    for p,v in enumerate(q):
        for k,key in enumerate(("core","edge")):
            ix=v[key];ff.append(N.features(z[ix]));pp.extend([p]*len(ix))
            yy.extend([k]*len(ix));ww.extend(wclass(f,ix,observer))
    d=dict(f=np.vstack(ff),p=np.array(pp),y=np.array(yy,float),w=np.array(ww),blocks=np.array([v["block"] for v in q]))
    beta,s,h=N.fit_raw(d,np.arange(6))
    np.testing.assert_allclose(s.sum(0),0,atol=1e-6)
    return beta,s@np.linalg.inv(h)

def add_rows(sp,scope,mode,kind,labels,est,inf,ga,gb,passed,out):
    if passed and est is not None:lo,hi=interval(est,inf,ga,gb)
    else:lo=hi=np.full(len(labels),np.nan)
    for j,label in enumerate(labels):
        out.append(dict(species=sp,scope=scope,weight=mode,kind=kind,endpoint=label,
            estimate=float(est[j]) if est is not None else np.nan,lo=float(lo[j]),hi=float(hi[j]),
            status="conditional_pointwise" if np.isfinite(lo[j]) else ("descriptive_only" if est is not None else "not_estimable")))

def evaluate(sp,scope,q,f,z,y,out,other=None):
    names=tuple(C.ENDPOINTS)
    terms=tuple(R.TRAITS)+tuple(v+"_quadratic" for v in R.TRAITS)
    direct=other is not None
    a=np.array([v["block"] for v in q])
    b=None if not direct else np.array([v["block"] for v in other[0]])
    passed=gate(q) and (not direct or gate(other[0]))
    for obs in (False,True):
        mode="observer_balanced" if obs else "equal_cell_class"
        if not len(q):
            add_rows(sp,scope,mode,"frequency",names,None,None,a,b,False,out)
            add_rows(sp,scope,mode,"curve",terms,None,None,a,b,False,out)
            continue
        d=diffs(q,f,y,obs)
        if direct:d=diffs(other[0],other[1],other[3],obs)-d
        est=d.mean(0);u=(d-est)/len(d)
        add_rows(sp,scope,mode,"frequency",names,est,u,a,b,passed,out)
        beta=score=None
        # Do not fit six-term curves below fixed support gate.
        if passed:
            try:
                beta,score=curve(q,f,z,obs)
                if direct:
                    bb,ss=curve(other[0],other[1],other[2],obs)
                    beta,score=bb-beta,ss-score
            except (ValueError,AssertionError,np.linalg.LinAlgError):
                beta=score=None
        add_rows(sp,scope,mode,"curve",terms,beta,score,a,b,passed,out)

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(A.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    ln=F.labels(sn,tr,edges,nat,inv,"core95");li=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((li==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    x0,x1=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    # Only eligibility, location and climate used up to the match.
    a,ca=make_pairs(sn,ln,x0,"native");b,cb=make_pairs(si,li,x1,"introduced")
    m,candidates,valid,available,info=displacement_match(a,b)
    aa=[a[i] for i in m[:,0]];bb=[b[j] for j in m[:,1]]
    for state,lab,qs,cc in (("native",ln,a,ca),("introduced",li,b,cb)):
        out["support"].append(dict(species=sp,scope=state,all_core=int((lab==0).sum()),
            all_peripheral=int((lab==1).sum()),out_of_grid=int((lab==-1).sum()),
            **support(qs),gate=gate(qs)))
        # Report all five signed climate changes, no selection of a direction.
        for name in ("all_geographic_pairs","common_climate_pairs"):
            sub=qs if name=="all_geographic_pairs" else (aa if state=="native" else bb)
            if not sub:continue
            dx=np.stack([v["x1"]-v["x0"] for v in sub]);dominant=np.argmax(abs(dx),axis=1)
            for j,axis in enumerate(A.AXES):
                out["climate"].append(dict(species=sp,range_state=state,scope=name,axis=axis,
                    pairs=len(dx),mean_change=float(dx[:,j].mean()),sd=float(dx[:,j].std()),
                    dominant_positive=int(((dominant==j)&(dx[:,j]>0)).sum()),
                    dominant_negative=int(((dominant==j)&(dx[:,j]<0)).sum())))
    for state,q in (("matched_native",aa),("matched_introduced",bb)):
        out["support"].append(dict(species=sp,scope=state,**support(q),gate=gate(q)))
    out["match"].append(dict(species=sp,baseline_peripheral_candidates=candidates,directional_candidates=valid,
        native_pairs_with_candidate=available,matched_pairs=len(m),direct_gate=gate(aa) and gate(bb),**info))
    # Outcome extraction only after support decisions fixed.
    z0,z1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(z0,[.2,.8],axis=0);y0=C.profiles(z0,cut);y1=C.profiles(z1,cut)
    assert y0.shape[1]==len(C.ENDPOINTS)
    for scope,q,f0,z,y in (("native_all",a,sn,z0,y0),("introduced_all",b,si,z1,y1),
        ("native_matched",aa,sn,z0,y0),("introduced_matched",bb,si,z1,y1)):
        evaluate(sp,scope,q,f0,z,y,out["effects"])
    evaluate(sp,"introduced_minus_native_matched",aa,sn,z0,y0,out["effects"],other=(bb,si,z1,y1))
    print(sp,"support",support(a),support(b),"common",support(aa),support(bb),"gate",gate(aa) and gate(bb),flush=True)

def self_test():
    # Greedy nearest would lose a feasible match.
    a=assign(np.array([[0.,1.],[0.,2.]]),np.array([[1,1],[1,0]],bool))
    assert set(map(tuple,a))=={(0,1),(1,0)}
    q=lambda dx:dict(x0=np.zeros(5),x1=np.array(dx),core=np.arange(10),edge=np.arange(10,20),block=0)
    a=[q([.4,0,0,0,0])]
    assert len(displacement_match(a,[q([.4,0,0,0,0])])[0])==1
    assert len(displacement_match(a,[q([-.4,0,0,0,0])])[0])==0
    assert len(displacement_match(a,[])[0])==0
    rng=np.random.default_rng(6);u=rng.normal(size=(32,3));u-=u.mean(0);g=np.repeat(np.arange(8),4)
    lo,hi=interval(np.zeros(3),u/32,g);assert np.all(lo<0) and np.all(hi>0)
    print("PASS maximal matching, same/opposite climate direction and cluster interval identities",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("support","match","climate","effects")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for k,v in out.items():
        d=pd.DataFrame(v)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key","cell","block"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k!="effects":print(k+"\n"+d.to_string(index=False),flush=True)
        else:print(k+"\n"+d[d.endpoint.isin(["chroma_low","chroma","chroma_quadratic"])].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source="authenticated 161089 S2",aggregate_only=True,
        support=dict(min_pairs=MIN_PAIRS,min_blocks=MIN_BLOCKS,min_class_records=MIN_RECORDS,climate_RMS=CAL,max_axis=1,cosine=COS),
        method="same raw core95 labels, geographically paired class-cell mean climate, cross-range direction matched, no reuse within class",
        inference="conditional pointwise cluster sandwich, no new p-values; no fit below gates; not selection or causal effects"),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
