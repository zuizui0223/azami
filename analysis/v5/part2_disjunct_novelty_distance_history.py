"""Direct disjunct niche entry and phenotype change, observed isolation and dated context."""
import hashlib,json,sys
from itertools import product
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from pathlib import Path
from analysis.v5.part2_disjunct_components import (
    AXES,TRAITS,TOL,ROOT,DISTANCES,EARTH,endpoints,wgt,summarize_partition
)
OUT=ROOT/"part2_disjunct_novelty_distance_history"
SHA275="3171e4ab5f477b0c6c309202c0da1122873432323dfb9950a15acd45b75534d3"
SHAH="f153b1637efb638f3b403a3d8784fbefe7142d8ca31f1c31cc0a4f798699591c"
KEY=["species","distance_km","target_component","weight"]
BANDS=(.95,.99)
STEP=.25
H=.5
Q=("mean","variance","low","middle","high")

def checked(name,sha):
    p=ROOT/"private"/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    z=ZipFile(p);assert z.testzip() is None
    return z

def membership(z,lo,mask):
    # Exact adjoint of original trilinear lattice and truncated Gaussian.
    pad=int(np.ceil(4*H/STEP))+1
    field=gaussian_filter(np.pad(mask.astype(float),pad),H/STEP,mode="constant",truncate=4.)
    a=z/STEP;b=np.floor(a).astype(np.int64);f=a-b
    base=b-(lo-pad)
    ans=np.zeros(len(z))
    for offset in product((0,1),repeat=3):
        o=np.asarray(offset);i=base+o
        valid=np.all((i>=0)&(i<np.asarray(field.shape)),axis=1)
        coeff=np.prod(np.where(o,f,1-f),axis=1)
        ans[valid]+=coeff[valid]*field[tuple(i[valid].T)]
    assert np.all(ans>=-TOL) and np.all(ans<=1+TOL)
    return np.clip(ans,0.,1.)

def core(U,x,w,p):
    lo,hi,d,mask,n,mass=U.hdr(x,w)
    if p!=.95:
        v=np.sort(d.ravel())[::-1]
        cutoff=v[np.searchsorted(np.cumsum(v),p)]
        mask=d>=cutoff;mass=d[mask].sum()
    return lo,mask,float(mass)

def geo(frame):
    return frame[["latitude","longitude"]].to_numpy(float)

def xyz(v):
    lat,lon=np.deg2rad(v).T
    return np.column_stack((np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)))

def nearest(ref,t):
    assert len(ref)>0 and np.isfinite(ref).all() and np.isfinite(t).all()
    d,_=cKDTree(xyz(np.unique(ref,axis=0))).query(xyz(t),k=1)
    return 2*EARTH*np.arcsin(np.clip(d/2,0,1))

def wquant(x,w,q):
    i=np.argsort(x,kind="stable");a=np.cumsum(w[i])
    return float(x[i[min(np.searchsorted(a,q*a[-1]),len(i)-1)]])

def summary(y,w,cut):
    m=w@y;var=w@((y-m)**2)
    lo=w@(y<cut[0]);hi=w@(y>cut[1]);mid=1-lo-hi
    return np.column_stack((m,var,lo,mid,hi))

def ess(w):
    return float(w.sum()**2/(w@w)) if w.sum()>0 else 0.

def band(y,w,u,cut,part):
    v=w*part;mass=float(v.sum());re=ess(v)
    _,k=np.unique(u,return_inverse=True);oe=ess(np.bincount(k,weights=v))
    ok=mass>=.05-TOL and re>=20-TOL and oe>=20-TOL
    return dict(mass=mass,record_ess=re,observer_ess=oe,supported=bool(ok)),summary(y,v/mass,cut) if ok else np.full((3,5),np.nan)

def scopes(auth):
    g=pd.DataFrame([f["properties"] for f in auth["geometry"]["features"]]).drop_duplicates()
    g["LEVEL2_COD"]=pd.to_numeric(g.LEVEL2_COD)
    return {
        "256":("United States",set(g.loc[g.LEVEL2_COD.between(73,78),"LEVEL3_COD"])|{"ASK","ALU"}),
        "48":("Canada",set(g.loc[g.LEVEL2_COD.isin([71,72]),"LEVEL3_COD"])|{"NUN","NWT","YUK"}),
        "159":("Mexico",set(g.loc[g.LEVEL2_COD==79,"LEVEL3_COD"])),
        "20":("Australia mainland",set(g.loc[g.LEVEL2_COD==50,"LEVEL3_COD"])-{"NFK","TAS"}),
        "21":("Tasmania",{"TAS"}),"188":("New Zealand",{"NZN","NZS"}),
        "273":("South Africa",{"CPP","NAT","OFS","TVL"}),"51":("Chile",{"CLC","CLN","CLS"}),
        "200":("Azores",{"AZO"}),"255":("Hawaii",{"HAW"}),"85":("Falkland Islands",{"FAL"}),
        "206":("Reunion",{"REU"}),"248":("Taiwan",{"TAI"}),
        "missing_ECU":("Ecuador",{"ECU"}),"missing_CLM":("Colombia",{"CLM"}),
        "missing_BOL":("Bolivia",{"BOL"}),"missing_PER":("Peru",{"PER"}),"missing_URU":("Uruguay",{"URU"})}

def history(meta,region,user,h,scope,out):
    # National context only; no per-observation year or component age assignment.
    used=np.zeros(len(region),bool)
    for lid,(name,codes) in scope.items():
        if lid=="21" and meta["species"]=="Cirsium arvense":continue
        codes=set(codes)
        if lid=="20" and meta["species"]=="Cirsium arvense":codes.add("TAS")
        hit=np.isin(region,list(codes))
        assert not np.any(used&hit)
        if len(np.unique(user[hit]))<10:continue
        used|=hit
        q=h[(h.taxon==meta["species"])&(h.locationID==lid)]
        assert len(q)<=1
        row=dict(**meta,scope=name,records=int(hit.sum()),observers=len(np.unique(user[hit])),
                 record_fraction=float(hit.mean()),status="missing_species_record" if q.empty else "context_only")
        if len(q):
            a=q.iloc[0]
            row.update(first_record_year=a.firstRecordEvent,verbatim=a.verbatimFirstRecordEvent,
                       precision=a.confidenceFirstRecordEvent,source=a.bibliographicCitation)
        out["history"].append(row)
    if (~used).any():
        out["history"].append(dict(**meta,scope="unresolved_or_sparse",records=int((~used).sum()),
            record_fraction=float((~used).mean()),status="unresolved"))
    assert sum(q["records"] for q in out["history"] if all(q[k]==v for k,v in meta.items()))==len(region)

def self_test():
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    rng=np.random.default_rng(20261212);x=rng.normal(size=(150,3));y=rng.normal(1,size=(160,3))
    w=np.ones(len(x))/len(x);v=np.ones(len(y))/len(y)
    lo,m,mass=core(U,x,w,.95)
    np.testing.assert_allclose(w@membership(x,lo,m),mass,atol=TOL)
    np.testing.assert_allclose(v@membership(y,lo,m),U.geometry(U.hdr(x,w),U.hdr(y,v))["target_mass_in_reference_HDR"],atol=TOL)
    assert np.all(membership(y+100,lo,m)==0)
    np.testing.assert_allclose(nearest(np.array([[0,179.]]),np.array([[0,-179.]])),EARTH*np.pi/90,atol=TOL)
    print("PASS HDR adjoint, exact replay, distant support, great-circle antimeridian",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R=G.A,G.N,G.T,G.F,G.R
    assert U.G.STEP==STEP and U.G.H==H
    with checked("pr275_reference.zip",SHA275) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old={k:pd.read_csv(z.open(k+".csv")) for k in ("components","coverage","signed","overlap")}
    with checked("firstrecords_reference.zip",SHAH) as z:
        hist=pd.read_csv(z.open("focal_first_records.csv"),dtype=str,keep_default_na=False)
        assert len(hist)==33
    with ZipFile(ROOT/"private/authority350.zip") as z:
        scope=scopes(json.loads(z.read("native_sources_350.json")))
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    auth=A.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")

    f='comparison=="introduced_vs_full_native" and weight in ["record","observer"]'
    oo=old["overlap"].query(f+' and space=="annual3"').set_index(KEY)
    os=old["signed"].query(f).set_index(KEY+["endpoint","metric"])
    assert oo.index.is_unique and os.index.is_unique
    out={k:[] for k in ("coverage","components","novelty","traits","distance","history","replay","rank")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));cut=np.quantile(y0,[.2,.8],axis=0)
        a,b,_=U.pca3(x0,x1);x=np.vstack((a,b));rawx=np.vstack((x0,x1))
        _,u=np.unique(frame.user_id.astype(str),return_inverse=True)
        ni,ii=np.arange(n),np.arange(n,n+m)
        nativewild=geo(g[g.range_state.eq("native")]);nativewild=nativewild[np.isfinite(nativewild).all(1)]
        dists={"all_wild_native":nearest(nativewild,geo(si)),"measured_native":nearest(geo(sn),geo(si))}
        for d in DISTANCES:
            ng=summarize_partition(sp,d,"native",ni,frame,u,out)
            ig=summarize_partition(sp,d,"introduced",ii,frame,u,out)
            for gid,j in ig.items():
                history(dict(species=sp,distance_km=d,target_component=gid),frame.tdwg_level3_code.astype(str).to_numpy()[j],u[j],hist,scope,out)
            for mode in ("record","observer"):
                wn=wgt(u[ni],mode);native=summary(y[ni],wn,cut)
                for p in BANDS:
                    lo,mask,expected=core(U,x[ni],wn,p);mem=membership(x,lo,mask)
                    np.testing.assert_allclose(wn@mem[ni],expected,atol=TOL)
                    nc,sc=band(y[ni],wn,u[ni],cut,mem[ni])
                    ne,se=band(y[ni],wn,u[ni],cut,1-mem[ni])
                    for gid,j in ig.items():
                        meta=dict(species=sp,distance_km=d,target_component=gid,weight=mode)
                        key=tuple(meta[k] for k in KEY)
                        wt=wgt(u[j],mode);target=summary(y[j],wt,cut)
                        tc,st=band(y[j],wt,u[j],cut,mem[j])
                        te,et=band(y[j],wt,u[j],cut,1-mem[j])
                        full=float(wt@mem[j])
                        if p==.95:
                            err=abs(full-float(oo.loc[key].target_mass_in_reference_HDR))
                            for i,tr in enumerate(TRAITS):
                                for k,metric in enumerate(Q):
                                    if metric=="middle":continue
                                    z=os.loc[key+(tr,metric)]
                                    err=max(err,abs(native[i,k]-z.reference),abs(target[i,k]-z.target))
                            assert err<TOL,(key,err)
                            out["replay"].append(dict(**meta,max_error=err))
                            for src,v in dists.items():
                                xx=v[j-n]
                                out["distance"].append(dict(**meta,native_reference=src,min_km=float(xx.min()),
                                     q10_km=wquant(xx,wt,.10),median_km=wquant(xx,wt,.50),q90_km=wquant(xx,wt,.90),mean_km=float(wt@xx)))
                        row=dict(**meta,hdr=p,exterior_mass=1-full,
                            climate_TV=float(oo.loc[key].TV),climate_centroid_distance=float(np.linalg.norm(wt@rawx[j]-wn@rawx[ni])),
                            trait_centroid_distance=float(np.linalg.norm(target[:,0]-native[:,0])))
                        for name,s0 in (("native_core",nc),("native_exterior",ne),("target_core",tc),("target_exterior",te)):
                            row.update({name+"_"+k:v for k,v in s0.items()})
                        out["novelty"].append(row)
                        for i,tr in enumerate(TRAITS):
                            for k,metric in enumerate(Q):
                                out["traits"].append(dict(**meta,hdr=p,trait=tr,metric=metric,
                                    native_all=native[i,k],target_all=target[i,k],whole_delta=target[i,k]-native[i,k],
                                    native_core=sc[i,k],native_exterior=se[i,k],
                                    target_core=st[i,k],target_exterior=et[i,k],
                                    exterior_minus_core=et[i,k]-st[i,k],
                                    exterior_minus_native=et[i,k]-native[i,k],
                                    core_minus_native_core=st[i,k]-sc[i,k]))
        print(sp,"direct component comparisons and history coverage complete",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    assert len(out["replay"])==52 and len(out["novelty"])==104 and len(out["traits"])==1560
    # Original component-level unit; never treat observations/weights as replicates.
    v=pd.DataFrame(out["novelty"]);dist=pd.DataFrame(out["distance"]).query('native_reference=="all_wild_native"')
    d=v.merge(dist[KEY+["median_km","min_km"]],on=KEY,validate="many_to_one")
    tv=old["overlap"].query(f+' and space=="trait3"')[KEY+["TV"]].rename(columns={"TV":"trait_TV"})
    d=d.merge(tv,on=KEY,validate="many_to_one")
    tr=pd.DataFrame(out["traits"])
    for k,s in d.groupby(["species","distance_km","weight","hdr"]):
        for a in ("exterior_mass","climate_TV","climate_centroid_distance","median_km","min_km"):
            for b in ("trait_TV","trait_centroid_distance"):
                r=spearmanr(s[a],s[b]).statistic if len(s)>=3 and s[a].nunique()>1 and s[b].nunique()>1 else np.nan
                out["rank"].append(dict(zip(["species","distance_km","weight","hdr"],k),n=len(s),predictor=a,outcome=b,rho=r))
            tt=tr[(tr.species==k[0])&(tr.distance_km==k[1])&(tr.weight==k[2])&(tr.hdr==k[3])]
            for (trait,metric),gg in tt.groupby(["trait","metric"]):
                z=s[["target_component",a]].merge(gg[["target_component","whole_delta","exterior_minus_core"]],on="target_component",validate="one_to_one")
                for b in ("whole_delta","exterior_minus_core"):
                    q=z[[a,b]].dropna();r=spearmanr(q[a],q[b]).statistic if len(q)>=3 and q[a].nunique()>1 and q[b].nunique()>1 else np.nan
                    out["rank"].append(dict(zip(["species","distance_km","weight","hdr"],k),n=len(q),predictor=a,outcome=trait+"_"+metric+"_"+b,rho=r))
    sizes={}
    for k,rows in out.items():
        df=pd.DataFrame(rows);assert not set(df)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        df.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(df)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,
        rows=sizes,PR275_SHA256=SHA275,FirstRecords_SHA256=SHAH,source_free_tests="PASS",
        max_replay_error=max(q["max_error"] for q in out["replay"]),historical_age_assignment=False,
        geographic_distance_is_not_route=True,novelty_is_native_density_exterior_not_historical_novelty=True),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
