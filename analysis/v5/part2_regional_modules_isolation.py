"""Part I-compatible marginal trait overlaps and observed spatial isolation.
Companion to simple regional TPD atlas: no duplicate joint fit, no new models.
All regional keys/support/weights and proposal draws match the existing atlas.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from analysis.v5 import part2_simple_regional_tpd as S
T,C,R,F,A,N,D=S.T,S.C,S.R,S.F,S.A,S.N,S.D
OUT=A.ROOT/"part2_regional_modules_isolation"
SUBSETS=((0,),(1,),(2,),(0,1),(0,2),(1,2))
LABELS=tuple("+".join(S.TRAITS[i] for i in j) for j in SUBSETS)
VAR_LABELS=("chroma","angle","outline","joint")
H=S.H
K=1/(H*np.sqrt(2*np.pi))

def keys(frame):
    lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
    i=np.minimum(np.floor(lat+90),179).astype(int)
    j=np.floor((lon+180)%360).astype(int)
    assert ((0<=i)&(i<180)&(0<=j)&(j<360)).all()
    return i*360+j

def isolation(wild,frame):
    # The all-wild roster precedes trait-completeness selection. One spatial
    # cell is one occupied unit, not a photo count or number of founders.
    k=np.unique(keys(wild));assert len(k)>=6
    lat=k//360-89.5;lon=k%360-179.5
    xyz=R.unit(lat,lon);d,nn=cKDTree(xyz).query(xyz,k=6)
    np.testing.assert_allclose(d[:,0],0,atol=1e-12)
    ix=np.searchsorted(k,keys(frame))
    assert (ix<len(k)).all() and np.array_equal(k[ix],keys(frame))
    return R.km(d[ix,1]),R.km(d[ix,5]),len(k)

def bank(q,y,w):
    # Six projected densities of the same 3D isotropic KDE. All observations
    # are kernel centers. Reuse the 3 separable Gaussian factors per chunk.
    out=np.empty((len(q),len(SUBSETS)))
    step=max(8,min(128,600000//len(y)))
    for j in range(0,len(q),step):
        h=slice(j,j+step);p=q[h]
        z=[K*np.exp(-.5*((p[:,i,None]-y[None,:,i])/H)**2) for i in range(3)]
        out[h]=np.column_stack((z[0]@w,z[1]@w,z[2]@w,
                                 (z[0]*z[1])@w,(z[0]*z[2])@w,(z[1]*z[2])@w))
    return out

def subset_tv(p,q):
    rows=[]
    h=S.NQ//2
    i=np.r_[0:h,S.NQ:S.NQ+h];j=np.r_[h:S.NQ,S.NQ+h:2*S.NQ]
    for k,label in enumerate(LABELS):
        a=S.tpd_stats(p[:,k],q[:,k])
        a["TPD_TV_half1"]=S.tpd_stats(p[i,k],q[i,k])["TPD_TV"]
        a["TPD_TV_half2"]=S.tpd_stats(p[j,k],q[j,k])["TPD_TV"]
        np.testing.assert_allclose(a["TPD_TV"],(a["TPD_TV_half1"]+a["TPD_TV_half2"])/2,atol=1e-12)
        rows.append(dict(subset=label,dimensions=len(SUBSETS[k]),**a))
    return rows

def variance_components(y,w,cell):
    # Exact weighted variance identity, including singleton cells.
    mu=w@y
    total=w@((y-mu)**2)
    within=np.zeros(y.shape[1]);between=within.copy()
    for c in np.unique(cell):
        m=cell==c;mass=w[m].sum();ww=w[m]/mass
        cm=ww@y[m]
        within+=mass*(ww@((y[m]-cm)**2))
        between+=mass*(cm-mu)**2
    np.testing.assert_allclose(total,within+between,atol=1e-9)
    return [np.r_[a,a.sum()] for a in (total,within,between)]

def observer_dispersion(y,user):
    # Expected half squared difference of two uniformly sampled records
    # from two distinct equally weighted observers, rather than all photos.
    _,iv,cnt=np.unique(user,return_inverse=True,return_counts=True)
    n=len(cnt)
    if n<10:return None,n
    a=np.column_stack([np.bincount(iv,weights=y[:,i])/cnt for i in range(3)])
    b=np.column_stack([np.bincount(iv,weights=y[:,i]**2)/cnt for i in range(3)])
    # Recenter for numerical stability: the expression is translation invariant.
    m=a.mean(0)
    b=b-2*a*m+m*m;a=a-m
    d=b.mean(0)-((a.sum(0)**2)-(a*a).sum(0))/(n*(n-1))
    assert (d>=-1e-9).all()
    d=np.maximum(d,0)
    return np.r_[d,d.sum()],n

def safe_rho(x,y):
    x=np.asarray(x);y=np.asarray(y)
    ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<8 or np.unique(x[ok]).size<2 or np.unique(y[ok]).size<2:return np.nan
    return float(spearmanr(x[ok],y[ok]).statistic)

def cell_summary(sp,label,frame,y,near,fifth,out):
    c=keys(frame);users=frame.user_id.astype(str).to_numpy()
    lat=frame.latitude.to_numpy();td=frame.tdwg1.astype(int).astype(str).to_numpy()
    bl=R.block(frame);rows=[]
    for k in np.unique(c):
        q=c==k;d,n=observer_dispersion(y[q],users[q])
        if d is None:continue
        # Assign hemisphere at geometric cell center; TDWG1 needs unique
        # membership for a continental summary (global rows retain all).
        r=np.unique(td[q]);b=np.unique(bl[q]);assert len(b)==1
        rows.append(dict(hemisphere="north" if k//360>=90 else "south",
            region=r[0] if len(r)==1 else "ambiguous",block=b[0],
            n=int(q.sum()),observers=n,iso1=float(near[q][0]),iso5=float(fifth[q][0]),
            **dict(zip(VAR_LABELS,d))))
    df=pd.DataFrame(rows)
    if not len(df):return
    scopes=[("all",np.ones(len(df),bool)),
            ("north",df.hemisphere=="north"),("south",df.hemisphere=="south")]
    scopes += [("TDWG1_"+x,df.region==x) for x in sorted(set(df.region)) if x!="ambiguous"]
    for scope,q in scopes:
        f=df.loc[q]
        if not len(f):continue
        for m in VAR_LABELS:
            out["local_dispersion"].append(dict(species=sp,range=label,scope=scope,module=m,
                cells=len(f),blocks=f.block.nunique(),records=int(f.n.sum()),
                median_observers=float(f.observers.median()),
                mean_isolation_1st_km=float(f.iso1.mean()),mean_isolation_5th_km=float(f.iso5.mean()),
                mean_dispersion=float(f[m].mean()),median_dispersion=float(f[m].median()),
                rho_isolation_5th=safe_rho(f.iso5,f[m]),rho_isolation_1st=safe_rho(f.iso1,f[m]),
                rho_isolation_observer_count=safe_rho(f.iso5,f.observers),
                rho_dispersion_observer_count=safe_rho(f[m],f.observers),
                status="descriptive" if len(f)>=8 else "small_scope_no_correlation"))

def profile(sp,sn,si,y,z,a,b,wild,out):
    i1n,i5n,ncells=isolation(wild[wild.range_state=="native"],sn)
    i1i,i5i,icells=isolation(wild[wild.range_state=="introduced"],si)
    for label,f,v,aa,bb in (("native",sn,y,i1n,i5n),("introduced",si,z,i1i,i5i)):
        cell_summary(sp,label,f,v,aa,bb,out)
    for support,mode in S.MODES:
        ni=np.ones(len(sn),bool) if support=="all" else a>=0
        ti=np.ones(len(si),bool) if support=="all" else b>=0
        n=sn.loc[ni];p=y[ni];w=S.weights(n,mode)
        rn=S.proposal(p,w,S.stable_seed(sp,support,mode,"native"))
        pn=bank(rn,p,w)
        cv0=variance_components(p,w,keys(n))
        for scale,region,parent,mask in S.groups(si):
            ix=mask&ti;f=si.loc[ix]
            count=len(f);obs=f.user_id.nunique()
            meta=dict(species=sp,support=support,weight=mode,scale=scale,region=region,
                      parent_TDWG1=parent,records=count,observers=int(obs),
                      cells=len(np.unique(keys(f))),blocks=len(np.unique(R.block(f))),
                      native_records=len(n),all_region_records=int(mask.sum()),
                      bee_known_records=int((mask&(b>=0)).sum()))
            good=count>=S.MIN_RECORDS and obs>=S.MIN_OBSERVERS
            out["support"].append(dict(**meta,status="descriptive" if good else "insufficient_records_or_observers"))
            if not good:continue
            v=S.weights(f,mode);q=z[ix]
            ri=S.proposal(q,v,S.stable_seed(sp,support,mode,scale,region))
            pp=np.vstack((pn,bank(ri,p,w)))
            qq=bank(np.vstack((rn,ri)),q,v)
            for r in subset_tv(pp,qq):out["subsets"].append(dict(**meta,**r))
            cv1=variance_components(q,v,keys(f))
            for j,m in enumerate(VAR_LABELS):
                row=dict(**meta,module=m,
                    native_isolation_1st_km=float(w@i1n[ni]),native_isolation_5th_km=float(w@i5n[ni]),
                    introduced_isolation_1st_km=float(v@i1i[ix]),introduced_isolation_5th_km=float(v@i5i[ix]),
                    native_all_wild_cells=ncells,introduced_all_wild_cells=icells)
                for k,kind in enumerate(("total","within_cell","between_cell")):
                    n0=float(cv0[k][j]);i0=float(cv1[k][j])
                    row["native_"+kind]=n0;row["introduced_"+kind]=i0
                    row["ratio_"+kind]=i0/n0 if n0>1e-12 else np.nan
                row["native_within_fraction"]=row["native_within_cell"]/row["native_total"] if row["native_total"]>0 else np.nan
                row["introduced_within_fraction"]=row["introduced_within_cell"]/row["introduced_total"] if row["introduced_total"]>0 else np.nan
                out["variance_isolation"].append(row)
        print(sp,support,mode,"six marginals complete",flush=True)

def self_test():
    rng=np.random.default_rng(4)
    y=rng.normal(size=(30,3));w=rng.random(30);w/=w.sum();q=rng.normal(size=(14,3))
    pp=bank(q,y,w)
    for k,sub in enumerate(SUBSETS):
        ref=S.FD.weighted_density(q[:,sub],y[:,sub],w)
        np.testing.assert_allclose(pp[:,k],ref,rtol=1e-12,atol=1e-14)
    p=np.ones((2*S.NQ,len(SUBSETS)))
    assert all(v["TPD_TV"]==0 for v in subset_tv(p,p))
    a=variance_components(y,w,np.repeat(np.arange(5),6))
    np.testing.assert_allclose(a[0],a[1]+a[2])
    d,n=observer_dispersion(y,np.arange(len(y)))
    np.testing.assert_allclose(d[:3],y.var(0,ddof=1),atol=1e-12)
    f=pd.DataFrame(dict(latitude=np.arange(10,dtype=float),longitude=np.zeros(10)))
    a,b,c=isolation(f,f)
    assert c==10 and np.all(b>=a) and np.all(a>0)
    print("PASS projected density identity, variance partition, independent observer dispersion and isolation",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    grid,pr,tree,shared=T.source()
    assert len(shared)==3369 and len(grid)==2647
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("support","subsets","variance_isolation","local_dispersion")}
    total=0
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        # Atlas uses the same unambiguous published-grid support, only the
        # assignment status is needed here; no new bee distance calculation.
        a,b=T.assign(grid,sn),T.assign(grid,si)
        a=np.where(a!="",0,-1);b=np.where(b!="",0,-1)
        profile(sp,sn,si,y,z,a,b,f,out)
        for k,rows in out.items():
            q=pd.DataFrame(rows)
            assert not set(q)&{"obs_id","user_id","latitude","longitude","siteid","hex","cell"}
            q.to_csv(OUT/(k+".csv"),index=False)
    assert total==161089
    T.receipt("receipt",dict(status="COMPLETE",cohort=total,
        atlas_run=48447547976,modules=LABELS,bandwidth=H,samples_per_arm=S.NQ,
        common_projected_proposal=True,joint_from_separate_atlas=True,
        isolation="nearest/fifth other occupied 1 degree cell in same range, all wild occurrences",
        local_dispersion="half mean squared difference across distinct equally weighted observers >=10",
        no_new_models=True,no_causal_claim=True,aggregate_only=True))
    q=pd.DataFrame(out["local_dispersion"])
    if len(q):print(q.query("scope in ['all','south'] and module=='joint'").to_string(index=False),flush=True)
    q=pd.DataFrame(out["subsets"])
    if len(q):print(q.query("scale=='hemisphere' and support=='all' and weight=='cell_observer'")[["species","region","subset","TPD_overlap"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--source-only" in sys.argv:
        OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT;T.source()
    else:main()
