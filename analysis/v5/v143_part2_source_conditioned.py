"""Candidate-source phenotype geometry and climate transport on original observations.
Source labels are geographic scenarios, NOT inferred ancestry. Aggregate output only.
"""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import v143_part2_geographic_standardized as geo
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_regional_same_cohort as reg
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_raw_full_redistribution as red
from analysis.v5 import v143_part2_controlled_aggregation as ag
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_source_conditioned"
SEED=20261208
PRIMARY=("native_all","west_europe","east_europe","west_east_equal")
BRIDGE="north_america_bridgehead"
SCENARIOS=PRIMARY+("europe_pooled",BRIDGE)
DEFS=("raw_core95","geographic_core95")
METRICS=tuple(t+"_z" for t in raw.TRAITS)+("low_chroma","middle_chroma","high_chroma")
GRAIN="degree1"
GEOCNT={"Cirsium arvense":359,"Cirsium vulgare":7843}
MREF=3000
MTGT=1000

def destinations(si,sp):
    a=raw.region(si).astype("U40")
    if sp=="Cirsium vulgare":
        j=si.latitude.between(24,46).to_numpy()&si.longitude.between(122,146).to_numpy()
        a[j]="japan_window"
    return a

def mask_groups(si,d):
    out={("destination",k):d==k for k in sorted(set(d))}
    # Include requested southern windows and Japan even if no eligible records.
    for k in ("australia_window","new_zealand_window","south_america_south","africa_south"):
        out.setdefault(("destination",k),d==k)
    if "japan_window" in d:out.setdefault(("destination","japan_window"),d=="japan_window")
    out[("pooled","all")]=np.ones(len(si),bool)
    out[("hemisphere","south")]=si.latitude.to_numpy()<0
    out[("hemisphere","north")]=si.latitude.to_numpy()>=0
    return out

def allowed(sp,name,kind,dest):
    if name!=BRIDGE:return True
    if kind!="destination":return False
    return (sp=="Cirsium arvense" and dest in ("australia_window","new_zealand_window")) or (sp=="Cirsium vulgare" and dest=="japan_window")

def mass(f,idx):
    w=np.zeros(len(f),float)
    if len(idx):
        w[idx]=geo.cell_weights(f.iloc[idx],GRAIN)
        assert np.isclose(w.sum(),1)
    return w

def sizes(f,idx):
    if len(idx)==0:return (0,0,0)
    q=f.iloc[idx]
    return (len(q),len(np.unique(ag.cell_ids(q,GRAIN))),len(np.unique(raw.block(q))))

def sources(sp,sn,si,f,d):
    N=len(sn)
    lat=sn.latitude.to_numpy();lon=sn.longitude.to_numpy()
    european=(lat>=35)&(lat<=65)
    w=np.flatnonzero(european&(lon>=-12)&(lon<15))
    e=np.flatnonzero(european&(lon>=15)&(lon<45))
    na=np.flatnonzero(np.isin(d,["north_america_prairie_proxy","north_america_other"]))+N
    idx={"native_all":np.arange(N),"west_europe":w,"east_europe":e,
         "west_east_equal":np.r_[w,e],"europe_pooled":np.r_[w,e],BRIDGE:na}
    out={}
    for k,i in idx.items():
        nr,nc,nb=sizes(f,i)
        valid=nr>=20 and nc>=3
        if k=="west_east_equal":
            valid=valid and all(sizes(f,j)[0]>=20 and sizes(f,j)[1]>=3 for j in (w,e))
            p=(mass(f,w)+mass(f,e))/2 if valid else np.zeros(len(f))
        else:p=mass(f,i) if valid else np.zeros(len(f))
        out[k]=dict(idx=i,weight=p,records=nr,cells=nc,blocks=nb,supported=valid)
    return out

def profiles(z,raw_values,q20,q80):
    low=raw_values[:,0]<q20;high=raw_values[:,0]>=q80
    return np.column_stack([z,low,~(low|high),high]).astype(float)

def weighted_median(a,w):
    j=np.argsort(a,kind="stable");c=np.cumsum(w[j])
    return float(a[j[min(np.searchsorted(c,c[-1]/2),len(j)-1)]])

def add_metrics(row,prefix,values):
    row.update({prefix+"_"+k:float(v) for k,v in zip(METRICS,values)})

def geometry(sp,f,sources0,groups,lab,coords,out,seed):
    N=len(f)-len(lab)
    entries=[]
    for k,s in sources0.items():
        if s["supported"]:entries.append((("source",k),s["weight"],MREF))
    targets={}
    for (kind,g),mask in groups.items():
        for cl in (0,1):
            ii=np.flatnonzero(mask&(lab==cl))+N
            nr,nc,nb=sizes(f,ii)
            key=(kind,g,cl);targets[key]=dict(idx=ii,records=nr,cells=nc,blocks=nb,supported=nr>=20 and nc>=3)
            if targets[key]["supported"]:entries.append((("target",key),mass(f,ii),MTGT))
    W=np.column_stack([x[1] for x in entries]);counts=np.array([x[2] for x in entries])
    np.testing.assert_allclose(W.sum(0),1,atol=1e-10)
    names={x[0]:j for j,x in enumerate(entries)}
    rng=np.random.default_rng(seed)
    # Same sampling indices for climate and trait spaces, with independent Gaussian noise.
    ix=np.concatenate([rng.choice(len(f),x[2],p=x[1]) for x in entries])
    for space,X in coords.items():
        Q=X[ix]+rng.normal(0,full.H,(len(ix),X.shape[1]))
        # Exact algebraic collapse of duplicate vectors only; all record weights retained.
        U,inv=np.unique(X,axis=0,return_inverse=True)
        ww=np.column_stack([np.bincount(inv,weights=W[:,j],minlength=len(U)) for j in range(W.shape[1])])
        D,_=full.kernel_blocks(Q,U,ww,np.zeros(len(U),int),np.array([0]))
        D=D[:,0,:];p=D@counts/len(Q)
        assert (p>0).all()
        for key,target in targets.items():
            kind,g,cl=key
            for name,s in sources0.items():
                if not allowed(sp,name,kind,g):continue
                row=dict(species=sp,space=space,group_type=kind,group=g,novel=cl,source=name,
                    source_records=s["records"],source_cells=s["cells"],source_blocks=s["blocks"],
                    target_records=target["records"],target_cells=target["cells"],target_blocks=target["blocks"],
                    proposal_points=len(Q))
                if not s["supported"] or not target["supported"]:
                    out["geometry"].append(dict(**row,status="insufficient_records_or_cells"));continue
                assert not np.intersect1d(s["idx"],target["idx"]).size
                a=D[:,names[("source",name)]];b=D[:,names[("target",key)]]
                v=full.geom_stats(a,b,p)
                status="low_mc_ess" if min(v["native_volume_ess"],v["comparison_volume_ess"])<100 else ("sparse_spatial" if min(s["blocks"],target["blocks"])<3 else "descriptive")
                out["geometry"].append(dict(**row,status=status,**v,source_share=v["intersection"]/v["native_volume"]))
                for h in (0,1):
                    j=np.arange(h,len(Q),2);z=full.geom_stats(a[j],b[j],p[j])
                    out["halves"].append(dict(**row,half=h+1,shared_fraction=z["shared_fraction"],
                                              native_mass=z["native_mass"],comparison_mass=z["comparison_mass"]))
        print(sp,space,"source-conditioned geometry complete",flush=True)

def transport(f,s,clim,P,target):
    N=len(target);ans=np.full((N,len(METRICS)),np.nan);support=np.zeros(N,bool)
    gd=np.full(N,np.nan);cd=np.full(N,np.nan)
    if not s["supported"]:return dict(pred=ans,ok=support,geo=gd,clim=cd)
    ids=s["idx"];src=f.iloc[ids];x=clim[ids];w=s["weight"][ids];y=P[ids]
    cells=ag.cell_ids(src,GRAIN)
    tree=cKDTree(x);tar=clim[target]
    cd=tree.query(tar,k=1,workers=1)[0]
    u=raw.unit(src.latitude,src.longitude);v=raw.unit(f.iloc[target].latitude,f.iloc[target].longitude)
    gd=raw.km(cKDTree(u).query(v,k=1,workers=1)[0])
    radius=r.CALIPER*np.sqrt(clim.shape[1])
    for j in range(0,N,128):
        neighbours=tree.query_ball_point(tar[j:j+128],radius+1e-10,workers=1)
        for k,nb in enumerate(neighbours):
            i=j+k
            if len(nb)<20:continue
            ix=np.array(nb,dtype=int)
            ix=ix[np.max(abs(x[ix]-tar[i]),axis=1)<=r.MAX_AXIS+1e-10]
            if len(ix)<20 or len(np.unique(cells[ix]))<3:continue
            ans[i]=np.average(y[ix],weights=w[ix],axis=0);support[i]=True
    np.testing.assert_allclose(ans[support,3:].sum(1),1,atol=1e-10)
    return dict(pred=ans,ok=support,geo=gd,clim=cd)

def local_support(si,lab,d):
    v=raw.unit(si.latitude,si.longitude);keep=np.zeros(len(si),bool)
    for k in np.unique(d):
        for c in (0,1):
            a=np.flatnonzero((d==k)&(lab==c));b=np.flatnonzero((d==k)&(lab==1-c))
            if len(a) and len(b):
                dd,_=cKDTree(v[b]).query(v[a],k=1)
                keep[a]=dd<=raw.chord(raw.LOCAL)+1e-12
    return keep

def local_weights(fr,g,lab):
    w=np.zeros(len(fr))
    cell=ag.cell_ids(fr,GRAIN)
    for k in np.unique(g):
        for c in (0,1):
            ix=(g==k)&(lab==c)
            assert ix.any()
            _,inv,cnt=np.unique(cell[ix],return_inverse=True,return_counts=True)
            w[ix]=1/(len(cnt)*cnt[inv])
            assert np.isclose(w[ix].sum(),1)
    return w

def support_profiles(sp,definition,si,lab,groups,T,P,out):
    for (kind,g),mask in groups.items():
        for cl in (0,1):
            take=mask&(lab==cl)
            for name,s in T.items():
                if not allowed(sp,name,kind,g):continue
                ix=take&s["ok"]
                total=int(take.sum());num=int(ix.sum())
                row=dict(species=sp,definition=definition,group_type=kind,group=g,source=name,novel=cl,
                    records=total,supported_records=num,support_fraction=num/total if total else np.nan,
                    supported_blocks=len(np.unique(raw.block(si)[ix])))
                if num>=5:
                    w=geo.cell_weights(si.loc[ix],GRAIN)
                    add_metrics(row,"observed",np.average(P[ix],weights=w,axis=0))
                    add_metrics(row,"expected",np.average(s["pred"][ix],weights=w,axis=0))
                    row.update(geo_median_km=weighted_median(s["geo"][ix],w),climate_median=weighted_median(s["clim"][ix],w))
                out["support_profiles"].append(row)

def local_compare(sp,definition,si,lab,d,groups,T,P,out):
    blocks=raw.block(si);g=np.array([f"{a}:{b}" for a,b in zip(d,blocks)])
    initial=red.both_classes(g,lab,local_support(si,lab,d)&(lab>=0))
    families={"primary_common":PRIMARY,"bridgehead_common":("native_all","europe_pooled",BRIDGE)}
    for (kind,name),mask in groups.items():
        for family,refs in families.items():
            if family=="bridgehead_common" and not allowed(sp,BRIDGE,kind,name):continue
            base=red.both_classes(g,lab,initial&mask)
            keep=red.both_classes(g,lab,base&np.logical_and.reduce([T[k]["ok"] for k in refs]))
            nc=np.bincount(lab[keep],minlength=2);orig=np.bincount(lab[base],minlength=2)
            nb=len(np.unique(blocks[keep]));ns=len(np.unique(g[keep]))
            ok=min(nc)>=20 and ns>=1
            status=("sparse_spatial" if nb<3 else "descriptive") if ok else "insufficient_common_support"
            row=dict(species=sp,definition=definition,group_type=kind,group=name,family=family,
                original_analogous=int(orig[0]),original_novel=int(orig[1]),analogous=int(nc[0]),novel=int(nc[1]),
                blocks=nb,strata=ns,status=status)
            out["local_support"].append(row)
            if not ok:continue
            fr=si.loc[keep];ll=lab[keep];gg=g[keep];w=local_weights(fr,gg,ll)
            actual=P[keep];obs=[np.average(actual[ll==c],weights=w[ll==c],axis=0) for c in (0,1)]
            for ref in refs:
                pred=T[ref]["pred"][keep]
                ex=[np.average(pred[ll==c],weights=w[ll==c],axis=0) for c in (0,1)]
                z=dict(**row,source=ref)
                for c,l in ((0,"analogous"),(1,"novel")):
                    add_metrics(z,l+"_observed",obs[c]);add_metrics(z,l+"_expected",ex[c])
                add_metrics(z,"observed_delta",obs[1]-obs[0])
                add_metrics(z,"expected_delta",ex[1]-ex[0])
                add_metrics(z,"residual_delta",(obs[1]-obs[0])-(ex[1]-ex[0]))
                out["local_transport"].append(z)

def distance(sp,si,d,T,P,out):
    base=np.logical_and.reduce([T[k]["ok"] for k in PRIMARY]);blocks=raw.block(si)
    for scope,mask in (("all",np.ones(len(si),bool)),("south",si.latitude.to_numpy()<0)):
        keep=np.zeros(len(si),bool)
        for g in np.unique(d[mask]):
            ix=base&mask&(d==g)
            if ix.sum()>=20 and len(np.unique(blocks[ix]))>=2:keep|=ix
        N=int(keep.sum());nb=len(np.unique(blocks[keep]));ng=len(np.unique(d[keep]))
        fr=si.loc[keep];nu=fr.user_id.nunique()
        out["distance_support"].append(dict(species=sp,scope=scope,all_records=int(mask.sum()),
            source_common_records=int((mask&base).sum()),model_records=N,blocks=nb,destinations=ng,observers=nu))
        for name in PRIMARY:
            s=T[name];delta=P[keep,:3]-s["pred"][keep,:3]
            yy=np.column_stack([delta,np.sqrt(np.mean(delta**2,axis=1))])
            xx=np.column_stack([np.log1p(s["geo"][keep]),s["clim"][keep]])
            for j,ep in enumerate((*raw.TRAITS,"joint_rms")):
                z=None
                if N>=60 and ng>=2:
                    try:
                        z=raw.fit(xx,yy[:,j],d[keep],blocks[keep],fr.user_id.to_numpy(),geo.cell_weights(fr,GRAIN))
                    except (ValueError,np.linalg.LinAlgError):pass
                for i,term in enumerate(("log_geographic_distance","climate_distance")):
                    rr=dict(species=sp,scope=scope,source=name,endpoint=ep,term=term,records=N,blocks=nb,
                        destinations=ng,status="descriptive" if z is not None else "insufficient_support_or_rank")
                    if z is not None:
                        rr.update(beta=z[0][i],predictor_scale=z[5][i],condition=z[6])
                        if np.isfinite(z[3][i]) and nb>=10 and nu>=10:
                            rr.update(lo=z[3][i],hi=z[4][i],status="conditional_interval")
                    out["distance"].append(rr)

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(r.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in r.RANGES]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in r.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,full.OLD_D[sp],atol=1e-5)
    nat,inv=full.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[raw.eligible(f.loc[f.range_state==k]) for k in r.RANGES]
    assert (len(sn),len(si))==full.COUNTS[sp]
    lab=full.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==geo.EXPECTED[sp]
    bn=geo.pca_density(tr,edges,en,sn0,geo.cell_weights(sn0,GRAIN))
    bi=geo.pca_density(tr,edges,ei,si0,geo.cell_weights(si0,GRAIN))
    gl=full.labels(si,tr,edges,bn,bi,"core95")
    assert (gl==1).sum()==GEOCNT[sp]
    a,b=full.zscale(sn[list(r.AXES)].to_numpy(float),si[list(r.AXES)].to_numpy(float))
    pa,pb,expl=reg.pca3(a,b)
    ta,tb=full.zscale(sn[raw.cols()].to_numpy(float),si[raw.cols()].to_numpy(float))
    ff=pd.concat([sn,si],ignore_index=True);N=len(sn);I=len(si)
    zz=np.vstack([ta,tb]);clim=np.vstack([a,b]);raw_values=ff[raw.cols()].to_numpy(float)
    q20,q80=np.quantile(raw_values[:N,0],[.2,.8]);P=profiles(zz,raw_values,q20,q80)
    d=destinations(si,sp);groups=mask_groups(si,d);src=sources(sp,sn,si,ff,d)
    out["cohort"].append(dict(species=sp,native_records=N,introduced_records=I,
        raw_novel=int((lab==1).sum()),geographic_novel=int((gl==1).sum()),climate3_explained=expl))
    for name,s in src.items():
        row=dict(species=sp,source=name,records=s["records"],cells=s["cells"],blocks=s["blocks"],supported=s["supported"])
        if s["supported"]:add_metrics(row,"source",s["weight"]@P)
        out["source_profiles"].append(row)
    geometry(sp,ff,src,groups,lab,{"climate3":np.vstack([pa,pb]),"trait3":zz},out,SEED+100*index)
    target=np.arange(N,N+I)
    T={}
    for name,s in src.items():
        T[name]=transport(ff,s,clim,P,target)
        print(sp,name,"climate transport complete",flush=True)
    for definition,ll in zip(DEFS,(lab,gl)):
        support_profiles(sp,definition,si,ll,groups,T,P[N:],out)
        local_compare(sp,definition,si,ll,d,groups,T,P[N:],out)
    distance(sp,si,d,T,P[N:],out)

def summarize(out):
    d=pd.DataFrame(out["geometry"])
    keys=["species","group_type","group","novel","source"]
    for key,g in d.groupby(keys):
        z=g.set_index("space");assert set(z.index)=={"climate3","trait3"}
        row=dict(zip(keys,key));assert g.target_records.nunique()==1
        row.update(target_records=int(g.target_records.iloc[0]),target_blocks=int(g.target_blocks.iloc[0]),
            climate_status=z.loc["climate3","status"],trait_status=z.loc["trait3","status"])
        if set(z.status).issubset({"descriptive","sparse_spatial"}):
            row.update(climate_share=z.loc["climate3","shared_fraction"],trait_share=z.loc["trait3","shared_fraction"],
                trait_minus_climate=z.loc["trait3","shared_fraction"]-z.loc["climate3","shared_fraction"])
        out["contrasts"].append(row)

def self_test():
    rng=np.random.default_rng(7);N=80
    sn=pd.DataFrame(dict(latitude=np.repeat([40.2,41.2,42.2,43.2],20),
        longitude=np.repeat([0.2,2.2,20.2,22.2],20),user_id=np.arange(N).astype(str)))
    si=pd.DataFrame(dict(latitude=np.repeat([-32.2,-33.2,-34.2,-35.2],20),
        longitude=np.repeat([143.2,144.2,145.2,146.2],20),user_id=np.arange(N).astype(str)))
    f=pd.concat([sn,si],ignore_index=True)
    P=profiles(rng.normal(size=(160,3)),rng.normal(size=(160,3)),-.8,.8)
    d=destinations(si,"Cirsium arvense");src=sources("Cirsium arvense",sn,si,f,d)
    # Source windows each have only two occupied cells, so must be unsupported.
    assert src["native_all"]["supported"] and not src["west_europe"]["supported"]
    a=np.zeros((160,5))
    T=transport(f,src["native_all"],a,P,np.arange(80,160))
    assert T["ok"].all();np.testing.assert_allclose(T["pred"],np.tile(src["native_all"]["weight"]@P,(80,1)))
    a[80:]=10
    T=transport(f,src["native_all"],a,P,np.arange(80,160))
    assert not T["ok"].any()
    ll=np.tile([0,1],40);g=np.repeat(["a","b"],40);w=local_weights(si,g,ll)
    assert np.isclose(w.sum(),4)
    print("source masks, exact climate transport, no extrapolation, and local geographic weights passed")

def main():
    if "--self-test" in sys.argv:self_test();return
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("cohort","source_profiles","geometry","halves","contrasts","support_profiles",
                        "local_support","local_transport","distance_support","distance")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    summarize(out)
    for k,rows in out.items():
        if rows:pd.DataFrame(rows).to_csv(OUT/(k+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,
        source_labels="geographic scenarios, not ancestry",weight="equal occupied-cell mass",
        primary_sources=PRIMARY,caliper=r.CALIPER,max_axis=r.MAX_AXIS,local_radius_km=raw.LOCAL,
        new_p_values=0,definitions=DEFS),indent=2)+"\n")
if __name__=="__main__":main()
