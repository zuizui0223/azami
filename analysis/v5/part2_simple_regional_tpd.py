"""Simple regional atlas: observed trait distributions and ecological distances.
One common contemporary native reference; no rarity, transfer or boundary fit."""
import hashlib,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import wasserstein_distance,spearmanr
from analysis.v5 import part2_biotic_distribution_response as D
from analysis.v5 import part2_flowering_domain_transfer as FD
from analysis.v5 import part2_matched_biogeographic_boundary as M
T,C,R,F,A,N,ECO,B=D.T,D.C,D.R,D.F,D.A,D.N,D.ECO,D.B
OUT=A.ROOT/"part2_simple_regional_tpd"
SEED=20261210
NQ=2048
H=.5
TRAITS=("chroma","angle","outline")
MIN_RECORDS=20
MIN_OBSERVERS=10
MODES=(("all","cell_observer"),("all","record"),("bee_known","cell_observer"))
DISTANCES=("annual_W1","flowering_W1","nearest_native_km","biome_TV",
           "bee_taxonomic_simpson","bee_phylogenetic_simpson")

def stable_seed(*args):
    return int.from_bytes(hashlib.sha256(":".join(map(str,(SEED,*args))).encode()).digest()[:8],"little")

def weights(f,mode):
    if mode=="record":return np.ones(len(f))/len(f)
    return D.weights(C.cellids(f),f.user_id.astype(str).to_numpy(),True)

def proposal(y,w,seed):
    rng=np.random.default_rng(seed)
    return y[rng.choice(len(y),size=NQ,replace=True,p=w)]+rng.normal(0,H,(NQ,3))

def density(q,y,w):
    assert abs(FD.H-H)<1e-12
    return FD.weighted_density(q,y,w)

def tpd_stats(p,q):
    # Each concatenated half contains equal samples from the two KDEs.
    den=p+q
    assert np.isfinite(den).all() and (den>0).all()
    a=2*p/den;b=2*q/den
    ov=np.minimum(a,b);tv=np.abs(a-b)/2
    np.testing.assert_allclose(ov+tv,1,atol=1e-12)
    def ess(v):return float(v.sum()**2/(v@v)) if v@v>0 else 0.
    return dict(TPD_overlap=float(ov.mean()),TPD_TV=float(tv.mean()),
                mass_native=float(a.mean()),mass_introduced=float(b.mean()),
                min_integration_ESS=min(ess(a),ess(b)))

def overlap(y,z,w,v,ref,seed):
    qn,pn=ref
    qi=proposal(z,v,seed)
    pp=np.r_[pn,density(qi,y,w)]
    qq=np.r_[density(qn,z,v),density(qi,z,v)]
    a=tpd_stats(pp,qq)
    h=NQ//2
    i=np.r_[0:h,NQ:NQ+h];j=np.r_[h:NQ,NQ+h:2*NQ]
    a["TPD_TV_half1"]=tpd_stats(pp[i],qq[i])["TPD_TV"]
    a["TPD_TV_half2"]=tpd_stats(pp[j],qq[j])["TPD_TV"]
    np.testing.assert_allclose(a["TPD_TV"],(a["TPD_TV_half1"]+a["TPD_TV_half2"])/2,atol=1e-12)
    return a

def moments(y,w,cut):
    mu=w@y;cov=(y-mu).T@(w[:,None]*(y-mu))
    sd=np.sqrt(np.maximum(np.diag(cov),0))
    a={}
    for k,t in enumerate(TRAITS):
        a["mean_"+t]=float(mu[k]);a["sd_"+t]=float(sd[k])
        a["low_"+t]=float(w@(y[:,k]<cut[0,k]))
        a["high_"+t]=float(w@(y[:,k]>cut[1,k]))
    for i,j in ((0,1),(0,2),(1,2)):
        a["corr_"+TRAITS[i]+"_"+TRAITS[j]]=float(cov[i,j]/(sd[i]*sd[j])) if sd[i]*sd[j]>0 else np.nan
    return a

def climate_w1(x,t,w,v):
    return float(np.mean([wasserstein_distance(x[:,k],t[:,k],u_weights=w,v_weights=v)
                          for k in range(x.shape[1])]))

def category_probs(v,w):
    ok=v!=ECO.MISSING
    mass=float(w[ok].sum())
    if mass<=0:return {},mass
    ids,iv=np.unique(v[ok],return_inverse=True)
    return dict(zip(ids,np.bincount(iv,weights=w[ok])/mass)),mass

def category_tv(a,b):
    if not a or not b:return np.nan
    return 1-sum(min(v,b.get(k,0)) for k,v in a.items())

def splitmeans(f,phi,mode):
    u=f.user_id.astype(str).to_numpy()
    fold=np.array([M.fold(x) for x in u])
    ns=[len(np.unique(u[fold==h])) for h in (0,1)]
    if min(ns)<M.MIN_HALF_OBSERVERS:return None,ns
    return np.stack([weights(f.loc[fold==h],mode)@phi[fold==h] for h in (0,1)]),ns

def groups(si):
    north=si.latitude.to_numpy()>=0;par=si.tdwg1.astype(int).astype(str).to_numpy()
    code=si.tdwg_level3_code.astype(str).to_numpy()
    yield "all","all","all",np.ones(len(si),bool)
    for name,mask in (("north",north),("south",~north)):
        yield "hemisphere",name,"all",mask
    for k in sorted(set(par)):
        yield "TDWG1",k,k,par==k
    for k in sorted(set(code)):
        mask=code==k;parents=set(par[mask])
        assert len(parents)==1,("region parent ambiguity",k)
        yield "TDWG3",k,next(iter(parents)),mask

def profile(sp,sn,si,x,t,s,u,y,z,a,b,e0,e1,dist,out):
    # Same full-native trait scales and cutpoints for all summaries.
    cut=np.quantile(y,[.2,.8],axis=0)
    yn=D.phi(y);yi=D.phi(z)
    for support,mode in MODES:
        ni=np.ones(len(sn),bool) if support=="all" else a>=0
        ti=np.ones(len(si),bool) if support=="all" else b>=0
        n=sn.loc[ni];p=y[ni];w=weights(n,mode)
        rn=proposal(p,w,stable_seed(sp,support,mode,"native"))
        ref=(rn,density(rn,p,w))
        m0=moments(p,w,cut)
        sm0,ns0=splitmeans(n,yn[ni],mode)
        ctx0=[category_probs(e0[ni,k],w) for k in range(3)]
        tree=cKDTree(R.unit(n.latitude,n.longitude))
        near=R.km(tree.query(R.unit(si.latitude,si.longitude),k=1)[0])
        if support=="bee_known":
            tax,_,phy,_,_,_=dist
            hb=np.bincount(a[ni],weights=w,minlength=len(tax))
            nb_tax=float(hb@tax@hb);nb_phy=float(hb@phy@hb)
        for scale,region,parent,mask in groups(si):
            ix=mask&ti
            f=si.loc[ix]
            count=len(f);obs=f.user_id.nunique()
            meta=dict(species=sp,support=support,weight=mode,scale=scale,region=region,
                      parent_TDWG1=parent,records=count,observers=int(obs),
                      cells=len(np.unique(C.cellids(f))) if count else 0,
                      blocks=len(np.unique(R.block(f))) if count else 0,
                      native_records=len(n),all_region_records=int(mask.sum()),
                      bee_known_records=int((mask&(b>=0)).sum()))
            good=count>=MIN_RECORDS and obs>=MIN_OBSERVERS
            out["support"].append(dict(**meta,status="descriptive" if good else "insufficient_records_or_observers"))
            if not good:continue
            v=weights(f,mode);q=z[ix]
            stats=overlap(p,q,w,v,ref,stable_seed(sp,support,mode,scale,region))
            row=dict(**meta,**stats,annual_W1=climate_w1(x[ni],t[ix],w,v),
                     flowering_W1=climate_w1(s[ni],u[ix],w,v),
                     nearest_native_km=float(v@near[ix]))
            for j,name in enumerate(("ecoregion","biome","realm")):
                c,mass=category_probs(e1[ix,j],v);c0,mass0=ctx0[j]
                row[name+"_TV"]=category_tv(c0,c)
                row[name+"_native_known_mass"]=mass0
                row[name+"_recipient_known_mass"]=mass
            if support=="bee_known":
                hi=np.bincount(b[ix],weights=v,minlength=len(tax))
                row.update(bee_taxonomic_simpson=float(hb@tax@hi),
                           bee_phylogenetic_simpson=float(hb@phy@hi),
                           native_within_taxonomic_simpson=nb_tax,
                           native_within_phylogenetic_simpson=nb_phy,
                           native_bee_hexes=int((hb>0).sum()),recipient_bee_hexes=int((hi>0).sum()))
            else:row.update(bee_taxonomic_simpson=np.nan,bee_phylogenetic_simpson=np.nan)
            m1=moments(q,v,cut)
            for k in m0:
                row["native_"+k]=m0[k];row["introduced_"+k]=m1[k]
                row["delta_"+k]=m1[k]-m0[k]
            sm1,ns1=splitmeans(f,yi[ix],mode)
            row.update(native_observers_half0=ns0[0],native_observers_half1=ns0[1],
                       recipient_observers_half0=ns1[0],recipient_observers_half1=ns1[1],
                       observer_split_crossproduct=np.nan)
            if sm0 is not None and sm1 is not None:
                dd=sm1-sm0
                row["observer_split_crossproduct"]=float(dd[0]@dd[1])
            out["regional"].append(row)
        print(sp,support,mode,"regional summaries",sum(1 for r in out["regional"] if r["species"]==sp and r["support"]==support and r["weight"]==mode),flush=True)

def correlations(rows):
    d=pd.DataFrame(rows);out=[]
    q=d.loc[d.scale=="TDWG3"]
    def rho(a,b):
        if len(a)<3 or len(np.unique(a))<2 or len(np.unique(b))<2:return np.nan
        return float(spearmanr(a,b).statistic)
    for (sp,support,weight),f in q.groupby(["species","support","weight"],sort=True):
        for metric in DISTANCES:
            if metric.startswith("bee_") and support!="bee_known":continue
            v=f.dropna(subset=[metric,"TPD_TV"])
            c=v.parent_TDWG1.unique()
            est=rho(v[metric],v.TPD_TV)
            loo=[]
            for k in c:
                z=v[v.parent_TDWG1!=k]
                if len(z)>=8 and z.parent_TDWG1.nunique()>=3:
                    e=rho(z[metric],z.TPD_TV)
                    if np.isfinite(e):loo.append(e)
            out.append(dict(species=sp,support=support,weight=weight,metric=metric,
                regions=len(v),continents=len(c),spearman_rho=est,
                leave_continent_min=min(loo) if loo else np.nan,
                leave_continent_max=max(loo) if loo else np.nan,
                leave_continent_valid=len(loo),interpretation="descriptive, not a causal or independence test"))
    return out

def self_test():
    # Identical density gives exactly full overlap and zero TV.
    p=np.ones(2*NQ)
    a=tpd_stats(p,p);assert a["TPD_overlap"]==1 and a["TPD_TV"]==0
    np.testing.assert_allclose(category_tv({"a":.7,"b":.3},{"a":.4,"c":.6}),.6)
    np.testing.assert_allclose(climate_w1(np.array([[0.],[1.]]),np.array([[1.],[2.]]),np.ones(2)/2,np.ones(2)/2),1)
    rng=np.random.default_rng(3);y=rng.normal(size=(25,3));w=np.ones(len(y))/len(y)
    q=proposal(y,w,SEED);ref=(q,density(q,y,w))
    a=overlap(y,y,w,w,ref,SEED+1);assert abs(a["TPD_TV"])<1e-12
    print("PASS TPD identity, same-reference overlap, category and climate distances",flush=True)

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
    items=[];sites=set()
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids)
        frame=pd.concat((sn,si),ignore_index=True);n=len(sn)
        ab,_=B.exposure(frame);assert np.isfinite(ab).all()
        mu,sd=B.scale_exposure(ab[:n],C.cellweights(sn));ab=(ab-mu)/sd
        y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        a,b=T.assign(grid,sn),T.assign(grid,si);sites.update(a);sites.update(b)
        eco,rc=ECO.assign(frame,C.ECO_ROOT);assert rc["status"]=="SOURCE_GATE_PASSED"
        items.append((sp,sn,si,x,t,ab[:n],ab[n:],y,z,a,b,eco[:n],eco[n:]))
    assert sum(len(k[1])+len(k[2]) for k in items)==161089
    dist,row=T.distances(pr,tree,shared,sorted(sites-{""}))
    out={k:[] for k in ("support","regional")}
    for sp,sn,si,x,t,s,u,y,z,a,b,e0,e1 in items:
        h0=np.array([row.get(k,-1) for k in a]);h1=np.array([row.get(k,-1) for k in b])
        profile(sp,sn,si,x,t,s,u,y,z,h0,h1,e0,e1,dist,out)
        for k,rows in out.items():
            q=pd.DataFrame(rows)
            assert not set(q)&{"obs_id","user_id","latitude","longitude","siteid","hex","cell"}
            q.to_csv(OUT/(k+".csv"),index=False)
    q=pd.DataFrame(correlations(out["regional"]));q.to_csv(OUT/"descriptive_correlations.csv",index=False)
    T.receipt("receipt",dict(status="COMPLETE",cohort=161089,native_reference="whole observed native range",
        bandwidth=H,samples_per_mixture_arm=NQ,seed=SEED,min_records=MIN_RECORDS,min_observers=MIN_OBSERVERS,
        no_rarity=True,no_prediction_fit=True,no_boundary_match=True,aggregate_only=True,
        no_causal_claim=True,numerical_diagnostics_not_sampling_CI=True))
    d=pd.DataFrame(out["regional"])
    print(d.query("scale in ['all','hemisphere','TDWG1'] and support == 'all' and weight == 'cell_observer'")[["species","scale","region","records","TPD_TV","delta_mean_chroma","delta_mean_angle","delta_mean_outline","annual_W1","flowering_W1","nearest_native_km"]].to_string(index=False),flush=True)
    print(q.to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--source-only" in sys.argv:
        OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT;T.source()
    else:main()
