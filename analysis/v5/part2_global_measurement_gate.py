"""Global full-roster measurement gate, not biological flowering propensity."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_global_ecoregion_context as E
I,B,J,A,C,G,D,T,R,F,N=E.I,E.B,E.J,E.A,E.C,E.G,E.D,E.T,E.R,E.F,E.N
BASE,SHA,KEY,TOL=E.BASE,E.SHA,E.KEY,E.TOL
OUT=A.ROOT/"part2_global_measurement_gate"
ECO_SHA="be36d6209e443038d02e309f0447c6e7f2a62f5fe60c605ffe90d064952f2a60"
EPS=1e-12
BIO=I.BIO
STAGES=("all_wild","single_measured","single_annual","joint_S2")

def proportion(x,n):
    return x/n if n>EPS else np.nan

def lower_tv(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float)
    assert (a>=-EPS).all() and (b>=-EPS).all() and max(a.sum(),b.sum())<=1+TOL
    return max(0.,float(np.maximum(a,b).sum()-1))

def finite(a):
    return np.isfinite(a)

def labels_and_replay(g,sn,si,mode,prior,sp):
    # Fixed thresholds come only from the original complete native cohort.
    cols=R.cols();yy=g[cols].to_numpy(float)
    a=sn[cols].to_numpy(float);mu=a.mean(0);sd=a.std(0)
    assert np.all(sd>0) and len(cols)==3
    y=(yy-mu)/sd;cut=np.quantile((a-mu)/sd,[.2,.8],axis=0)
    labs=B.H.H.categories(np.where(finite(y),y,0.),cut)
    xx=g[list(J.AXES)].to_numpy(float);xn=sn[list(J.AXES)].to_numpy(float)
    x=(xx[:,BIO]-xn[:,BIO].mean())/xn[:,BIO].std()
    refw=G.weight(sn.user_id.astype(str).to_numpy(),mode)
    cutx=B.P.quantile((xn[:,BIO]-xn[:,BIO].mean())/xn[:,BIO].std(),refw)
    band=np.where(np.isfinite(xx).all(1),B.climate_labels(x,cutx),3)
    # Explicit replay using original conditional observer weights for S2 only.
    err=0.
    for bg in D.BACKGROUNDS:
        key=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all",
            background=bg,weight=mode,adjustment="raw")
        oldkey=tuple(key[k] for k in KEY+["adjustment"])
        np.testing.assert_allclose(cutx,prior["thresholds"].loc[oldkey,["q05","q50","q95"]].to_numpy(float),atol=TOL)
        for arm,f in (("reference",sn),("target",si)):
            ix=pd.Index(g.obs_id).get_indexer(f.obs_id);assert (ix>=0).all()
            w=G.weight(f.user_id.astype(str).to_numpy(),mode)
            for j,t in enumerate(B.TRAITS):
                for k,l in enumerate(B.LEVELS):
                    for c,cl in enumerate(B.CLIMATES):
                        v=float(w[(labs[ix,j]==k)&(band[ix]==c)].sum())
                        old=float(prior["strata"].loc[oldkey+(t,l,cl),arm+"_joint_mass"])
                        err=max(err,abs(v-old))
    assert err<TOL
    return y,labs,band,err

def summarize(meta,weights,users,groups,annual,y,labs,joint,out):
    # Weights are normalized once at all-wild stage, never rebalanced after selection.
    for arm,w,u,g,ac,yy,ll,jj in zip(("reference","target"),weights,users,groups,annual,y,labs,joint):
        for context,group in (("global",np.full(len(g),"ALL")),("biome_bio4",g)):
            for c in np.unique(group):
                keep=group==c
                mass=float(w[keep].sum())
                if mass<=EPS:continue
                for j,t in enumerate(B.TRAITS):
                    known=finite(yy[:,j])
                    masks=(keep,keep&known,keep&known&ac,keep&jj)
                    assert not np.any(jj&~(known&ac))
                    for stage,sel in zip(STAGES,masks):
                        m=float(w[sel].sum());n=int(sel.sum());nu=int(len(np.unique(u[sel&(w>0)])))
                        ks=dict(**meta,arm=arm,context=context,cell=c,trait=t,stage=stage)
                        out["stage_mass"].append(dict(**ks,records=n,observers=nu,mass=m,cell_all_mass=mass))
                        # At all-wild stage, only the observed single-trait labels count as known.
                        km=float(w[sel&known].sum())
                        for k,l in enumerate(B.LEVELS):
                            v=float(w[sel&known&(ll[:,j]==k)].sum())
                            out["stage_category"].append(dict(**ks,level=l,mass=m,known_mass=km,joint=v,
                                frequency_known=proportion(v,km),lower=proportion(v,m),upper=proportion(v+m-km,m)))
                    # Additionally bound latent categories on the complete annual denominator.
                    for scope,sel in (("all_wild",keep),("annual_complete",keep&ac)):
                        m=float(w[sel].sum());km=float(w[sel&known].sum())
                        for k,l in enumerate(B.LEVELS):
                            v=float(w[sel&known&(ll[:,j]==k)].sum())
                            out["latent_arm"].append(dict(**meta,arm=arm,context=context,cell=c,trait=t,scope=scope,
                                level=l,mass=m,known_mass=km,lower=proportion(v,m),upper=proportion(v+m-km,m)))
    # Fixed matched cells: compare S2 and single-annual on exactly the same S2 context masses.
    for context,gg in (("global",[np.full(len(g),"ALL") for g in groups]),("biome_bio4",groups)):
        lev=np.unique(np.concatenate(gg));shared_rows=[]
        for c in lev:
            sel=[g==c for g in gg]
            sw=[float(w[j].sum()) for w,j in zip(weights,joint)]
            p,q=[float(w[j&s].sum())/z for w,j,s,z in zip(weights,joint,sel,sw)]
            ok=(context=="global" or c!=E.OTHER) and min(p,q)>EPS
            ok=ok and all(len(np.unique(u[j&s&(w>0)]))>=10 for u,j,s,w in zip(users,joint,sel,weights))
            if not ok:continue
            alpha=min(p,q)
            for k,t in enumerate(B.TRAITS):
                st=[s&ac&finite(yy[:,k]) for s,ac,yy in zip(sel,annual,y)]
                jt=[s&j for s,j in zip(sel,joint)]
                single_mass=[float(w[a].sum()) for w,a in zip(weights,st)]
                joint_mass=[float(w[a].sum()) for w,a in zip(weights,jt)]
                assert min(single_mass)>EPS and min(joint_mass)>EPS
                for l,level in enumerate(B.LEVELS):
                    z=[ll[:,k]==l for ll in labs]
                    single=[float(w[a&b].sum()) for w,a,b in zip(weights,st,z)]
                    both=[float(w[a&b].sum()) for w,a,b in zip(weights,jt,z)]
                    f0,f1=[v/m for v,m in zip(single,single_mass)]
                    g0,g1=[v/m for v,m in zip(both,joint_mass)]
                    row=dict(**meta,context=context,cell=c,trait=t,level=level,shared_mass=alpha,
                         reference_S2_cell_mass=p,target_S2_cell_mass=q,
                         native_single_frequency=f0,introduced_single_frequency=f1,
                         native_joint_frequency=g0,introduced_joint_frequency=g1,
                         native_S2_inclusion=proportion(both[0],single[0]),introduced_S2_inclusion=proportion(both[1],single[1]),
                         single_delta=f1-f0,joint_delta=g1-g0,completion_component=(g1-g0)-(f1-f0))
                    out["matched_cells"].append(row);shared_rows.append(row)
        if shared_rows:
            f=pd.DataFrame(shared_rows)
            for (t,l),a in f.groupby(["trait","level"],sort=True):
                v=a.shared_mass.to_numpy();alpha=float(v.sum());v/=alpha
                cols=("single_delta","joint_delta","completion_component","native_single_frequency",
                      "introduced_single_frequency","native_joint_frequency","introduced_joint_frequency")
                row={k:float(v@a[k].to_numpy(float)) for k in cols}
                np.testing.assert_allclose(row["single_delta"]+row["completion_component"],row["joint_delta"],atol=TOL)
                out["matched_summary"].append(dict(**meta,context=context,trait=t,level=l,cells=len(a),shared_mass=alpha,**row))

def species(sp,g,sn,si,prior,eco,out):
    g=g.copy();g["ecocode"],g["biocode"],g["eco_status"]=E.assign(g,eco)
    known=g.obs_id.isin(set(sn.obs_id)|set(si.obs_id)).to_numpy()
    annual=np.isfinite(g[list(J.AXES)].to_numpy(float)).all(1)
    assert int(known.sum())==len(sn)+len(si)
    ranges=[g.range_state.eq(r).to_numpy() for r in ("native","introduced")]
    assert np.all(ranges[0]^ranges[1])
    assert tuple(int((known&m).sum()) for m in ranges)==(len(sn),len(si))
    for mode in ("record","observer"):
        y,labs,band,err=labels_and_replay(g,sn,si,mode,prior,sp)
        groups=np.char.add(np.char.add(g.biocode.to_numpy(str),":"),band.astype(str))
        groups=np.where((g.biocode.to_numpy(str)=="UNKNOWN")|(band==3),E.UNKNOWN,groups)
        user=g.user_id.astype(str).to_numpy()
        u=[user[m] for m in ranges]
        w=[G.weight(v,mode) for v in u]
        pool=E.pool_labels([groups[m] for m in ranges],u,w)
        meta=dict(species=sp,weight=mode,weight_roster="all_wild_fixed")
        summarize(meta,w,u,pool,[annual[m] for m in ranges],[y[m] for m in ranges],
            [labs[m] for m in ranges],[known[m] for m in ranges],out)
        out["replay"].append(dict(**meta,max_abs_error=err))
    print(sp,"wild",len(g),"joint",int(known.sum()),flush=True)

def self_test():
    np.testing.assert_allclose(lower_tv([.6,.1,0],[.1,.6,0]),.2)
    assert lower_tv([.3,.2,0],[.1,.2,.1])==0
    rng=np.random.default_rng(1212)
    n=240
    users=[np.arange(n),np.arange(n)+n]
    weights=[np.ones(n)/n,np.ones(n)/n];groups=[np.repeat("B4:1",n)]*2
    annual=[np.ones(n,bool)]*2
    y=[rng.normal(size=(n,3)),rng.normal(size=(n,3))]
    y[0][:10,1]=np.nan;y[1][:15,2]=np.nan
    labs=[np.searchsorted([-.6,.6],np.nan_to_num(a)) for a in y]
    joint=[np.isfinite(a).all(1) for a in y]
    out={k:[] for k in ("stage_mass","stage_category","latent_arm","matched_cells","matched_summary")}
    summarize(dict(species="test",weight="record"),weights,users,groups,annual,y,labs,joint,out)
    assert len(out["matched_summary"])==18
    for r in out["matched_summary"]:
        np.testing.assert_allclose(r["single_delta"]+r["completion_component"],r["joint_delta"],atol=TOL)
    print("PASS fixed-weight complete-case and latent TV contracts",flush=True)

def main():
    self_test()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    assert hashlib.sha256(BASE.read_bytes()).hexdigest()==SHA
    with ZipFile(BASE) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"))
        old=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    assert r["cohort"]==161089 and len(old)==1188
    assert not old.duplicated(KEY).any()
    ref=old[old.scale.eq("all")].set_index(KEY)
    assert len(ref)==16 and ref.status.eq("descriptive").all()
    prior=E.prior_tables()
    eco,source=E.load_ecoregions()
    assert source['sha256']==ECO_SHA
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
    total=0;out={k:[] for k in ("stage_mass","stage_category","latent_arm","matched_cells","matched_summary","replay")}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,g,sn,si,prior,eco,out)
    assert total==161089 and len(out["replay"])==4
    f=pd.DataFrame(out["latent_arm"]);rows=[]
    for key,g in f.groupby(["species","weight","weight_roster","context","cell","trait","scope"],sort=True):
        if set(g.arm)!={"reference","target"}:continue
        a=g[g.arm=="reference"].set_index("level").reindex(B.LEVELS);b=g[g.arm=="target"].set_index("level").reindex(B.LEVELS)
        if not np.isfinite(a.lower).all() or not np.isfinite(b.lower).all():continue
        z=dict(zip(["species","weight","weight_roster","context","cell","trait","scope"],key))
        mtv=lower_tv(a.lower.to_numpy(float),b.lower.to_numpy(float))
        for k in B.LEVELS:
            rows.append(dict(**z,level=k,min_latent_TV=mtv,range_difference_lower=b.loc[k,"lower"]-a.loc[k,"upper"],
                range_difference_upper=b.loc[k,"upper"]-a.loc[k,"lower"]))
    out["latent_bounds"]=rows
    for k,v in out.items():
        d=pd.DataFrame(v);assert len(d)>0 and not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    rec=dict(status="COMPLETE_MEASUREMENT_GATE",wild_source=len(wild),joint_source=total,rows={k:len(v) for k,v in out.items()},
        ecoregion_source=source,aggregate_only=True,actual_life_stage_measured=False,causal=False,
        weight_roster="all_wild_fixed",max_replay=max(v["max_abs_error"] for v in out["replay"]))
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(json.dumps(rec,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
