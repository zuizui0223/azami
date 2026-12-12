"""Own S2: direct climate occupancy transfer across biome-specific opportunities."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_availability_standardized_niche as D
from analysis.v5 import part2_global_ecoregion_context as E
A,N,T,G,U=D.A,D.N,D.T,D.G,D.U
OUT=A.ROOT/"part2_biome_climate_availability"
SHA_D1="babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143"
SHA_ECO="be36d6209e443038d02e309f0447c6e7f2a62f5fe60c605ffe90d064952f2a60"
BIOMES=tuple("B"+str(i) for i in range(1,15))+("UNKNOWN",)
MODELS=("native_pooled","native_biome","target_opportunity","pooled_native_use","biome_native_use")
EPS=1e-12
TOL=D.TOL

def check(x,y):
    np.testing.assert_allclose(x,y,atol=TOL,rtol=0)

def models(p0,b0,p0b,b0b,b1b,mask):
    for q in (p0,b0,p0b,b0b,b1b):
        assert np.isfinite(q).all() and q.min()>=0
        check(q.sum(),1.)
    if not mask.any():return None
    a=p0*mask;c=p0b*mask;d=b1b*mask
    if min(a.sum(),c.sum(),d.sum())<=EPS:return None
    return (D.normalize(a),D.normalize(c),D.normalize(d),
            D.transfer(p0,b0,b1b,mask),D.transfer(p0b,b0b,b1b,mask))

def full_bounds(pred_sub,q,mass):
    # Any probability distribution of the unknown remainder on the same lattice.
    check(pred_sub.sum(),mass);check(q.sum(),1.)
    missing=max(0.,1-mass);z=pred_sub-q
    lo=float(np.maximum(z,0).sum())
    hi=.5*float(np.abs(z).sum()+np.max(np.abs(z+missing)-np.abs(z)))
    assert -TOL<=lo<=hi+TOL<=1+2*TOL
    return lo,hi

def compare_biome(meta,biome,e,users,w0,w1,obs0,obs1,bn,bi,extent,p0,p1,b0,b1,global_mask,out):
    n=len(obs0);m=len(obs1)
    row=dict(**meta,biome=biome,reference_records=n,target_records=m,
       reference_observers=len(np.unique(users[0][obs0])),target_observers=len(np.unique(users[1][obs1])),
       reference_background_points=len(bn),target_background_points=len(bi),
       reference_occurrence_mass=float(w0[obs0].sum()),target_occurrence_mass=float(w1[obs1].sum()))
    def fail(status,**kw):
        out.append(dict(**row,status=status,**kw));return None
    if biome=="UNKNOWN":return fail("unknown_biome")
    if min(n,m)<D.MIN_ESS or min(row["reference_observers"],row["target_observers"])<D.MIN_OBS_ESS:
        return fail("insufficient_occurrences")
    if min(len(bn),len(bi))<D.MIN_BG:return fail("insufficient_background")
    x=bn[["pc0","pc1","pc2"]].to_numpy(float);z=bi[["pc0","pc1","pc2"]].to_numpy(float)
    L0=D.Lattice(e[0][obs0],w0[obs0],extent);L1=D.Lattice(e[1][obs1],w1[obs1],extent)
    B0=D.Lattice(x,bn._area_weight.to_numpy(float),extent).p
    B1=D.Lattice(z,bi._area_weight.to_numpy(float),extent).p
    mask,shared,_,_=D.analog(B0,B1);mask &= global_mask
    a=L0.p*mask;b=L1.p*mask
    r,t=float(a.sum()),float(b.sum())
    row.update(biome_background_shared_mass=float(shared[mask].sum()),analogue_cells=int(mask.sum()),
               reference_analogue_fraction=r,target_analogue_fraction=t)
    if min(r,t)<=EPS or not mask.any():return fail("insufficient_analogue_mass")
    v0=D.C.adjoint(L0,mask.astype(float));v1=D.C.adjoint(L1,mask.astype(float))
    check([L0.w@v0,L1.w@v1],[r,t])
    ef0=D.effective(L0.w*v0/r,users[0][obs0]);ef1=D.effective(L1.w*v1/t,users[1][obs1])
    row.update(reference_record_ESS=float(ef0[0]),reference_observer_ESS=float(ef0[1]),
               target_record_ESS=float(ef1[0]),target_observer_ESS=float(ef1[1]))
    if not(D.adequate(ef0) and D.adequate(ef1)):return fail("insufficient_analogue_ESS")
    pred=models(p0,b0,L0.p,B0,B1,mask)
    if pred is None:return fail("insufficient_model_mass")
    target=D.normalize(b)
    mt=row["target_occurrence_mass"]*t
    row.update(status="descriptive",target_retained_mass=mt,
               native_biome_unrestricted_TV=D.tv(L0.p,L1.p))
    for name,v in zip(MODELS,pred):row[name+"_TV"]=D.tv(v,target)
    out.append(row)
    return mt,target,pred

def evaluate(meta,sn,si,e,env,wn,wi,eco,out,summary,prior):
    frames=(sn,si);users=tuple(f.user_id.astype(str).to_numpy() for f in frames)
    labels=tuple(f.biocode.to_numpy(str) for f in frames)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    for bg in D.BACKGROUNDS:
        bb0=D.buffer(bn,wn) if bg=="buffer200km" else bn
        bb1=D.buffer(bi,wi) if bg=="buffer200km" else bi
        x=bb0[["pc0","pc1","pc2"]].to_numpy(float);z=bb1[["pc0","pc1","pc2"]].to_numpy(float)
        assert min(len(x),len(z))>=D.MIN_BG
        extent=D.bounds(np.vstack((*e,x,z)))
        B0=D.Lattice(x,bb0._area_weight.to_numpy(float),extent).p
        B1=D.Lattice(z,bb1._area_weight.to_numpy(float),extent).p
        global_mask,_,_,_=D.analog(B0,B1)
        for mode in U.MODES:
            mm=dict(**meta,background=bg,weight=mode)
            w0,w1=(G.weight(u,mode) for u in users)
            P0=D.Lattice(e[0],w0,extent).p;P1=D.Lattice(e[1],w1,extent).p
            raw=D.tv(P0,P1)
            ana=D.tv(D.normalize(P0*global_mask),D.normalize(P1*global_mask))
            trans=D.tv(D.transfer(P0,B0,B1,global_mask),D.normalize(P1*global_mask))
            k=(meta["species"],bg,mode)
            old=prior.loc[k]
            errors=np.abs(np.array([raw,ana,trans])-old[["raw_TV","analogue_raw_TV","native_to_target_availability_TV"]].to_numpy(float))
            assert errors.max()<TOL,(k,errors)
            total=np.zeros_like(P1);pred=[np.zeros_like(P1) for _ in MODELS];weighted=np.zeros(len(MODELS));mass=0.;nb=0
            before=len(out)
            for habitat in BIOMES:
                i=np.flatnonzero(labels[0]==habitat);j=np.flatnonzero(labels[1]==habitat)
                aa=bb0[bb0.biocode.eq(habitat)];bb=bb1[bb1.biocode.eq(habitat)]
                fit=compare_biome(mm,habitat,e,users,w0,w1,i,j,aa,bb,extent,P0,P1,B0,B1,global_mask,out)
                if fit is None:continue
                mt,q,ps=fit;nb+=1;mass+=mt;total+=mt*q
                for k,v in enumerate(ps):
                    pred[k]+=mt*v;weighted[k]+=mt*D.tv(v,q)
            rows=out[before:]
            check(sum(r["reference_occurrence_mass"] for r in rows),1.)
            check(sum(r["target_occurrence_mass"] for r in rows),1.)
            check(sum(r.get("target_retained_mass",0.) for r in rows),mass)
            check(total.sum(),mass)
            # Target supported mass is a nonnegative subset of the original KDE.
            assert np.max(total-P1)<TOL
            row=dict(**mm,raw_TV=raw,original_analogue_TV=ana,
                original_availability_transfer_TV=trans,max_D1_replay=float(errors.max()),
                supported_biomes=nb,target_retained_mass=mass,
                status="descriptive" if mass>EPS else "no_supported_biome")
            if mass>EPS:
                for k,name in enumerate(MODELS):
                    q=D.tv(pred[k]/mass,total/mass)
                    c=weighted[k]/mass
                    assert q<=c+TOL
                    lo,hi=full_bounds(pred[k],P1,mass)
                    row.update({name+"_pooled_TV":q,name+"_conditional_TV":c,
                                name+"_full_TV_lower":lo,name+"_full_TV_upper":hi})
            summary.append(row)
            print(mm,"supported biomes",nb,"target mass",mass,flush=True)

def self_test():
    # Identical within-biome relative use, changing availability.
    b0=np.array([.7,.2,.1]);b1=np.array([.1,.4,.5]);g=np.array([2.,1.,3.])
    p=D.normalize(b0*g);q=D.normalize(b1*g)
    ps=models(p,b0,p,b0,b1,np.ones(3,bool))
    check(ps[3],q);check(ps[4],q)
    # Distinct biome-specific response outperforms wrong pooled response in known case.
    wrong=D.normalize(b0*np.array([1.,3.,.5]))
    ps=models(wrong,b0,p,b0,b1,np.ones(3,bool))
    assert D.tv(ps[4],q)<D.tv(ps[3],q)
    rng=np.random.default_rng(20261213)
    for _ in range(200):
        q=rng.dirichlet(np.ones(9));m=rng.random();p=m*rng.dirichlet(np.ones(9));lo,hi=full_bounds(p,q,m)
        rem=np.maximum(q-p,0);w=p+(1-m)*rem/rem.sum();check(D.tv(w,q),lo)
        check(max(D.tv(p+(1-m)*v,q) for v in np.eye(9)),hi)
    # Complete actual 3D per-biome path, including support/weights.
    x=rng.normal(size=(240,3));y=rng.normal(size=(240,3));e=(x,y)
    extent=D.bounds(np.vstack(e));w=np.ones(240)/240
    P0=D.Lattice(x,w,extent).p;P1=D.Lattice(y,w,extent).p
    frames=[]
    for a in e:
        f=pd.DataFrame(a,columns=["pc0","pc1","pc2"]);f["_area_weight"]=1.;frames.append(f)
    out=[]
    ans=compare_biome({},"B4",e,(np.arange(240),np.arange(240)),w,w,np.arange(240),np.arange(240),
        *frames,extent,P0,P1,P0,P1,np.ones_like(P0,bool),out)
    assert ans is not None and out[0]["status"]=="descriptive"
    check(out[0]["pooled_native_use_TV"],out[0]["target_opportunity_TV"])
    print("PASS relative-use transport, unknown-mass bounds and full 3D habitat path",flush=True)

def main():
    self_test()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    p=A.ROOT/"private/jtnm_d1_reference.zip";assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA_D1
    with ZipFile(p) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("comparisons.csv")).query('scale=="all" and comparison=="introduced_vs_native"')
        assert json.load(z.open("receipt.json"))["cohort"]==161089
    prior=old.set_index(["species","background","weight"]);assert len(prior)==8 and prior.index.is_unique
    eco,source=E.load_ecoregions();assert source["sha256"]==SHA_ECO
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

    out=[];summary=[];coverage=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si,env=sn.copy(),si.copy(),env.copy()
        for name,f in (("native_observed",sn),("introduced_observed",si),("background",env)):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            for status,v in f.eco_status.value_counts().items():coverage.append(dict(species=sp,scope=name,status=status,records=int(v)))
        z,env=D.scale_annual(sn,si,env,x,t)
        evaluate(dict(species=sp),sn,si,(z[:n],z[n:]),env,
            g[g.range_state.eq("native")],g[g.range_state.eq("introduced")],eco,out,summary,prior)
    assert total==161089 and len(out)==120 and len(summary)==8
    tabs={"biomes":pd.DataFrame(out),"summary":pd.DataFrame(summary),"coverage":pd.DataFrame(coverage)}
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE",source=total,aggregate_only=True,external_experiment=False,
       biome_source=source,D1_SHA256=SHA_D1,rows={k:len(v) for k,v in tabs.items()},
       max_replay=float(tabs["summary"].max_D1_replay.max()),fitness_estimated=False)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
