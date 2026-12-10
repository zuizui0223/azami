"""Source-geography-conditioned climate transport; CA only, no ancestry inference."""
import json
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from analysis.v5 import part2_native_conditional_transport as Q

P,U,C,Lattice=Q.P,Q.U,Q.C,Q.Lattice
S,R,F,A,N,T=Q.S,Q.R,Q.F,Q.A,Q.N,Q.T
KEY,DOMAINS,ENDPOINTS,FLOORS,FUN=Q.KEY,Q.DOMAINS,Q.ENDPOINTS,Q.FLOORS,Q.FUNCTIONALS
TOL=Q.TOL
check,archive=Q.check,Q.archive
OUT=A.ROOT/"part2_source_conditioned_climate"
TRANSPORT_ARCH=A.ROOT/"private/part2_transport_16386221015.zip"
TRANSPORT_SHA="a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"
SP="Cirsium arvense"
WEST=("FRA","GRB","NET")
EAST=("UKR","KRY","RUC","RUE","RUN","RUS","RUW")
PRIORS=(0.,.25,.5,.75,1.)
MODES=("record","observer")

def coefficients(q,m):
    alpha=float(m.sum())
    return (q,m,q-m,alpha*q-m)

def target_objects(x,w,event,base):
    b=Lattice(x,w)
    p=np.zeros(b.shape)
    ix=C.slices(base,b)
    if ix is not None:p[ix[1]]=base.p[ix[0]]
    q=b.p
    m=np.minimum(p,q)
    alpha=float(m.sum())
    coeff=coefficients(q,m)
    check(0<=alpha<=1+TOL and np.min(q-m)>=-TOL,"target partition")
    actual=[]
    for e in event.T:
        num=b.smooth(e)
        check(num.min()>=-TOL and np.max(num-q)<TOL,"target numerator")
        v=np.clip(np.divide(num,q,out=np.zeros_like(q),where=q>0),0.,1.)
        act=[float(np.sum(k*v)) for k in coeff]
        np.testing.assert_allclose([act[0],act[0],act[3]],
            [b.w@e,act[1]+act[2],alpha*act[0]-act[1]],atol=TOL,rtol=0)
        actual.append(act)
    return dict(lo=b.lo,hi=b.hi,q=q,m=m,actual=np.asarray(actual))

def predict_target(target,source,hs,freq,meta):
    q,m=target["q"],target["m"]
    b=SimpleNamespace(lo=target["lo"],hi=target["hi"],shape=q.shape)
    alpha=float(m.sum())
    coeff=coefficients(q,m)
    p=np.zeros(q.shape)
    ix=C.slices(source,b)
    if ix is not None:p[ix[1]]=source.p[ix[0]]
    rows=[]
    for j,endpoint in enumerate(ENDPOINTS):
        h=np.zeros(q.shape)
        if ix is not None:h[ix[1]]=hs[j][ix[0]]
        ref_shared=float(np.sum(m*h))
        act=target["actual"][j]
        for name,floor in FLOORS.items():
            ok=(p>0)&(p>=floor*source.p.max())
            covered=[float(v[ok].sum()) for v in coeff[:3]]
            for k,(functional,v) in enumerate(zip(FUN,coeff)):
                lo,hi=Q.bounded(v,h,ok)
                check(lo<=hi+TOL,"reversed bound")
                check(abs(hi-lo-float(np.abs(v[~ok]).sum()))<TOL,"bound width identity")
                rows.append(dict(**meta,endpoint=endpoint,floor=name,functional=functional,
                    alpha=alpha,reference_full=float(freq[j]),reference_shared_mass=ref_shared,
                    target_full=float(act[0]),target_shared_mass=float(act[1]),
                    target_excess_mass=float(act[2]),actual=float(act[k]),
                    supported_full_mass=covered[0],supported_shared_mass=covered[1],
                    supported_excess_mass=covered[2],predicted_lower=lo,predicted_upper=hi,
                    residual_lower=float(act[k])-hi,residual_upper=float(act[k])-lo,width=hi-lo))
    return rows

def h_fields(a,events):
    hs=[]
    for e in events.T:
        num=a.smooth(e)
        check(num.min()>=-TOL and np.max(num-a.p)<TOL,"source numerator")
        check(abs(num.sum()-a.w@e)<TOL,"source mass identity")
        h=np.divide(num,a.p,out=np.zeros_like(a.p),where=a.p>0)
        check(h.min()>=-TOL and h.max()<=1+TOL,"source conditional frequency")
        hs.append(np.clip(h,0.,1.))
    return hs

def source_weights(groups,codes,mode):
    ids=np.concatenate([groups[k]["ix"] for k in sorted(codes)])
    w=np.concatenate([groups[k]["weights"][mode]/len(codes) for k in sorted(codes)])
    check(len(np.unique(ids))==len(ids) and abs(w.sum()-1)<TOL,"regional prior")
    return ids,w

def mixture(groups,west,east,f,mode):
    if f==0:return source_weights(groups,west,mode)
    if f==1:return source_weights(groups,east,mode)
    a,u=source_weights(groups,west,mode)
    b,v=source_weights(groups,east,mode)
    check(not np.intersect1d(a,b).size,"overlapping West/East pools")
    return np.r_[a,b],np.r_[(1-f)*u,f*v]

def get_region_groups(frame,selected,offset,user,fold):
    g={}
    for scale,code,continent,mask in S.groups(frame):
        if scale!="TDWG3" or (code,continent) not in selected:continue
        ix=np.flatnonzero(mask)+offset
        g[code]=U.group(ix,user,fold)
    check(set(g)=={k for k,p in selected},"exact regional roster")
    return g

def test():
    Q.self_test()
    y=np.array([[0.,0.,0.],[1.,1.,1.],[2.,2.,2.]])
    w=np.array([.2,.3,.5])
    e=np.array([[1.,0.,0.,0.,1.,1.],[0.,1.,0.,1.,0.,1.],[1.,1.,1.,0.,0.,0.]])
    a=Lattice(y,w);h=h_fields(a,e)
    b=target_objects(y,w,e,a)
    out=pd.DataFrame(predict_target(b,a,h,a.w@e,{}))
    r=out[(out.floor=="positive")&(out.functional=="full")]
    np.testing.assert_allclose(r.predicted_lower,r.actual,atol=TOL)
    np.testing.assert_allclose(r.predicted_upper,r.actual,atol=TOL)
    c=out[(out.floor=="positive")&(out.functional=="covariance")]
    np.testing.assert_allclose(c.actual,0.,atol=TOL)
    # Equal mixture mass does not imply equal conditional probability at a location.
    g={"W":{"ix":np.array([0,1]),"weights":{"record":np.array([.5,.5])}},
       "E":{"ix":np.array([2]),"weights":{"record":np.array([1.])}}}
    ix,v=mixture(g,("W",),("E",),.25,"record")
    np.testing.assert_array_equal(ix,[0,1,2])
    np.testing.assert_allclose(v,[.375,.375,.25],atol=TOL)
    print("PASS fixed mass partition, source joint-density mixture and missing-mass contracts",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with archive(P.A_ARCH,P.A_SHA) as z:
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
    with archive(P.R_ARCH,P.R_SHA) as z:
        oldr=pd.read_csv(z.open("regional.csv"),dtype={"region":str,"continent":str})
    with archive(TRANSPORT_ARCH,TRANSPORT_SHA) as z:
        prev=pd.read_csv(z.open("effects.csv"),dtype={"region":str,"continent":str})
    old=old[(old.complete_weights==3)&(old.species==SP)&(old.scale=="TDWG3")]
    selected_n=set(map(tuple,old[old.comparison=="native_leave_region_out"][["region","continent"]].drop_duplicates().to_numpy()))
    selected_i=set(map(tuple,old[(old.comparison=="introduced_vs_native")&(old.continent=="7")][["region","continent"]].drop_duplicates().to_numpy()))
    check(len(selected_n)==40 and len(selected_i)==46 and sum(p=="1" for k,p in selected_n)==29,"fixed geography")
    oldr=oldr[(oldr.species==SP)&(oldr.scale=="TDWG3")&oldr.weight.isin(MODES)]
    r4=oldr.set_index(["comparison","region","weight","endpoint"]).target
    check(r4.index.is_unique,"PR234 region endpoints")
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    check(len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all(),"source roster")
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    check(len(ref_ids)==144178,"reference roster")
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    g=wild[wild.taxon_name==SP]
    env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),SP,land)
    sn,si,lab,x,t=T.cohort(SP,g.sort_values("obs_id",kind="stable"),env,ref_ids)
    n,m=len(sn),len(si)
    check((n,m)==P.COUNTS[SP] and P.TRAITS==("chroma","angle","outline"),"CA source/trait contract")
    frame=pd.concat([sn,si],ignore_index=True)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0)
    a,b,_=U.pca3(x,t)
    exp,_=S.B.exposure(frame)
    check(np.isfinite(exp).all(),"monthly source incomplete")
    s,u=F.zscale(exp[:n],exp[n:])
    spaces=dict(annual3=np.vstack((a,b)),flowering3=np.vstack((s,u)))
    ev=Q.events(np.vstack((y,z)),cut)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ng=U.group(np.arange(n),user,fold)
    native=get_region_groups(sn,selected_n,0,user,fold)
    intro=get_region_groups(si,selected_i,n,user,fold)
    all_codes=tuple(sorted(native))
    eu=tuple(sorted(k for k,p in selected_n if p=="1"))
    wb=tuple(sorted(set(WEST)|{"BGM","GER","IRE"}))
    eb=tuple(sorted(set(EAST)|{"BLR","BLT"}))
    check(set(wb+eb)<=set(eu) and len(wb)==6 and len(eb)==9,"historical source geography")
    # Replay original regional empirical tail frequencies before any scenario prediction.
    replay=0.
    for comp,groups in (("native_leave_region_out",native),("introduced_vs_native",intro)):
        for code,g in groups.items():
            for mode in MODES:
                values=g["weights"][mode]@ev[g["ix"]]
                want=np.array([r4.loc[(comp,code,mode,e)] for e in ENDPOINTS])
                replay=max(replay,float(np.max(np.abs(values-want))))
    check(replay<TOL,"PR234 frequency replay")
    scenarios=[];rows=[];sources=[]
    for mode in MODES:
        specs=[("all_native_pooled",ng["ix"],ng["weights"][mode]),
               ("all_native_equal_region",*source_weights(native,all_codes,mode)),
               ("europe_equal_region",*source_weights(native,eu,mode))]
        for family,w,e in (("core",WEST,EAST),("broad",wb,eb)):
            for f in PRIORS:
                specs.append((f"{family}_east_{f:.2f}",*mixture(native,w,e,f,mode)))
        check(len(specs)==13,"fixed scenario count")
        for label,ix,w in specs:
            check(len(ix)==len(w) and len(np.unique(ix))==len(ix) and np.all(w>0) and abs(w.sum()-1)<TOL,"source weights")
            for e,p in zip(ENDPOINTS,w@ev[ix]):
                sources.append(dict(scenario=label,weight=mode,endpoint=e,source_probability=float(p),
                    records=len(ix),observers=len(np.unique(user[ix]))))
        for domain in DOMAINS:
            space=spaces[domain]
            base=Lattice(space[ng["ix"]],ng["weights"][mode])
            # Private temporary climate lattices only, never part of aggregate artifacts.
            with tempfile.TemporaryDirectory(prefix="source_transport_",dir=A.ROOT/"private") as tmp:
                path=Path(tmp)
                for code,g in intro.items():
                    obj=target_objects(space[g["ix"]],g["weights"][mode],ev[g["ix"]],base)
                    np.savez(path/(code+".npz"),**obj)
                for label,ix,w in specs:
                    donor=base if label=="all_native_pooled" else Lattice(space[ix],w)
                    hs=h_fields(donor,ev[ix]);freq=donor.w@ev[ix]
                    for code in sorted(intro):
                        with np.load(path/(code+".npz"),allow_pickle=False) as obj:
                            meta=dict(species=SP,comparison="introduced_vs_native",scale="TDWG3",
                                      region=code,continent="7",weight=mode,domain=domain,scenario=label)
                            rows.extend(predict_target(obj,donor,hs,freq,meta))
                    del hs,donor
                    print(mode,domain,label,"46 regions complete",flush=True)
            del base
    d=pd.DataFrame(rows)
    k=KEY+["weight","domain","endpoint","floor","functional"]
    check(len(d)==46*13*2*2*6*2*4 and not d.duplicated(k+["scenario"]).any(),"fixed output roster")
    check(np.isfinite(d.select_dtypes(include=np.number)).all().all(),"nonfinite outputs")
    # Exact all-native pooled replay on original PR243 effects, not a new baseline.
    baseline=d[d.scenario=="all_native_pooled"]
    oldq=prev.merge(baseline[k],on=k,how="inner",validate="one_to_one")
    check(len(oldq)==len(baseline),"PR243 exact key replay")
    q=baseline.merge(oldq,on=k,suffixes=("","_old"),validate="one_to_one")
    cols=["alpha","reference_full","reference_shared_mass","target_full","target_shared_mass",
          "target_excess_mass","actual","supported_full_mass","supported_shared_mass",
          "supported_excess_mass","predicted_lower","predicted_upper","residual_lower","residual_upper","width"]
    errors={v:float(np.max(np.abs(q[v]-q[v+"_old"]))) for v in cols}
    check(max(errors.values())<TOL,"PR243 pooled baseline numerical replay")
    # Recipient actual and alpha must not change with the assumed source.
    for v in ("alpha","actual","target_full","target_shared_mass","target_excess_mass"):
        check(float(d.groupby(k)[v].agg(lambda x:x.max()-x.min()).max())<TOL,"recipient partition invariance")
    sk=["scenario","weight","domain","endpoint","floor","functional"]
    summ=d.groupby(sk,sort=True)[cols].mean().reset_index()
    counts=d.groupby(sk,sort=True).agg(regions=("region","size"),
        negative=("residual_upper",lambda x:int((x<-TOL).sum())),
        positive=("residual_lower",lambda x:int((x>TOL).sum()))).reset_index()
    summ=summ.merge(counts,on=sk,validate="one_to_one")
    check(summ.regions.eq(46).all(),"regional averaging")
    for name,table in (("regional",d),("summary",summ),("source_priors",pd.DataFrame(sources))):
        check(not set(table)&{"obs_id","user_id","latitude","longitude"},"private fields")
        table.to_csv(OUT/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE",species=SP,source_counts=[n,m],native_regions=40,
        european_regions=29,recipient_regions=46,scenarios=13,rows=len(d),
        PR234_replay_error=replay,PR243_replay_errors=errors,original_partition_fixed=True,
        ancestry_estimated=False,aggregate_only=True,source_SHA256={"A":P.A_SHA,"PR234":P.R_SHA,"PR243":TRANSPORT_SHA})
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:test()
    else:main()
