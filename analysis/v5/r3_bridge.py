"""Gaussian HDR membership for actual observations, same Part II cell cohort.

Exact axis-aligned Gaussian mixture density; Monte Carlo integration over the
union of 3-bandwidth balls, matching the original R sampling domain nominally.
Numerically distinct from the R random-point set operation, never claim replay.
Only aggregate statistics; no original points, coordinates or cell IDs exported.
"""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
from analysis.v5.part2_hypervolume import (
    ROOT,EXPECTED,VARIABLES,T,authority_source,angular_cells,background_mesh,
    apply_original_five_CHELSA,make_cells,_background_species_audit,_pca_env_2d,
    _probability_content,native_splits,joint_novelty,flip_patterns)
from analysis.v5.part2_novelty_cloud import make_joint_cells,EXPECTED_FRACTIONS,EXPECTED_RHO

OUT=ROOT/"gaussian_membership_bridge"
SEED=20261203
H=.5
Q=.95
RADIUS=3*H
LABELS=("both_familiar","climate_familiar_trait_novel","climate_novel_trait_familiar","both_novel")
NAMES_TRAIT=("angle","chroma","outline")


def check(ok,msg):
    if not ok:raise ValueError(msg)


def density(ref,points):
    ref=np.asarray(ref,float);points=np.asarray(points,float)
    check(ref.ndim==2 and points.ndim==2 and ref.shape[1]==points.shape[1],"dimension mismatch")
    check(np.isfinite(ref).all() and np.isfinite(points).all(),"invalid input")
    log=[];nearest=[];near5=[]
    constant=np.log(len(ref))+ref.shape[1]*np.log(H*np.sqrt(2*np.pi))
    for start in range(0,len(points),1024):
        dd=cdist(points[start:start+1024],ref,metric="sqeuclidean")
        log.append(logsumexp(-dd/(2*H*H),axis=1)-constant)
        nearest.append(dd.min(1))
        if len(ref)>=5:
            # stable deterministic ties from column order; argpartition ties
            # can choose any tied point, so stable sort for actual query only
            near5.append(None)
    return np.concatenate(log),np.concatenate(nearest)


def fit(ref,N,seed):
    rng=np.random.default_rng(seed)
    d=ref.shape[1]
    all_density=[];inside_density=[];n_all=0;n_inside=0
    while n_inside<N:
        m=min(8192,max(1024,N-n_inside))
        u=ref[rng.integers(len(ref),size=m)]+rng.normal(0,H,size=(m,d))
        ld,dd=density(ref,u)
        ok=dd<=RADIUS**2+1e-12
        all_density.append(ld)
        inside_density.append(ld[ok])
        n_all+=m;n_inside+=int(ok.sum())
        check(n_all<20*N,"sampling domain unexpectedly small")
    a=np.concatenate(all_density)[:N]
    b=np.concatenate(inside_density)[:N]
    check(len(a)==len(b)==N,"MC draw count drift")
    t=float(np.quantile(b,1-Q));full=float(np.quantile(a,1-Q))
    return dict(ref=ref,threshold=t,full_threshold=full,accepted=N,proposed=n_all,
                acceptance=n_inside/n_all,dim=d)


def assess(model,x):
    ld,dd=density(model["ref"],x)
    rarity=model["threshold"]-ld
    inside_domain=dd<=RADIUS**2+1e-12
    inside=inside_domain&(rarity<=0)
    full_inside=ld>=model["full_threshold"]
    return dict(inside=inside,rarity=rarity,inside_domain=inside_domain,
        density_inside=rarity<=0,full_inside=full_inside)


def nearest_residual(ref,x):
    ds=cdist(x,ref,metric="sqeuclidean")
    ix=np.argsort(ds,axis=1,kind="stable")[:,:5]
    return x-ref[ix].mean(1)


def make_model(ref,draws,seed):
    mu=ref.mean(0);sd=ref.std(0)
    check((sd>0).all(),"zero native SD")
    return mu,sd,fit((ref-mu)/sd,draws,seed)


def eval_scaled(model,x):
    mu,sd,f=model
    return assess(f,(x-mu)/sd)


def categories(a,b,key="inside"):
    return 2*(~a[key]).astype(int)+(~b[key]).astype(int)


def stats_joint(sp,scope,group,cs,ts,rows,key="inside"):
    c=categories(cs,ts,key)
    v=np.bincount(c,minlength=4).astype(float)
    counts=len(c)
    check(v.sum()==counts,"joint count conservation")
    for k,label in enumerate(LABELS):
        rows.append(dict(species=sp,scope=scope,group=group,domain=key,
            category=label,mass=v[k]/counts,cell_draws=counts,
            category_cell_draws=int(v[k]),climate_novel_cell_draws=int(v[2]+v[3]),
            conditional_familiar_given_climate_novel=v[2]/(v[2]+v[3]) if v[2]+v[3] else np.nan))


def concat_assess(a):
    return {k:np.concatenate([x[k] for x in a]) for k in a[0]}


def rank_test(sp,scope,a,b,g):
    a=rankdata(a)/len(a);b=rankdata(b)/len(b)
    ss=[];sx=[];sy=[];ids=[]
    for k in np.unique(g):
        m=g==k
        if m.sum()<3:continue
        u=a[m]-a[m].mean();v=b[m]-b[m].mean()
        if u@u<=0 or v@v<=0:continue
        ss.append(float(u@v));sx.append(float(u@u));sy.append(float(v@v));ids.append(k)
    den=np.sqrt(sum(sx)*sum(sy))
    if len(ss)<8 or den<=0:
        return dict(species=sp,scope=scope,status="insufficient_support",blocks=len(ss),p=np.nan)
    s=np.array(ss);obs=s.sum()/den
    flips,exact=flip_patterns(len(s))
    null=(1-2*flips)@s/den
    p=float(np.mean(abs(null)>=abs(obs)-1e-12))
    loo=[(s.sum()-s[i])/np.sqrt((sum(sx)-sx[i])*(sum(sy)-sy[i])) for i in range(len(s))]
    return dict(species=sp,scope=scope,status="estimated",blocks=len(ss),
        cells=int(np.isin(g,ids).sum()),rho_within_region=obs,p=p,exact=exact,permutations=len(flips),
        loo_min=min(loo),loo_max=max(loo))


def threshold_row(sp,scope,space,f,query):
    return dict(species=sp,scope=scope,space=space,dimension=f["dim"],
        density_log_cutoff=f["threshold"],untruncated_log_cutoff=f["full_threshold"],
        accepted_draws=f["accepted"],proposed_draws=f["proposed"],acceptance=f["acceptance"],
        tested_cells=len(query["inside"]),
        density_inside_but_outside_domain=int((query["density_inside"]&~query["inside_domain"]).sum()),
        full_domain_disagreement=int((query["inside"]!=query["full_inside"]).sum()))


def group_profiles(sp,group,parts,rows):
    # Parts contain pooled evaluation instances and private IDs solely for
    # support gates. No original record or cell identity leaves this process.
    cat=np.concatenate([p[0] for p in parts])
    ids=np.concatenate([p[1] for p in parts])
    blocks=np.concatenate([p[2] for p in parts])
    rr=np.concatenate([p[3] for p in parts])
    zz=np.concatenate([p[4] for p in parts])
    lows=np.concatenate([p[5] for p in parts])
    highs=np.concatenate([p[6] for p in parts])
    names=list(VARIABLES)+list(NAMES_TRAIT)
    for k,label in enumerate(LABELS):
        m=cat==k
        n=int(m.sum());nc=len(np.unique(ids[m]));ng=len(np.unique(blocks[m]))
        ok=nc>=5 and ng>=3
        square=(rr[m]**2).mean(0) if ok else np.full(len(names),np.nan)
        for j,name in enumerate(names):
            a=0 if j<len(VARIABLES) else len(VARIABLES)
            b=len(VARIABLES) if j<len(VARIABLES) else len(names)
            denom=square[a:b].sum()
            rows.append(dict(species=sp,group=group,category=label,axis=name,
                space="climate" if j<len(VARIABLES) else "trait",
                status="estimated" if ok else "limited_support",
                cell_draws=n,distinct_cells=nc,blocks=ng,
                standardized_mean=float(zz[m,j].mean()) if ok else np.nan,
                mean_neighbor_residual=float(rr[m,j].mean()) if ok else np.nan,
                mean_absolute_neighbor_residual=float(abs(rr[m,j]).mean()) if ok else np.nan,
                squared_neighbor_residual_share=float(square[j]/denom) if ok and denom>0 else np.nan,
                lower_native_quintile=float(lows[m,j].mean()) if ok else np.nan,
                upper_native_quintile=float(highs[m,j].mean()) if ok else np.nan))


def core_cells(si,env,sn):
    tr,edges,nat,inv=_pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    coords=tr(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,j],side="right")-1 for j,e in enumerate(edges)])
    for j,e in enumerate(edges):uv[coords[:,j]==e[-1],j]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy()
    lab["novel"]=(~_probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    c=make_cells(lab);c=c.loc[c.novel!=.5].reset_index(drop=True)
    return c


def run_species(sp,sn,si,env,out):
    n=make_joint_cells(sn);i=make_joint_cells(si)
    check((len(n),len(i))==EXPECTED[sp][:2],"source cohort drift")
    x=n[list(VARIABLES)].to_numpy(float);y=n[T].to_numpy(float)
    xx=i[list(VARIABLES)].to_numpy(float);yy=i[T].to_numpy(float)
    # Reproduce the prior kNN result from precisely the same original cells.
    old={"joint_support":[],"joint_tests":[]}
    joint_novelty(sp,sn,si,old)
    actual=[v["fraction"] for v in old["joint_support"] if v["dimensions"]==3 and v["range"]=="introduced"]
    np.testing.assert_allclose(actual,EXPECTED_FRACTIONS[(sp,3)],atol=6e-7,rtol=0)
    rho=next(v["rho_within_region"] for v in old["joint_tests"] if v["dimensions"]==3)
    np.testing.assert_allclose(rho,EXPECTED_RHO[(sp,3)],atol=6e-7,rtol=0)
    for z in old["joint_support"]:out["knn_support"].append(z)
    for z in old["joint_tests"]:out["knn_tests"].append(z)
    # Native full reference with fixed independent integration replicate.
    full_models=None
    for rep in range(2):
        cm=make_model(x,100000,SEED+1000*rep+1)
        tm=make_model(y,60000,SEED+1000*rep+2)
        scope="full_native" if rep==0 else "full_native_mc_repeat"
        ca,ta=eval_scaled(cm,xx),eval_scaled(tm,yy)
        for key in ("inside","full_inside"):
            stats_joint(sp,scope,"introduced",ca,ta,out["joint"],key)
        for space,model,z in (("climate",cm,ca),("trait",tm,ta)):
            out["thresholds"].append(threshold_row(sp,scope,space,model[2],z))
        out["rank"].append(rank_test(sp,scope,ca["rarity"],ta["rarity"],i.block.to_numpy()))
        if rep==0:full_models=(cm,tm)
    # Use the actual core95-derived cell medians from the original trait HV.
    c=core_cells(si,env,sn)
    novel=c[c.novel==1]
    check(len(novel)==(30 if sp.endswith("arvense") else 190),"original novel cohort drift")
    mu,sd,model=full_models[1]
    novel_z=(novel[T].to_numpy(float)-mu)/sd
    nm=fit(novel_z,60000,SEED+301)
    a=assess(model,novel_z);b=assess(nm,novel_z)
    code=2*(~a["inside"]).astype(int)+(~b["inside"]).astype(int)
    names=("shared_native_novel_HDR","native_only_HDR","novel_only_HDR","outside_both_HDR")
    cnt=np.bincount(code,minlength=4)
    for j,label in enumerate(names):
        out["core_membership"].append(dict(species=sp,category=label,cells=len(novel),
            observed_cells=int(cnt[j]),fraction=cnt[j]/len(novel),
            scope="original_PCA_core95_novel_cell_medians"))
    out["thresholds"].append(threshold_row(sp,"original_core95_novel_fit","trait",nm,b))
    # Geographic reference holdout; do not calibrate a threshold to force the
    # held-out native data inside, as probability HDR and kNN differ.
    splits=native_splits(n.block.to_numpy())
    evaluations={k:{"climate":[],"trait":[],"profile":[]} for k in ("heldout_native","introduced")}
    for draw,(tr,cal) in enumerate(splits):
        cm=make_model(x[tr],20000,SEED+10000+2*draw)
        tm=make_model(y[tr],20000,SEED+10001+2*draw)
        for group,ax,ay,ids,blocks in (
            ("heldout_native",x[cal],y[cal],cal,n.block.to_numpy()[cal]),
            ("introduced",xx,yy,np.arange(len(i)),i.block.to_numpy())):
            ac,at=eval_scaled(cm,ax),eval_scaled(tm,ay)
            ev=evaluations[group]
            ev["climate"].append(ac);ev["trait"].append(at)
            zx=(ax-cm[0])/cm[1];zy=(ay-tm[0])/tm[1]
            rx=nearest_residual(cm[2]["ref"],zx);ry=nearest_residual(tm[2]["ref"],zy)
            z=np.column_stack([zx,zy]);ref=np.column_stack([cm[2]["ref"],tm[2]["ref"]])
            low,high=np.quantile(ref,[.2,.8],axis=0)
            ev["profile"].append((categories(ac,at),ids,blocks,np.column_stack([rx,ry]),z,z<low,z>=high))
        for space,model in (("climate",cm),("trait",tm)):
            ac=evaluations["introduced"][space][-1]
            out["thresholds"].append(threshold_row(sp,f"split_{draw+1:02d}",space,model[2],ac))
    for group,ev in evaluations.items():
        ac=concat_assess(ev["climate"]);at=concat_assess(ev["trait"])
        for key in ("inside","full_inside"):
            stats_joint(sp,"geographic_32_splits",group,ac,at,out["joint"],key)
        group_profiles(sp,group,ev["profile"],out["profiles"])
    from analysis.v5 import r3_followup
    r3_followup.run(sp,n,i,x,y,xx,yy,splits,evaluations,out)
    ev=evaluations["introduced"]
    a=np.mean([v["rarity"] for v in ev["climate"]],axis=0)
    b=np.mean([v["rarity"] for v in ev["trait"]],axis=0)
    out["rank"].append(rank_test(sp,"geographic_32_splits",a,b,i.block.to_numpy()))
    print(sp,"Gaussian memberships and source kNN gate completed",flush=True)


def self_test():
    rng=np.random.default_rng(31)
    ref=rng.normal(size=(64,3))
    ld,dd=density(ref,ref[:5])
    manual=np.log(np.exp(-cdist(ref[:5],ref,"sqeuclidean")/(2*H*H)).mean(1)/(H*np.sqrt(2*np.pi))**3)
    np.testing.assert_allclose(ld,manual,atol=1e-12)
    np.testing.assert_allclose(dd,0,atol=1e-12)
    f=fit(ref,2000,39);a=assess(f,np.vstack([ref[:5],np.full((1,3),50)]))
    check(not a["inside"][-1] and np.isfinite(a["rarity"]).all(),"far-point membership")
    rows=[];stats_joint("synthetic","test","test",a,a,rows)
    np.testing.assert_allclose(sum(v["mass"] for v in rows),1)
    check(rows[1]["mass"]==rows[2]["mass"]==0,"identical sets classified differently")
    print("Gaussian density, domain, rare-point and category synthetic checks passed",flush=True)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    check(len(wild)==297622,"wild roster drift")
    wild["_cell"]=angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=background_mesh(auth)
    wild,land,_=apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=pd.read_csv(ROOT/"private/original-measured.csv.gz",usecols=["obs_id",*T],dtype={"obs_id":str})
    wild=wild.drop(columns=T,errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("joint","rank","thresholds","profiles","core_membership","knn_support","knn_tests")}
    for sp,f in wild.groupby("taxon_name"):
        env,_=_background_species_audit(auth,land.dropna(subset=list(VARIABLES)),sp,land)
        f=f.dropna(subset=list(VARIABLES))
        run_species(sp,f.loc[f.range_state=="native"],f.loc[f.range_state=="introduced"],env,out)
    from analysis.v5 import r3_followup
    r3_followup.adjust(out)
    for k,rows in out.items():
        d=pd.DataFrame(rows)
        if k=="rank":
            check(len(d)==6,"rank family drift")
            m=d.scope=="geographic_32_splits"
            check(m.sum()==2 and d.loc[m,"status"].eq("estimated").all(),"primary rank support missing")
            d.loc[m,"holm2_primary"]=multipletests(d.loc[m,"p"],method="holm")[1]
        if k=="joint":
            check(len(d)==64,"joint table drift")
            np.testing.assert_allclose(d.groupby(["species","scope","group","domain"]).mass.sum(),1,atol=1e-10)
        if k=="core_membership":
            check(len(d)==8,"core membership drift")
            np.testing.assert_allclose(d.groupby("species").fraction.sum(),1)
        if k=="profiles":
            check(len(d)==128,"profile table drift")
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="GAUSSIAN_MEMBERSHIP_BRIDGE_COMPLETE",seed=SEED,h=H,coverage=Q,
      sampling_domain="union of radius 3h balls",cutoff="MC mixture density quantile within domain",
      exact_R_set_operation_replay=False,raw_climate=True,reference_splits=32,
      counts={k:len(v) for k,v in out.items()},scope="aggregate observed-cell memberships, not volume fractions; conditional exploratory rank association, no fitness or ancestry inference")
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()

