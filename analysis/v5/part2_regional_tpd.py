"""TPD on the exact final observation-level regional R4 support.
No new climate fits beyond the locked replay, no rematching or bandwidth search.
Both mean within-stratum and pooled equal-stratum mixture TV are explicit.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_regional_r4_observations as O
from analysis.v5 import v19_continuous_probability_part2 as V

OUT=O.ROOT/"part2_regional_tpd"
BASE=O.ROOT/"baseline_regional_r4_observations"
PER=2048
BOOT=399
MIN_ESS=100
H=V.H
METRICS=("TPD_overlap","TPD_dissimilarity","product_marginal_dissimilarity",
         "association_change_half_L1","joint_minus_product_dissimilarity")
MODES=("equal_stratum_observer","equal_stratum_records")
SCOPES=("mean_within_stratum","pooled_equal_stratum")

def metrics(d,p):
    # arm and density type (joint, local product of marginals)
    assert d.shape==(len(p),2,2)
    r=d/p[:,None,None]
    mass=r.mean(0)
    if not np.all(np.isfinite(mass)&(mass>0)):
        raise ValueError("nonpositive numerical integration mass")
    ess=r.sum(0)**2/np.sum(r*r,axis=0)
    a,b=r[:,0,:]/mass[0],r[:,1,:]/mass[1]
    change=b[:,0]-a[:,0];marg=b[:,1]-a[:,1]
    assoc=change-marg
    tv=.5*np.mean(abs(change));ind=.5*np.mean(abs(marg))
    ov=np.mean(np.minimum(a[:,0],b[:,0]))
    np.testing.assert_allclose(tv+ov,1,atol=1e-10)
    np.testing.assert_allclose(change,marg+assoc,atol=1e-12)
    return np.array([ov,tv,ind,.5*np.mean(abs(assoc)),tv-ind]),mass,ess

def proposals(parts,seed):
    # All eight distributions enter the importance proposal equally:
    # two arms x two weightings x joint/product marginals.
    rng=np.random.default_rng(seed);q=[]
    for arm in parts:
        for mode in (0,1):
            p=[dict(s,w=s["w"][:,[mode,1-mode]]) for s in arm]
            for independent in (False,True):
                q.append(V.draw_local(p,PER,rng,independent))
    return np.vstack(q)

def densities(parts,q):
    ng=len(parts[0])
    # group x proposal x weight mode x arm x density type
    d=np.empty((ng,len(q),2,2,2))
    for j in range(ng):
        assert parts[0][j]["block"]==parts[1][j]["block"]
        for k in (0,1):
            s=parts[k][j]
            r,m=V.local_dens(q,[s],np.array([s["block"]]))
            np.testing.assert_allclose(m,1.)
            # inherited V19 order records/observer; here observer/records
            d[j,:,:,k,:]=r[:,0,::-1,:]
    p=d.mean(axis=(0,2,3,4))
    assert np.isfinite(p).all() and (p>0).all()
    return d,p

def point_estimates(d,p):
    # Do not average TV after pooling: it answers a distinct question.
    ng=len(d)
    loc=np.empty((ng,len(METRICS)));es=[];ms=[]
    for j in range(ng):
        loc[j],mass,ess=metrics(d[j],p);es.append(ess.min());ms.extend(mass.ravel())
    pool,pm,pe=metrics(d.mean(0),p)
    result={"mean_within_stratum":loc.mean(0),"pooled_equal_stratum":pool}
    diagnostic={"local_min_ess":float(min(es)),"local_median_min_ess":float(np.median(es)),
      "local_strata_below_ess":int(np.sum(np.array(es)<MIN_ESS)),
      "local_min_mass":float(min(ms)),"local_max_mass":float(max(ms)),
      "pooled_min_ess":float(pe.min()),"pooled_min_mass":float(pm.min()),"pooled_max_mass":float(pm.max())}
    return result,diagnostic,loc

def bootstrap(d,p,blocks,loc,W,diagnostic):
    ids,inv=np.unique(blocks,return_inverse=True)
    # Precompute block sums. Multiplicity applies identically to both arms.
    by=np.zeros((len(ids),*d.shape[1:]))
    np.add.at(by,inv,d)
    n=np.bincount(inv)
    out={k:[] for k in SCOPES}
    for w in W:
        gw=w[inv];tot=gw.sum()
        if tot<=0:continue
        if diagnostic["local_strata_below_ess"]==0:
            out["mean_within_stratum"].append(gw@loc/tot)
        if diagnostic["pooled_min_ess"]>=MIN_ESS:
            a=np.tensordot(w,by,axes=1)/(w@n)
            z,_,ess=metrics(a,p)
            if ess.min()>=MIN_ESS:out["pooled_equal_stratum"].append(z)
    return {k:np.asarray(v).reshape((-1,len(METRICS))) for k,v in out.items()}

def curves(parts,meta,out):
    grid=np.linspace(-3,3,121)
    const=1/(H*np.sqrt(2*np.pi))
    for mi,mode in enumerate(MODES):
        # parts retain records/observer order from V19
        col=1-mi
        for j,t in enumerate(O.TRAITS):
            val=[]
            for arm in parts:
                a=np.stack([const*np.exp(-.5*((grid[:,None]-s["x"][None,:,j])/H)**2)@s["w"][:,col] for s in arm])
                val.append(a.mean(0))
            for x,a,b in zip(grid,*val):
                out.append(dict(**meta,weight=mode,trait=t,native_z=float(x),
                                reference_density=float(a),comparison_density=float(b),
                                signed_density_difference=float(b-a)))

def compare(sp,setting,name,f,cat,baseline,out,seed):
    lab=O.label_contrast(f,cat,name)
    g=np.array([f"{a}:{b}" for a,b in zip(f.region,f.block)])
    keep=O.local_support(f,lab,g)
    f=f.loc[keep].reset_index(drop=True);lab=lab[keep];g=g[keep]
    n=np.bincount(lab,minlength=2);blocks=f.block.nunique();strata=len(np.unique(g))
    report=min(n)>=O.MIN_TARGET and blocks>=3
    gate=min(n)>=O.MIN_TARGET and blocks>=O.MIN_BLOCKS
    meta=dict(species=sp,background=setting,contrast=name,reference_records=int(n[0]),
              comparison_records=int(n[1]),blocks=blocks,strata=strata)
    ref=baseline[(baseline.species==sp)&(baseline.background==setting)&(baseline.contrast==name)]
    if not len(f):
        assert ref.empty
        out["support"].append(dict(**meta,status="no_support",baseline_replay=True))
        return 0
    assert len(ref)==2*len(O.ENDS)
    replay=0
    for mode in MODES:
        old=ref[ref.weight==mode].set_index("endpoint").loc[list(O.ENDS)]
        assert (old.reference_records==n[0]).all() and (old.comparison_records==n[1]).all()
        assert (old.blocks==blocks).all() and (old.strata==strata).all()
        if report:
            w=O.arm_weights(f,lab,g,mode.endswith("observer"))
            y=f[O.YC].to_numpy(float)
            a=np.average(y[lab==0],axis=0,weights=w[lab==0]);b=np.average(y[lab==1],axis=0,weights=w[lab==1])
            np.testing.assert_allclose(old.reference,a,atol=1e-9,rtol=0)
            np.testing.assert_allclose(old.comparison,b,atol=1e-9,rtol=0)
            np.testing.assert_allclose(old.delta,b-a,atol=1e-9,rtol=0)
        else:
            assert old.delta.isna().all()
        replay+=len(old)
    if not report:
        out["support"].append(dict(**meta,status="insufficient_support",baseline_replay=True))
        return replay
    z=f[O.YC[:3]].to_numpy(float)
    assert np.isfinite(z).all()
    parts=V.local_parts(f,z,lab,g)
    assert len(parts[0])==len(parts[1])==strata
    bl=np.array([s["block"] for s in parts[0]])
    assert len(np.unique(bl))==blocks
    q=proposals(parts,seed);d,p=densities(parts,q)
    # Equal group-arm weighting; numerical integration only, not
    # extra observations. Keep all fixed groups, even sparse ones.
    out["support"].append(dict(**meta,status="conditional_pointwise_candidate" if gate else "descriptive_only",
        baseline_replay=True,min_reference_per_stratum=min(s["n"] for s in parts[0]),
        min_comparison_per_stratum=min(s["n"] for s in parts[1])))
    ids=np.unique(bl)
    W=np.random.default_rng(seed+200).multinomial(len(ids),np.ones(len(ids))/len(ids),size=BOOT)
    halves=[np.concatenate([np.arange(k*PER+h*PER//2,k*PER+(h+1)*PER//2) for k in range(8)]) for h in (0,1)]
    for mi,mode in enumerate(MODES):
        ds=d[:,:,mi,:,:]
        pt,diag,loc=point_estimates(ds,p)
        bs=bootstrap(ds,p,bl,loc,W,diag) if gate else {k:np.empty((0,len(METRICS))) for k in SCOPES}
        out["diagnostics"].append(dict(**meta,weight=mode,**diag))
        for scope in SCOPES:
            b=bs[scope];valid=len(b)>=.9*BOOT
            lo,hi=np.quantile(b,[.025,.975],axis=0) if valid else (np.full(len(METRICS),np.nan),)*2
            for k,m in enumerate(METRICS):
                out["tpd"].append(dict(**meta,weight=mode,aggregation=scope,metric=m,
                    estimate=float(pt[scope][k]),lo=float(lo[k]),hi=float(hi[k]),bootstrap_valid=len(b),
                    status="conditional_pointwise" if valid else "descriptive_only"))
        for h,ix in enumerate(halves):
            ph,dh,_=point_estimates(ds[:,ix],p[ix])
            for scope in SCOPES:
                for j,m in enumerate(METRICS):
                    out["mc_halves"].append(dict(**meta,weight=mode,aggregation=scope,half=h+1,metric=m,
                        estimate=float(ph[scope][j]),min_ess=dh["local_min_ess"] if scope==SCOPES[0] else dh["pooled_min_ess"]))
        print(sp,setting,name,mode,"within TV",pt[SCOPES[0]][1],"pooled TV",pt[SCOPES[1]][1],diag,flush=True)
    if setting==O.SETTINGS[0] and name=="core95_within_stability":
        curves(parts,meta,out["marginal_density"])
    return replay

def self_test():
    V.self_test();O.self_test()
    p=np.array([.5,.5])
    a=np.array([.9,.1]);b=np.array([.1,.9])
    # 2 points with proposal mass .5 each; values need not be
    # continuous densities for the exact integration identities.
    d=np.stack([np.column_stack((a,a)),np.column_stack((b,b))],axis=1)
    np.testing.assert_allclose(metrics(d,p)[0],[.2,.8,.8,0,0])
    same=np.stack([np.column_stack((a,a))]*2,axis=1)
    np.testing.assert_allclose(metrics(same,p)[0],[1,0,0,0,0])
    # Swapping arms between two strata cancels the pooled difference,
    # not the within-stratum differences.
    v,_,_=point_estimates(np.stack((d,d[:,::-1,:])),p)
    np.testing.assert_allclose([v[SCOPES[0]][1],v[SCOPES[1]][1]],[.8,0],atol=1e-12)
    print("PASS TPD overlap, signed redistribution, local-vs-pooled cancellation identities",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    raw=pd.read_csv(O.PRIVATE/"raw_targets.csv",dtype={"user_id":str})
    labels=pd.read_csv(O.PRIVATE/"raw_classified.csv")
    base=pd.read_csv(BASE/"contrasts.csv")
    assert len(raw)==84654 and not raw.duplicated(["species","raw_index"]).any()
    assert not labels.duplicated(["species","raw_index","background"]).any()
    assert len(base)==720 and not base.duplicated(["species","background","contrast","weight","endpoint"]).any()
    out={k:[] for k in ("support","tpd","diagnostics","mc_halves","marginal_density")}
    replay=0
    for i,(sp,f) in enumerate(raw.groupby("species",sort=True)):
        f=f.reset_index(drop=True)
        for j,setting in enumerate(O.SETTINGS):
            x=labels[(labels.species==sp)&(labels.background==setting)].set_index("raw_index").category
            cat=x.reindex(f.raw_index).fillna("unsupported_region").to_numpy()
            assert set(cat)<=set(O.CATEGORIES)
            for k,name in enumerate(O.COMPARISONS):
                replay+=compare(sp,setting,name,f,cat,base,out,V.SEED+1000*i+100*j+k)
    assert replay==720
    for name,rows in out.items():
        d=pd.DataFrame(rows)
        assert not set(d)&{"i","j","block","raw_index","obs_id","user_id","latitude","longitude","cell"}
        d.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",baseline_run=48310581554,
        baseline_contrast_rows_replayed=replay,raw_source_joint_records=161089,
        introduced_records=len(raw),bandwidth=H,proposals_per_component=PER,proposal_components=8,
        bootstrap=BOOT,min_importance_ESS=MIN_ESS,aggregation=SCOPES,weights=MODES,
        estimator="TPD framework, native z-scale, isotropic Gaussian KDE mixture (custom Python, not R TPD package)",
        limits="conditional block intervals, not calibrated null tests; finite-sample positive TV bias; no proof of trait dependence change, fitness or genetic selection",
        no_new_p_values=True,no_new_model_search=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
