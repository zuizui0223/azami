"""Fixed fourteen-variable reciprocal distribution forest driver screen.
Original observation medians; aggregate-only outputs. All ablations share
donor rows and evaluation support. No causal importance or new threshold.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path("work/submission")
OUT=ROOT/"part2_rf_driver_screen"
FEATURES=("bio1","bio4","bio12","bio15","annual_rsds","calendar_sin","calendar_cos",
          "month_prec","month_srad","previous_tmax","soil_ph","soil_clay","crop_fraction","built_fraction")
GROUPS={"thermal":(0,1,9),"water":(2,3,7),"radiation":(4,8),"calendar":(5,6),
        "soil":(10,11),"land_use":(12,13)}
PANELS={"full14":tuple(range(14)),"climate10":tuple(range(10))}
PANELS.update({"omit_group_"+k:tuple(i for i in range(14) if i not in v) for k,v in GROUPS.items()})
PANELS.update({"omit_"+FEATURES[i]:tuple(j for j in range(14) if j!=i) for i in range(14) if i not in (5,6)})
assert len(PANELS)==len(set(PANELS.values()))==20
TRAITS=("angle","chroma","outline")
STATES=np.array(list(np.ndindex(3,3,3)))
PROJ=np.column_stack([(STATES[:,j]==k).astype(float) for k in (0,2) for j in range(3)])
ENDPOINTS=tuple(f"{a}_{b}" for a in ("mean","variance","low20","high20","conditional_variance","conditional_mean_variance") for b in TRAITS)
SCORE_NAMES=tuple(f"{a}_{b}" for a in ("tail_low_brier","tail_high_brier","mean_mse","second_moment_mse") for b in TRAITS)+("joint27_brier",)
CELLS=("NN","NI","IN","II") # source first, target second
GRID_SHA="239f2507cfe881b78d14ce5a77cc6c7e8d25caed40380eb5ca800d5584b40caa"
PRIOR_NATIVE={"arvense":(39195,21057),"vulgare":(26900,19913)}
PRIOR_BILATERAL={"arvense":(29684,21008),"vulgare":(22222,19761)}
COMPLETE={"arvense":(45875,40577),"vulgare":(30560,44068)}
EPS=1e-9


def payload(y,lo,hi):
    y=np.asarray(y,float)
    assert y.ndim==2 and y.shape[1]==3 and np.isfinite(y).all()
    state=np.where(y<lo,0,np.where(y>=hi,2,1))
    j=np.ravel_multi_index(state.T,(3,3,3))
    return np.column_stack([np.eye(27)[j],y,y*y])


def check_payload(p):
    assert p.ndim==2 and p.shape[1]==33 and np.isfinite(p).all()
    assert p[:,:27].min()>=-EPS and p[:,:27].max()<=1+EPS
    np.testing.assert_allclose(p[:,:27].sum(1),1,atol=EPS,rtol=0)
    assert np.min(p[:,30:33]-p[:,27:30]**2)>=-EPS


def leaf_average(donor_leaf,target_leaf,z,w):
    n=max(int(donor_leaf.max()),int(target_leaf.max()))+1
    mass=np.bincount(donor_leaf,weights=w,minlength=n)
    sums=np.column_stack([np.bincount(donor_leaf,weights=w*z[:,j],minlength=n) for j in range(z.shape[1])])
    good=mass[target_leaf]>0
    out=np.broadcast_to(w@z,(len(target_leaf),z.shape[1])).copy()
    out[good]=sums[target_leaf[good]]/mass[target_leaf[good],None]
    return out,int((~good).sum())


def forest(xa,ya,wa,xb,zb,wb,xt,seed,F):
    from sklearn.ensemble import RandomForestRegressor
    mu,sd=xa.mean(0),xa.std(0)
    assert np.isfinite(sd).all() and (sd>1e-10).all()
    a,b,t=[(v-mu)/sd for v in (xa,xb,xt)]
    rf=RandomForestRegressor(n_estimators=F.TREES,min_samples_leaf=64,
        max_features=.8,max_samples=.8,bootstrap=True,random_state=seed,n_jobs=2)
    rf.fit(a,F.rff(ya),sample_weight=wa*len(wa))
    p=np.zeros((len(t),33));miss=0
    for tree in rf.estimators_:
        q,n=leaf_average(tree.apply(b),tree.apply(t),zb,wb)
        p+=q;miss+=n
    p/=len(rf.estimators_)
    check_payload(p)
    return p,miss/(len(t)*len(rf.estimators_))


def draws_for(arm,blocks,seed,nboot=399):
    """Union blocks, synchronized across arms/models; no sparse-arm intervals."""
    ids,iv=np.unique(blocks,return_inverse=True)
    z=np.ones((1,len(ids)),int)
    if min(len(np.unique(iv[arm])),len(np.unique(iv[~arm])))>=8:
        zz=np.random.default_rng(seed).multinomial(len(ids),np.ones(len(ids))/len(ids),size=nboot)
        present=[np.bincount(iv[a],minlength=len(ids))>0 for a in (arm,~arm)]
        if all((zz@v.astype(int)>0).all() for v in present):z=np.vstack([z,zz])
    return iv,z


def avg_draws(x,w,iv,z):
    mass=np.bincount(iv,weights=w,minlength=z.shape[1])
    den=z@mass;assert (den>0).all()
    v=np.column_stack([np.bincount(iv,weights=w*x[:,j],minlength=z.shape[1]) for j in range(x.shape[1])])
    return (z@v)/den[:,None]


def moments(p,conditional_square):
    # Exactly integrate E[Y²], rather than averaging fitted conditional variances
    # and calling that the marginal variance.
    m=p[:,27:30];s=p[:,30:33];tail=p[:,:27]@PROJ
    v=s-m*m;within=s-conditional_square;between=conditional_square-m*m
    np.testing.assert_allclose(v,within+between,atol=EPS,rtol=0)
    assert min(v.min(),within.min(),between.min())>=-EPS
    return np.column_stack([m,v,tail,within,between])


def cell_summary(p,y,w,iv,z):
    check_payload(p);check_payload(y)
    pt=p[:,:27]@PROJ;yt=y[:,:27]@PROJ
    loss=np.column_stack([(pt-yt)**2,(p[:,27:30]-y[:,27:30])**2,
                          (p[:,30:33]-y[:,30:33])**2,np.sum((p[:,:27]-y[:,:27])**2,axis=1)])
    a=avg_draws(np.column_stack([p,p[:,27:30]**2,loss]),w,iv,z)
    return {"mom":moments(a[:,:33],a[:,33:36]),"states":a[:,:27],"loss":a[:,36:]}


def analyze(p,truth,native,users,blocks,z,iv,weight_fn,mode):
    # The same target weights and resamples in all four cells and all models.
    out={};obs={}
    for target,k in (("N",native),("I",~native)):
        w=weight_fn(users[k],mode)
        y=truth[k]
        obs[target]=cell_summary(y,y,w,iv[k],z)
        for source in ("N","I"):
            out[source+target]=cell_summary(p[source][k],y,w,iv[k],z)
    return out,obs


def interval(v):
    return (float(np.quantile(v[1:],.025)),float(np.quantile(v[1:],.975))) if len(v)>1 else (None,None)


def put(r,k,v):
    assert np.isfinite(v).all()
    lo,hi=interval(v)
    r.update({k:float(v[0]),k+"_lo":lo,k+"_hi":hi})


def contrasts(c,o):
    nn,ni,inn,ii=[c[k]["mom"][:,:12] for k in CELLS]
    obs=o["I"]["mom"][:,:12]-o["N"]["mom"][:,:12]
    en=ni-nn;ei=ii-inn;own=ii-nn;dn=inn-nn;di=ii-ni;j=ei-en
    np.testing.assert_allclose(j,di-dn,atol=EPS,rtol=0)
    np.testing.assert_allclose(own,(en+ei+dn+di)/2,atol=EPS,rtol=0)
    return dict(observed_gap=obs,native_response=en,introduced_response=ei,own_response=own,
        source_model_N=dn,source_model_I=di,J=j,native_residual=obs-en,own_residual=obs-own)


def joint_contrasts(c,o):
    n,i,b,d=[c[k]["states"] for k in CELLS];obs=o["I"]["states"]-o["N"]["states"]
    tv=lambda x:.5*np.abs(x).sum(1)
    return dict(observed_TV=tv(obs),native_TV=tv(i-n),introduced_TV=tv(d-b),own_TV=tv(d-n),
                native_joint_gap=tv(obs-(i-n)),own_joint_gap=tv(obs-(d-n)),
                joint_interaction_TV=tv((d-b)-(i-n)))


def output_model(meta,model,c,o,full,fullc,fulljoint,rows):
    con=contrasts(c,o);joint=joint_contrasts(c,o)
    for cell in CELLS:
        v=c[cell];target=cell[-1]
        for j,ep in enumerate(ENDPOINTS):
            r=dict(**meta,model=model,cell=cell,endpoint=ep)
            put(r,"predicted",v["mom"][:,j])
            # Within-/between-conditional components are model-implied, not observed.
            if j<12:put(r,"observed",o[target]["mom"][:,j])
            rows["cells"].append(r)
        for j,ep in enumerate(SCORE_NAMES):
            r=dict(**meta,model=model,cell=cell,endpoint=ep)
            put(r,"loss",v["loss"][:,j])
            put(r,"gain_full_over_model",v["loss"][:,j]-full[cell]["loss"][:,j])
            rows["scores"].append(r)
        for j in range(27):
            rows["states"].append(dict(**meta,model=model,cell=cell,state=j,
                predicted=float(v["states"][0,j]),observed=float(o[target]["states"][0,j])))
    for j,ep in enumerate(ENDPOINTS[:12]):
        r=dict(**meta,model=model,endpoint=ep)
        for k,v in con.items():put(r,k,v[:,j])
        rows["contrasts"].append(r)
        r=dict(**meta,model=model,endpoint=ep)
        for k in ("native_response","own_response","J"):
            put(r,"full_minus_model_"+k,(fullc[k]-con[k])[:,j])
        for k in ("native_residual","own_residual"):
            put(r,"abs_gap_reduction_full_vs_model_"+k,(np.abs(con[k])-np.abs(fullc[k]))[:,j])
        rows["ablation"].append(r)
    r=dict(**meta,model=model)
    for k,v in joint.items():put(r,k,v)
    for k in ("native_joint_gap","own_joint_gap"):
        put(r,"gap_reduction_full_vs_model_"+k,joint[k]-fulljoint[k])
    rows["joint"].append(r)


def prepare_folds(x,orig,complete,native,blocks,users,F,R,species):
    """Gate once on original and full complete-case features, not each ablation."""
    folds=[];support=[];pn=np.zeros(len(x),bool);pb=pn.copy();common=pn.copy();seen=np.zeros(len(x),int)
    def pair(mask):return (int((mask&native).sum()),int((mask&~native).sum()))
    for z1,z2 in zip(F.split_masks(native,blocks,users),F.split_masks(~native,blocks,users),strict=True):
        g,h,an,bn,t=z1;g2,h2,ai,bi,t2=z2
        assert (g,h)==(g2,h2) and np.array_equal(t,t2)
        seen[t]+=1
        if not t.any():continue
        oldn=R.support_all(orig,an,bn,t,blocks);oldi=R.support_all(orig,ai,bi,t,blocks)
        pn[t]=oldn;pb[t]=oldn&oldi
        a,b,c,d=[m&complete for m in (an,bn,ai,bi)]
        tt=np.flatnonzero(t&complete)
        if min(a.sum(),b.sum(),c.sum(),d.sum())<256 or not len(tt):
            support.append(dict(geo_fold=g,observer_half=h,status="insufficient_complete_donors_or_targets"));continue
        target=np.zeros(len(t),bool);target[tt]=True
        flag=pb[tt].copy()
        for s,aa,bb in (("N",a,b),("I",c,d)):
            for name,columns in (("full14",PANELS["full14"]),("climate10",PANELS["climate10"])):
                v=x[:,columns]
                ok,cut,ref=F.support_gate(v[aa],v[bb],v[tt],blocks[aa],blocks[bb])
                flag&=ok
                support.append(dict(geo_fold=g,observer_half=h,source=s,panel=name,status="gate_scored",
                    structure=int(aa.sum()),calibration=int(bb.sum()),complete_targets=len(tt),supported=int(ok.sum()),threshold=cut,reference_count=ref))
        tt=tt[flag];common[tt]=True
        support.append(dict(geo_fold=g,observer_half=h,status="common_support",common_targets=len(tt)))
        if len(tt):folds.append((g,h,a,b,c,d,tt))
    assert np.all(seen==1)
    assert pair(pn)==PRIOR_NATIVE[species] and pair(pb)==PRIOR_BILATERAL[species],(pair(pn),pair(pb))
    assert not (common&~(complete&pb)).any()
    for k in (native,~native):
        assert (common&k).sum()>=32 and len(set(users[common&k]))>=8,"insufficient fixed bilateral support"
    return folds,support,common,dict(original_native_support=pair(pn),original_bilateral_support=pair(pb),complete=pair(complete),new_common=pair(common))


def fit_panel(name,x,y,z,folds,common,users,F,species,mode):
    # Store only predictions for fixed common rows, no raw export.
    ids=np.flatnonzero(common);index=np.full(len(x),-1,int);index[ids]=np.arange(len(ids))
    p={k:np.full((len(ids),33),np.nan) for k in ("N","I")};fallback=[]
    for g,h,an,bn,ai,bi,tt in folds:
        ii=index[tt];assert (ii>=0).all()
        for s,a,b in (("N",an,bn),("I",ai,bi)):
            wa,wb=F.weights(users[a],mode),F.weights(users[b],mode)
            if name=="M0":
                pp=np.broadcast_to(wb@z[b],(len(tt),33));miss=0.
            else:
                v=x[:,PANELS[name]]
                pp,miss=forest(v[a],y[a],wa,v[b],z[b],wb,v[tt],F.stable_seed((species,g,h)),F)
            p[s][ii]=pp
            fallback.append(dict(model=name,source=s,geo_fold=g,observer_half=h,targets=len(tt),empty_leaf_fraction=miss))
    for v in p.values():check_payload(v)
    return p,fallback


def self_test():
    # Distribution moments, donor leaf weighting, exact variance partition,
    # four-cell J, paired ablation, and synchronized target bootstrap.
    class Fixture:
        TREES=4
        @staticmethod
        def rff(y):
            return np.column_stack([np.cos(y),np.sin(y)])
    rng=np.random.default_rng(182);n=640
    x=rng.normal(size=(n,14));y=rng.normal(size=(n,3))
    y[:,0]+=x[:,0];y[:,1]*=np.where(x[:,2]>0,2.,.5)
    q20,q80=np.quantile(y[:320],[.2,.8],axis=0);z=payload(y,q20,q80)
    np.testing.assert_array_equal(z[:,:27]@PROJ,np.column_stack([y<q20,y>=q80]))
    a=np.arange(200);b=np.arange(200,400);t=np.arange(400,n)
    w=np.ones(len(a))/len(a)
    p,miss=forest(x[a],y[a],w,x[b],z[b],w,x[t],18,Fixture)
    p2,miss2=forest(x[a],y[a],w,x[b],z[b],w,x[t],18,Fixture)
    np.testing.assert_array_equal(p,p2);assert miss==miss2
    pp,k=leaf_average(np.array([1,1,2]),np.array([1,3]),z[:3],np.array([.2,.3,.5]))
    np.testing.assert_allclose(pp[0],(.2*z[0]+.3*z[1])/.5)
    np.testing.assert_allclose(pp[1],np.array([.2,.3,.5])@z[:3]);assert k==1
    native=np.arange(len(t))<len(t)//2;users=np.array(["u"+str(i//2) for i in range(len(t))])
    blocks=np.arange(len(t))%12;iv,draw=draws_for(native,blocks,11,39);assert len(draw)==40
    def wf(u,mode):return np.ones(len(u))/len(u)
    cells,obs=analyze({"N":p,"I":z[t]},z[t],native,users,blocks,draw,iv,wf,"record")
    con=contrasts(cells,obs);j=joint_contrasts(cells,obs)
    np.testing.assert_allclose(cells["NN"]["mom"][0,:3],p[native,27:30].mean(0))
    np.testing.assert_allclose(cells["NN"]["mom"][0,3:6],p[native,30:33].mean(0)-p[native,27:30].mean(0)**2)
    rows={k:[] for k in ("cells","scores","states","contrasts","ablation","joint")}
    output_model({}, "full14", cells,obs,cells,con,j,rows)
    assert len(rows["states"])==108 and len(rows["contrasts"])==12 and len(rows["scores"])==4*len(SCORE_NAMES)
    assert all(abs(v["abs_gap_reduction_full_vs_model_native_residual"])<EPS for v in rows["ablation"])
    print("PASS 20 unique feature panels, exact leaf joint states and moments, four-cell interactions, paired bootstrap and score identities",flush=True)


def run(species,mode):
    from analysis.v5 import part2_distribution_forest_transfer as F
    from analysis.v5 import part2_forest_tail_ablation as A
    from analysis.v5 import part2_forest_reciprocal as R
    from analysis.v5 import part2_forest_public_environment as P
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as C
    grids,receipt=P.verify();assert receipt["grid_sha256"]==GRID_SHA
    assert tuple(B.CLIMATE)==("chelsa_bio01","chelsa_bio04","chelsa_bio12","chelsa_bio15","chelsa_rsds_mean")
    sn,si=B.load("Cirsium "+species);assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    annual=f[B.CLIMATE].to_numpy(float);mcl,month,eligible,_=C.build_climate(f);assert eligible.all()
    phase=(month+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    orig=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),mcl[np.arange(len(mcl)),month])
    assert tuple(orig)==A.PANELS
    environment=P.assign(f.latitude.to_numpy(),f.longitude.to_numpy(),grids)
    x=np.column_stack([orig[A.FULL],environment]);assert x.shape==(len(f),14)
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.eq("native").to_numpy();users=f.user_id.astype(str).to_numpy();blocks=B.R.block(f)
    complete=np.isfinite(x).all(1)
    assert (int((complete&native).sum()),int((complete&~native).sum()))==COMPLETE[species]
    z=payload(y,*np.quantile(y[native],[.2,.8],axis=0))
    np.testing.assert_array_equal(z[:,:27]@PROJ,A.tails(y,*np.quantile(y[native],[.2,.8],axis=0)))
    folds,support,common,counts=prepare_folds(x,orig,complete,native,blocks,users,F,R,species)
    print(json.dumps(counts),flush=True)
    u=users[common];b=blocks[common];n=native[common];truth=z[common]
    iv,draw=draws_for(n,b,F.stable_seed((species,mode,"driver_screen")))
    rows={k:[] for k in ("cells","scores","states","contrasts","ablation","joint")}
    meta=dict(species=species,weight=mode,native_records=int(n.sum()),introduced_records=int((~n).sum()),bootstrap_draws=len(draw)-1)
    fall=[]
    for name in tuple(PANELS)+("M0",):
        p,ff=fit_panel(name,x,y,z,folds,common,users,F,species,mode);fall+=ff
        c,o=analyze(p,truth,n,u,b,draw,iv,F.weights,mode)
        if name=="full14":full=c;fullc=contrasts(full,o);fulljoint=joint_contrasts(full,o)
        output_model(meta,name,c,o,full,fullc,fulljoint,rows)
        del p
        print(species,mode,name,"scored",flush=True)
    # Aggregate only: no raw data arrays, IDs, coordinates, or individual predictions.
    OUT.mkdir(parents=True,exist_ok=True)
    for key,v in rows.items():pd.DataFrame(v).to_csv(OUT/(key+".csv"),index=False)
    pd.DataFrame(support).to_csv(OUT/"support.csv",index=False)
    pd.DataFrame(fall).to_csv(OUT/"fallback.csv",index=False)
    rec=dict(status="COMPLETE_RF_DRIVER_SCREEN",species=species,weight=mode,original_records=len(f),
        counts=counts,features=FEATURES,groups=GROUPS,panels=PANELS,bootstrap_draws=len(draw)-1,
        grid_sha256=GRID_SHA,rows={k:len(v) for k,v in rows.items()},aggregate_only=True,common_head_outcome=False)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n");print(json.dumps(rec),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--species",choices=("arvense","vulgare"));p.add_argument("--weight",choices=("record","observer"));a=p.parse_args()
    if a.self_test:self_test()
    elif a.species and a.weight:run(a.species,a.weight)
    else:p.error("species and weight required")
