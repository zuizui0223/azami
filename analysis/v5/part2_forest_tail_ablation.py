"""Exact heldout forest tail probabilities and paired fixed feature ablations.
Only aggregates are exported. See frozen design; exploratory after PR303.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from analysis.v5 import part2_distribution_forest_transfer as F

OUT=Path("work/submission/part2_forest_tail_ablation")
PANELS=("calendar","annual","annual_calendar","calendar_monthly",
        "annual_calendar_monthly","omit_prec","omit_srad","omit_previous_tmax")
BASE="M0_native"
FULL="annual_calendar_monthly"
PAIRS=((BASE,FULL),(BASE,"calendar"),(BASE,"annual"),
       ("calendar","annual_calendar"),("annual","annual_calendar"),
       ("calendar","calendar_monthly"),("annual_calendar",FULL),
       ("calendar_monthly",FULL),("omit_prec",FULL),("omit_srad",FULL),
       ("omit_previous_tmax",FULL))
ENDPOINTS=tuple(f"{a}_{b}" for a in ("low20","high20") for b in F.TRAITS)
ORIGINAL_COUNTS={"arvense":(40660,24353),"vulgare":(27650,24250)}

def features(annual,cal,monthly):
    return dict(calendar=cal,annual=annual,
                annual_calendar=np.column_stack([annual,cal]),
                calendar_monthly=np.column_stack([cal,monthly]),
                annual_calendar_monthly=np.column_stack([annual,cal,monthly]),
                omit_prec=np.column_stack([annual,cal,monthly[:,[1,2]]]),
                omit_srad=np.column_stack([annual,cal,monthly[:,[0,2]]]),
                omit_previous_tmax=np.column_stack([annual,cal,monthly[:,[0,1]]]))

def tails(y,q20,q80):
    return np.column_stack([y<q20,y>=q80]).astype(float)

def leaf_prob(dl,tl,events,w):
    """Exact expectation for every target leaf under held-out donor weights."""
    # Unique IDs bounded by node counts, never exported.
    k=max(int(dl.max()),int(tl.max()))+1
    mass=np.bincount(dl,weights=w,minlength=k)
    sums=np.column_stack([np.bincount(dl,weights=w*events[:,j],minlength=k)
                          for j in range(events.shape[1])])
    valid=mass[tl]>0
    out=np.broadcast_to(w@events,(len(tl),events.shape[1])).copy()
    out[valid]=sums[tl[valid]]/mass[tl[valid],None]
    return out, int((~valid).sum())

def exact_forest(xa,ya,wa,xc,ec,wc,xt,seed):
    mu,sd=xa.mean(0),xa.std(0)
    assert (sd>1e-10).all()
    a,c,t=[(x-mu)/sd for x in (xa,xc,xt)]
    rf=RandomForestRegressor(n_estimators=F.TREES,min_samples_leaf=64,
        max_features=.8,max_samples=.8,bootstrap=True,
        random_state=seed,n_jobs=2)
    rf.fit(a,F.rff(ya),sample_weight=wa*len(wa))
    p=np.zeros((len(t),ec.shape[1]))
    missed=0
    for tree in rf.estimators_:
        pp,n=leaf_prob(tree.apply(c),tree.apply(t),ec,wc)
        p+=pp;missed+=n
    p/=len(rf.estimators_)
    assert np.isfinite(p).all() and p.min()>=-1e-12 and p.max()<=1+1e-12
    assert np.max(p[:,:3]+p[:,3:])<=1+1e-12
    return np.clip(p,0,1),missed/(len(t)*len(rf.estimators_))

def group_stats(e,p,w,blocks,seed):
    """Joint paired bootstrap of observation, all model frequencies and Brier losses."""
    ids,iv=np.unique(blocks,return_inverse=True)
    mass=np.bincount(iv,weights=w)
    # Each column is one endpoint. Each method uses same target block weights.
    def aggregate(x):
        return np.column_stack([np.bincount(iv,weights=w*x[:,j],minlength=len(ids))
                                for j in range(x.shape[1])])
    rng=np.random.default_rng(seed)
    z=np.ones((1,len(ids)),int)
    if len(ids)>=8:
        z=np.vstack([z,rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=F.BOOT)])
    den=z@mass
    def means(x):return (z@aggregate(x))/den[:,None]
    obs=means(e)
    pm={k:means(v) for k,v in p.items()}
    loss={k:means((v-e)**2) for k,v in p.items()}
    return obs,pm,loss

def interval(v,j):
    if len(v)<2:return np.nan,np.nan
    return tuple(np.quantile(v[1:,j],[.025,.975]))

def summaries(e,p,users,blocks,region,native,core,old,common,valid,species,mode):
    masks=[]
    for name,arm in (("native_holdout",native),("introduced",~native)):
        masks.extend([(name,"all",arm),(name,"original_supported",arm&old),
                      (name,"extended_supported",arm&common),
                      (name,"extended_unsupported",arm&~common)])
    for k,name in ((0,"core95_inside"),(1,"core95_exterior"),(-1,"core95_unclassified")):
        masks.append(("introduced",name+"_supported",~native&(core==k)&common))
    for r in sorted(set(region[~native])):
        masks.append(("introduced","destination_"+r+"_supported",~native&(region==r)&common))
    rows,comps,counts=[],[],[]
    for arm,scope,mask in masks:
        keep=mask&valid
        n=int(keep.sum());nu=len(set(users[keep]));nb=len(np.unique(blocks[keep]))
        meta=dict(species=species,weight=mode,arm=arm,scope=scope)
        if n<32 or nu<8:
            counts.append(dict(**meta,status="insufficient_or_failed"))
            continue
        meta.update(records=n,observers=nu,blocks=nb,coverage=n/max(1,int(mask.sum())))
        counts.append(dict(**meta,status="scored"))
        w=F.weights(users[keep],mode)
        seed=F.stable_seed((species,mode,arm,scope,"tail_ablation"))
        obs,pm,loss=group_stats(e[keep],{k:v[keep] for k,v in p.items()},w,blocks[keep],seed)
        for model in p:
            gap=obs-pm[model]
            for j,ep in enumerate(ENDPOINTS):
                lo,hi=interval(gap,j)
                rows.append(dict(**meta,model=model,endpoint=ep,observed=obs[0,j],
                     predicted=pm[model][0,j],gap=gap[0,j],gap_lo=lo,gap_hi=hi,
                     brier=loss[model][0,j]))
        for base,new in PAIRS:
            oldgap=obs-pm[base];newgap=obs-pm[new]
            closure=abs(oldgap)-abs(newgap)
            gain=loss[base]-loss[new]
            shift=pm[new]-pm[base]
            for j,ep in enumerate(ENDPOINTS):
                lo,hi=interval(closure,j);blo,bhi=interval(gain,j)
                slo,shi=interval(shift,j)
                comps.append(dict(**meta,base=base,new=new,endpoint=ep,
                       base_gap=oldgap[0,j],new_gap=newgap[0,j],
                       abs_gap_reduction=closure[0,j],reduction_lo=lo,reduction_hi=hi,
                       relative_gap_reduction=(closure[0,j]/abs(oldgap[0,j])
                                               if abs(oldgap[0,j])>=.02 else np.nan),
                       brier_gain=gain[0,j],brier_gain_lo=blo,brier_gain_hi=bhi,
                       predicted_frequency_shift=shift[0,j],shift_lo=slo,shift_hi=shi))
    return rows,comps,counts

def run(species,mode):
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as clock
    sn,si=B.load("Cirsium "+species)
    assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True)
    assert f.obs_id.is_unique
    annual=f[B.CLIMATE].to_numpy(float)
    x,month,complete,_=clock.build_climate(f)
    assert complete.all(),"ORIGINAL_SEASONAL_COMPLETE_COHORT_MISMATCH"
    phase=(month+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    cal=np.column_stack([np.sin(phase),np.cos(phase)])
    monthly=x[np.arange(len(x)),month]
    panels=features(annual,cal,monthly)
    assert tuple(panels)==PANELS and all(np.isfinite(v).all() for v in panels.values())
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.to_numpy()=="native"
    users=f.user_id.astype(str).to_numpy()
    blocks=B.R.block(f)
    region=np.asarray(B.R.region(f)).astype(str)
    core=f.core95.to_numpy()
    q20,q80=np.quantile(y[native],[.2,.8],axis=0)
    e=tails(y,q20,q80)
    n=len(f);old=np.zeros(n,bool);common=old.copy();valid=old.copy()
    p={k:np.full((n,6),np.nan) for k in (BASE,)+PANELS}
    support=[];fallback=[]
    folds=0
    for g,h,a,b,t in F.split_masks(native,blocks,users):
        if not t.any():continue
        assert min(a.sum(),b.sum())>=256
        folds+=1
        gates={}
        for name,v in panels.items():
            flag,cut,ref=F.support_gate(v[a],v[b],v[t],blocks[a],blocks[b])
            gates[name]=flag
            support.append(dict(species=species,weight=mode,geo_fold=g,observer_half=h,
                       panel=name,threshold=cut,reference_count=ref,target_count=int(t.sum()),
                       supported_count=int(flag.sum())))
        old[t]=gates["calendar"]&gates["annual_calendar"]&gates[FULL]
        common[t]=np.logical_and.reduce(list(gates.values()))
        valid[t]=True
        wa,wb=F.weights(users[a],mode),F.weights(users[b],mode)
        p[BASE][t]=wb@e[b]
        seed=F.stable_seed((species,g,h))
        for name,v in panels.items():
            p[name][t],missing=exact_forest(v[a],y[a],wa,v[b],e[b],wb,v[t],seed)
            fallback.append(dict(species=species,weight=mode,geo_fold=g,
                                 observer_half=h,panel=name,empty_leaf_fraction=missing))
        print(species,mode,"completed fold",g,h,flush=True)
    assert valid.all() and folds==8
    assert (int((old&native).sum()),int((old&~native).sum()))==ORIGINAL_COUNTS[species]
    assert not (common&~old).any()
    assert all(np.isfinite(v).all() for v in p.values())
    rows,comps,counts=summaries(e,p,users,blocks,region,native,core,old,common,valid,species,mode)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (("tail_predictions",rows),("paired_comparisons",comps),
                      ("groups",counts),("support",support),("fallback",fallback)):
        pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False)
    summary=dict(species=species,weight=mode,records=n,folds=folds,
        original_native_supported=int((native&old).sum()),
        original_introduced_supported=int((~native&old).sum()),
        extended_native_supported=int((native&common).sum()),
        extended_introduced_supported=int((~native&common).sum()),
        panels=PANELS,endpoints=ENDPOINTS,bootstrap=F.BOOT,
        scope="exploratory exact tail probability comparisons, no causal attribution")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)

def self_test():
    events=np.array([[1,0],[0,1],[1,1]],float)
    w=np.array([.2,.3,.5])
    p,n=leaf_prob(np.array([1,1,4]),np.array([1,4,7,1]),events,w)
    np.testing.assert_allclose(p,[[.4,.6],[1,1],[.7,.8],[.4,.6]])
    assert n==1
    rng=np.random.default_rng(F.SEED);n=1200
    a=rng.normal(size=(n,2));c=rng.normal(size=(n,2));t=rng.normal(size=(n,2))
    ya=np.column_stack([a[:,0],a[:,1],a[:,0]*a[:,1]])
    yc=np.column_stack([c[:,0],c[:,1],c[:,0]*c[:,1]])
    ec=tails(yc,np.full(3,-.8),np.full(3,.8));w=np.full(n,1/n)
    p,miss=exact_forest(a,ya,w,c,ec,w,t,77)
    p2,miss2=exact_forest(a,ya,w,c,ec,w,t,77)
    np.testing.assert_array_equal(p,p2);assert miss==miss2
    e=tails(np.column_stack([t[:,0],t[:,1],t[:,0]*t[:,1]]),np.full(3,-.8),np.full(3,.8))
    q=np.broadcast_to(w@ec,p.shape)
    obs,pm,loss=group_stats(e,{"p":p,"q":q},w,np.arange(n)%12,1)
    np.testing.assert_allclose(obs[0],w@e)
    np.testing.assert_allclose(pm["p"][0],w@p)
    np.testing.assert_allclose(loss["p"][0],w@((p-e)**2))
    assert len(obs)==F.BOOT+1
    z=features(np.ones((3,5)),np.ones((3,2)),np.ones((3,3)))
    assert tuple(z)==PANELS and [v.shape[1] for v in z.values()]==[2,5,7,5,10,9,9,9]
    print("PASS: exact weighted leaf, fallback, deterministic forest, paired block bootstrap, fixed panels")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--species",choices=tuple(F.COUNTS))
    parser.add_argument("--weight",choices=F.WEIGHTS)
    parser.add_argument("--self-test",action="store_true")
    a=parser.parse_args()
    if a.self_test:self_test()
    elif a.species and a.weight:run(a.species,a.weight)
    else:parser.error("--species and --weight required")
