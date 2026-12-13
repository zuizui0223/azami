"""Fixed complete-case nonclimatic extension of exact tail probability transfer."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_forest_tail_ablation as A
from analysis.v5 import part2_forest_public_environment as P

OUT=Path("work/submission/part2_forest_environment_extension")
BASE=A.BASE
CLIMATE=A.FULL
SOIL="climate_soil"
LAND="climate_land"
BOTH="climate_soil_land"
PANELS=(CLIMATE,SOIL,LAND,BOTH)
PAIRS=tuple((BASE,k) for k in PANELS)+((CLIMATE,SOIL),(CLIMATE,LAND),(CLIMATE,BOTH),(SOIL,BOTH),(LAND,BOTH))
ENDPOINTS=A.ENDPOINTS
PRIOR_COUNTS={"arvense":(39195,21057),"vulgare":(26900,19913)}

def features(climate,environment):
    assert climate.shape[1]==10 and environment.shape[1]==4 and len(climate)==len(environment)
    return {CLIMATE:climate,SOIL:np.column_stack([climate,environment[:,:2]]),
            LAND:np.column_stack([climate,environment[:,2:]]),BOTH:np.column_stack([climate,environment])}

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
        obs,pm,loss=A.group_stats(e[keep],{k:v[keep] for k,v in p.items()},w,blocks[keep],seed)
        for model in p:
            gap=obs-pm[model]
            for j,ep in enumerate(ENDPOINTS):
                lo,hi=A.interval(gap,j)
                rows.append(dict(**meta,model=model,endpoint=ep,observed=obs[0,j],
                     predicted=pm[model][0,j],gap=gap[0,j],gap_lo=lo,gap_hi=hi,
                     brier=loss[model][0,j]))
        for base,new in PAIRS:
            oldgap=obs-pm[base];newgap=obs-pm[new]
            closure=abs(oldgap)-abs(newgap)
            gain=loss[base]-loss[new]
            shift=pm[new]-pm[base]
            for j,ep in enumerate(ENDPOINTS):
                lo,hi=A.interval(closure,j);blo,bhi=A.interval(gain,j)
                slo,shi=A.interval(shift,j)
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
    grids,receipt=P.verify()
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
    original=A.features(annual,cal,monthly)
    assert tuple(original)==A.PANELS and all(np.isfinite(v).all() for v in original.values())
    environment=P.assign(f.latitude.to_numpy(),f.longitude.to_numpy(),grids)
    complete=np.isfinite(environment).all(1)
    panels=features(original[A.FULL],environment)
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.to_numpy()=="native"
    users=f.user_id.astype(str).to_numpy()
    blocks=B.R.block(f)
    region=np.asarray(B.R.region(f)).astype(str)
    core=f.core95.to_numpy()
    q20,q80=np.quantile(y[native],[.2,.8],axis=0)
    e=A.tails(y,q20,q80)
    n=len(f)
    old=np.zeros(n,bool);prev3=old.copy();common=old.copy();valid=old.copy()
    p={k:np.full((n,6),np.nan) for k in (BASE,)+PANELS}
    support=[];fallback=[];folds=[];replayed=0
    for g,h,a,b,t in F.split_masks(native,blocks,users):
        if not t.any():continue
        assert min(a.sum(),b.sum())>=256
        replayed+=1
        gates={}
        for name,v in original.items():
            flag,cut,ref=F.support_gate(v[a],v[b],v[t],blocks[a],blocks[b])
            gates[name]=flag
            support.append(dict(species=species,weight=mode,geo_fold=g,observer_half=h,
                     stage="original_replay",panel=name,threshold=cut,reference_count=ref,
                     target_count=int(t.sum()),supported_count=int(flag.sum())))
        prev3[t]=gates["calendar"]&gates["annual_calendar"]&gates[A.FULL]
        old[t]=np.logical_and.reduce(list(gates.values()))
        a,b,t=a&complete,b&complete,t&complete
        rec=dict(species=species,weight=mode,geo_fold=g,observer_half=h,
                 structure_native=int(a.sum()),donor_native=int(b.sum()),complete_target=int(t.sum()))
        if min(a.sum(),b.sum())<256 or not t.any():
            folds.append(dict(**rec,status="insufficient_complete_records"));continue
        newgates={}
        try:
            for name,v in panels.items():
                flag,cut,ref=F.support_gate(v[a],v[b],v[t],blocks[a],blocks[b])
                newgates[name]=flag
                support.append(dict(species=species,weight=mode,geo_fold=g,observer_half=h,
                     stage="complete_case",panel=name,threshold=cut,reference_count=ref,
                     target_count=int(t.sum()),supported_count=int(flag.sum())))
        except ValueError as exc:
            folds.append(dict(**rec,status="support_gate_failed",reason=str(exc)));continue
        common[t]=old[t]&np.logical_and.reduce(list(newgates.values()))
        wa,wb=F.weights(users[a],mode),F.weights(users[b],mode)
        p[BASE][t]=wb@e[b]
        seed=F.stable_seed((species,g,h))
        for name,v in panels.items():
            p[name][t],missing=A.exact_forest(v[a],y[a],wa,v[b],e[b],wb,v[t],seed)
            fallback.append(dict(species=species,weight=mode,geo_fold=g,observer_half=h,
                                 panel=name,empty_leaf_fraction=missing))
        valid[t]=True
        folds.append(dict(**rec,status="scored",common_target=int(common[t].sum())))
        print(species,mode,"completed complete-case fold",g,h,flush=True)
    assert replayed==8
    def count_pair(mask):
        return (int((mask&native).sum()),int((mask&~native).sum()))
    assert count_pair(prev3)==A.ORIGINAL_COUNTS[species]
    assert count_pair(old)==PRIOR_COUNTS[species]
    assert not (common&~(old&valid&complete)).any()
    assert all(np.isfinite(v[valid]).all() for v in p.values())
    assert valid.any(),"NO_VALID_COMPLETE_CASE_FOLDS"
    rows,comps,counts=summaries(e,p,users,blocks,region,native,core,old,common,valid,species,mode)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (("tail_predictions",rows),("paired_comparisons",comps),
                      ("groups",counts),("support",support),("fallback",fallback),("folds",folds)):
        pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False)
    summary=dict(species=species,weight=mode,records=n,replayed_folds=replayed,
        original_native_introduced=count_pair(np.ones(n,bool)),
        original_three_panel_supported=count_pair(prev3),original_eight_panel_supported=count_pair(old),
        soil_complete=count_pair(np.isfinite(environment[:,:2]).all(1)),
        land_complete=count_pair(np.isfinite(environment[:,2:]).all(1)),
        all_four_environment_complete=count_pair(complete),complete_and_original_supported=count_pair(complete&old),
        scored_complete=count_pair(valid),extended_common_supported=count_pair(common),
        complete_unscored=count_pair(complete&~valid),panels=PANELS,endpoints=ENDPOINTS,
        bootstrap=F.BOOT,scope="exploratory, exact tail probabilities on identical complete-case support; no causal attribution")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    (OUT/"public_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(summary),flush=True)

def self_test():
    A.self_test()
    a=np.arange(40,dtype=float).reshape(4,10);b=np.arange(16,dtype=float).reshape(4,4)
    out=features(a,b)
    assert tuple(out)==PANELS and [v.shape[1] for v in out.values()]==[10,12,12,14]
    np.testing.assert_array_equal(out[BOTH][:,:10],a)
    np.testing.assert_array_equal(out[BOTH][:,10:],b)
    grids=np.zeros((4,360,720));grids[:,0,0]=np.arange(4)
    grids[:,180,360]=np.arange(4)+7
    grids[:,10,0]=np.nan
    z=P.assign([89.8,0,85,91,np.nan],[-179.8,0,-179.8,0,0],grids)
    np.testing.assert_array_equal(z[:2],np.array([np.arange(4),np.arange(4)+7]))
    assert np.isnan(z[2:]).all()
    # Exercise all fixed pair comparisons on synthetic probability arrays.
    rng=np.random.default_rng(44);n=192
    native=np.arange(n)%2==0;blocks=np.arange(n)%19
    e=np.column_stack([np.arange(n)%7==j for j in range(6)]).astype(float)
    p={k:rng.uniform(.05,.4,(n,6)) for k in (BASE,)+PANELS}
    good=np.ones(n,bool);good[:20]=False
    rows,comps,counts=summaries(e,p,np.arange(n).astype(str),blocks,
        np.repeat("test",n),native,np.zeros(n,int),np.ones(n,bool),good,good,"synthetic","record")
    assert rows and comps and counts
    for d in comps:
        assert abs(d["abs_gap_reduction"]-(abs(d["base_gap"])-abs(d["new_gap"])))<1e-12
    print("PASS: static features, grid assignment and all fixed pair summaries")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--species",choices=tuple(F.COUNTS))
    parser.add_argument("--weight",choices=F.WEIGHTS)
    parser.add_argument("--self-test",action="store_true")
    a=parser.parse_args()
    if a.self_test:self_test()
    elif a.species and a.weight:run(a.species,a.weight)
    else:parser.error("--species and --weight required")
