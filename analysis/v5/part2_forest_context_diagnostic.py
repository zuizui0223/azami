"""Replay exact native-only forests; whole-arm gated policy and context scores.
No new predictors, fitting choices, private exports or causal interpretation.
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_forest_tail_ablation as A
from analysis.v5 import part2_forest_public_environment as P
from analysis.v5 import part2_forest_environment_extension as E

BASE,CLIMATE,SOIL,LAND,BOTH=E.BASE,E.CLIMATE,E.SOIL,E.LAND,E.BOTH
PANELS,ENDPOINTS,PRIOR_COUNTS=E.PANELS,E.ENDPOINTS,E.PRIOR_COUNTS
OUT=Path("work/submission/part2_forest_context_diagnostic")
REF=Path("work/submission/temp/forest_extension_reference.zip")
PINS={
 ("arvense","record"):"8cf698c4205a0217096f136cad86e6518aecd1c76d0bc200eaed63bd8b2ccb51",
 ("arvense","observer"):"1ce79e5950f2bfb62597fe2bbcd460758c638a61fef4fd0a3e6d1872cc825d16",
 ("vulgare","record"):"a6bb849b7dfd536bd474767fae8ad71dc7c304d1e66944d2985d2d01412f8df3",
 ("vulgare","observer"):"429b7859aa9ad831fef2f9bb6da209151ccab0867bdfad520667ac50850a506f"}
EXT=(SOIL,LAND,BOTH)
POLICY=(BASE,CLIMATE)+EXT
PAIRS=tuple((BASE,k) for k in POLICY[1:])+tuple((CLIMATE,k) for k in EXT)
GRAINS=((5.,False),(1.,False),(.5,False),(.5,True))

def replay_reference(species,mode,rows,comps,counts,support,folds,receipt,prev3,old,common,valid):
    assert hashlib.sha256(REF.read_bytes()).hexdigest()==PINS[(species,mode)]
    keys=["species","weight","arm","scope"]
    err=0.;nrows=0;checks=0
    with ZipFile(REF) as z:
        assert z.testzip() is None
        ref=json.loads(z.read("summary.json"))
        assert json.loads(z.read("public_source_receipt.json"))==receipt
        for k,v in (("original_three_panel_supported",prev3),("original_eight_panel_supported",old),
                    ("extended_common_supported",common),("scored_complete",valid)):
            assert tuple(ref[k])==tuple(v),(k,ref[k],v)
        specs=[
            ("tail_predictions.csv",rows,keys+["model","endpoint"],
             ["records","observers","blocks","coverage","observed","predicted","gap","brier"]),
            ("paired_comparisons.csv",comps,keys+["base","new","endpoint"],
             ["base_gap","new_gap","abs_gap_reduction","brier_gain","predicted_frequency_shift"]),
            ("groups.csv",counts,keys,["records","observers","blocks","coverage"]),
            ("support.csv",support,["species","weight","geo_fold","observer_half","stage","panel"],
             ["threshold","reference_count","target_count","supported_count"]),
            ("folds.csv",folds,["species","weight","geo_fold","observer_half"],
             ["structure_native","donor_native","complete_target","common_target"])]
        for name,new,key,cols in specs:
            a=pd.read_csv(z.open(name)).set_index(key).sort_index()
            b=pd.DataFrame(new).set_index(key).sort_index()
            assert a.index.equals(b.index),(name,"row mismatch")
            if "status" in a:assert a.status.equals(b.status)
            x=a[cols].to_numpy(float);y=b[cols].to_numpy(float)
            assert np.array_equal(np.isfinite(x),np.isfinite(y))
            finite=np.isfinite(x)
            err=max(err,float(np.max(np.abs(x[finite]-y[finite]),initial=0.)))
            nrows+=len(a);checks+=int(finite.sum())
        assert err<1e-9,("REPLAY_MISMATCH",err)
    return dict(rows=nrows,checks=checks,max_abs_error=err,sha256=PINS[(species,mode)])

def gated(full,p,old,common):
    assert not (common&~old).any()
    q={BASE:full[BASE].copy(),
       CLIMATE:np.where(old[:,None],full[CLIMATE],full[BASE])}
    for k in EXT:q[k]=np.where(common[:,None],p[k],q[CLIMATE])
    assert all(np.isfinite(v).all() for v in q.values())
    for k in EXT:np.testing.assert_array_equal(q[k][~common],q[CLIMATE][~common])
    np.testing.assert_array_equal(q[CLIMATE][~old],q[BASE][~old])
    return q

def scalar_interval(v):
    return (float(np.quantile(v[1:],.025)),float(np.quantile(v[1:],.975))) if len(v)>1 else (np.nan,np.nan)

def policy_analysis(e,full,p,users,blocks,native,old,common,species,mode):
    q=gated(full,p,old,common)
    rows=[];pairs=[];six=[]
    for arm,keep in (("native_holdout",native),("introduced",~native)):
        w=F.weights(users[keep],mode)
        meta=dict(species=species,weight=mode,arm=arm,records=int(keep.sum()),observers=len(set(users[keep])),
                  blocks=len(np.unique(blocks[keep])),climate_support_mass=float(w@old[keep]),
                  extension_support_mass=float(w@common[keep]))
        obs,pm,loss=A.group_stats(e[keep],{k:v[keep] for k,v in q.items()},w,blocks[keep],
                                 F.stable_seed((species,mode,arm,"gated_policy")))
        for model in POLICY:
            gap=obs-pm[model]
            for j,ep in enumerate(ENDPOINTS):
                lo,hi=A.interval(gap,j)
                rows.append(dict(**meta,model=model,endpoint=ep,observed=obs[0,j],predicted=pm[model][0,j],
                    gap=gap[0,j],gap_lo=lo,gap_hi=hi,brier=loss[model][0,j]))
        for base,new in PAIRS:
            gb=obs-pm[base];gn=obs-pm[new]
            closure=abs(gb)-abs(gn);gain=loss[base]-loss[new]
            for j,ep in enumerate(ENDPOINTS):
                lo,hi=A.interval(closure,j);bl,bh=A.interval(gain,j)
                pairs.append(dict(**meta,base=base,new=new,endpoint=ep,base_gap=gb[0,j],new_gap=gn[0,j],
                    abs_gap_reduction=closure[0,j],reduction_lo=lo,reduction_hi=hi,
                    relative_gap_reduction=closure[0,j]/abs(gb[0,j]) if abs(gb[0,j])>=.02 else np.nan,
                    brier_gain=gain[0,j],brier_gain_lo=bl,brier_gain_hi=bh))
            c=closure.sum(1);b=gain.mean(1);lo,hi=scalar_interval(c);bl,bh=scalar_interval(b)
            base_sum=abs(gb[0]).sum()
            six.append(dict(**meta,base=base,new=new,base_abs_gap_sum=base_sum,new_abs_gap_sum=abs(gn[0]).sum(),
                 abs_gap_sum_reduction=c[0],reduction_lo=lo,reduction_hi=hi,
                 relative_reduction=c[0]/base_sum if base_sum>.02 else np.nan,
                 mean_brier_gain=b[0],brier_gain_lo=bl,brier_gain_hi=bh))
    return rows,pairs,six

def context_index(lat,lon,month,block,grain,by_month):
    # Keep contexts nested in the exact existing 20-degree bootstrap blocks.
    row=np.floor((90-np.clip(lat,-90,90))/grain).astype(int)
    row=np.clip(row,0,int(180/grain)-1)
    col=np.floor(((lon+180)%360)/grain).astype(int)
    keys=[block,row,col]
    if by_month:keys.append(month)
    unique,iv=np.unique(np.column_stack(keys),axis=0,return_inverse=True)
    return unique,iv

def context_parts(e,p,w,iv,ncells):
    mass=np.bincount(iv,weights=w,minlength=ncells)
    assert (mass>0).all()
    r=e-p
    first=np.column_stack([np.bincount(iv,weights=w*r[:,j],minlength=ncells) for j in range(e.shape[1])])
    second=np.column_stack([np.bincount(iv,weights=w*r[:,j]**2,minlength=ncells) for j in range(e.shape[1])])
    between=first**2/mass[:,None]
    within=second-between
    assert within.min()>-1e-12
    np.testing.assert_allclose((between+within).sum(0),w@(r*r),atol=1e-12)
    return mass,between,within

def context_analysis(e,p,users,blocks,native,core,common,lat,lon,month,species,mode):
    rows=[]
    for arm,scope,keep in (("native_holdout","extended_supported",native&common),
                           ("introduced","extended_supported",~native&common),
                           ("introduced","core95_exterior_supported",~native&common&(core==1))):
        if keep.sum()<32 or len(set(users[keep]))<8:continue
        w=F.weights(users[keep],mode);z=e[keep];b=blocks[keep]
        block_ids=np.unique(b)
        for grain,by_month in GRAINS:
            uc,iv=context_index(lat[keep],lon[keep],month[keep],b,grain,by_month)
            cell_block=np.searchsorted(block_ids,uc[:,0])
            assert np.array_equal(uc[iv,0],b)
            _,u=np.unique(users[keep],return_inverse=True)
            pairs=np.unique(np.column_stack([iv,u]),axis=0)
            nobs=np.bincount(pairs[:,0],minlength=len(uc))
            mass,between0,within0=context_parts(z,p[CLIMATE][keep],w,iv,len(uc))
            block_mass=np.bincount(cell_block,weights=mass,minlength=len(block_ids))
            rng=np.random.default_rng(F.stable_seed((species,mode,arm,scope,"context")))
            Z=np.ones((1,len(block_ids)),int)
            if len(block_ids)>=8:
                Z=np.vstack([Z,rng.multinomial(len(block_ids),np.full(len(block_ids),1/len(block_ids)),size=F.BOOT)])
            den=Z@block_mass
            def draw(x):
                bsum=np.column_stack([np.bincount(cell_block,weights=x[:,j],minlength=len(block_ids)) for j in range(x.shape[1])])
                return (Z@bsum)/den[:,None]
            for new in EXT:
                _,between1,within1=context_parts(z,p[new][keep],w,iv,len(uc))
                bg=draw(between0-between1);wg=draw(within0-within1)
                total=bg+wg
                np.testing.assert_allclose(total[0],w@((z-p[CLIMATE][keep])**2-(z-p[new][keep])**2),atol=1e-12)
                for j,ep in enumerate(ENDPOINTS):
                    bl,bh=A.interval(bg,j);wl,wh=A.interval(wg,j);tl,th=A.interval(total,j)
                    rows.append(dict(species=species,weight=mode,arm=arm,scope=scope,grain=grain,
                        photographed_month=by_month,records=int(keep.sum()),blocks=len(block_ids),
                        contexts=len(uc),mass_multiple_observers=float(mass[nobs>=2].sum()),
                        base=CLIMATE,new=new,endpoint=ep,between_gain=bg[0,j],between_lo=bl,between_hi=bh,
                        within_gain=wg[0,j],within_lo=wl,within_hi=wh,total_gain=total[0,j],total_lo=tl,total_hi=th))
    return rows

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
    panels=E.features(original[A.FULL],environment)
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.to_numpy()=="native"
    assert complete[native].all(),"NATIVE_COMPLETE_GATE"
    users=f.user_id.astype(str).to_numpy()
    blocks=B.R.block(f)
    region=np.asarray(B.R.region(f)).astype(str)
    core=f.core95.to_numpy()
    q20,q80=np.quantile(y[native],[.2,.8],axis=0)
    e=A.tails(y,q20,q80)
    n=len(f)
    old=np.zeros(n,bool);prev3=old.copy();common=old.copy();valid=old.copy()
    p={k:np.full((n,6),np.nan) for k in (BASE,)+PANELS}
    full={k:np.full((n,6),np.nan) for k in (BASE,CLIMATE)}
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
        full_t=t.copy()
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
        full[BASE][full_t]=wb@e[b]
        p[BASE][t]=full[BASE][t]
        seed=F.stable_seed((species,g,h))
        for name,v in panels.items():
            if name==CLIMATE:
                full[name][full_t],missing=A.exact_forest(v[a],y[a],wa,v[b],e[b],wb,v[full_t],seed)
                p[name][t]=full[name][t]
            else:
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
    assert np.array_equal(valid,complete) and all(np.isfinite(v).all() for v in full.values())
    rows,comps,counts=E.summaries(e,p,users,blocks,region,native,core,old,common,valid,species,mode)
    rep=replay_reference(species,mode,rows,comps,counts,support,folds,receipt,
                         count_pair(prev3),count_pair(old),count_pair(common),count_pair(valid))
    policy,contrasts,six=policy_analysis(e,full,p,users,blocks,native,old,common,species,mode)
    ctx=context_analysis(e,p,users,blocks,native,core,common,f.latitude.to_numpy(float),
                         f.longitude.to_numpy(float),month,species,mode)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (("policy_predictions",policy),("policy_pairs",contrasts),
                      ("policy_six_tail",six),("context_decomposition",ctx)):
        pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False)
    summary=dict(species=species,weight=mode,records=n,
                 native_introduced=count_pair(np.ones(n,bool)),original_support=count_pair(old),
                 new_support=count_pair(common),complete=count_pair(complete),
                 replay=rep,bootstrap=F.BOOT,
                 rows=dict(policy=len(policy),pairs=len(contrasts),six=len(six),context=len(ctx)),
                 scope="fixed exploratory error decomposition; not a causal ecological effect")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)


def self_test():
    E.self_test()
    e=np.array([[0.],[1.],[0.],[1.]])
    w=np.full(4,.25);iv=np.array([0,0,1,1])
    p=np.array([[.2],[.2],[.8],[.8]])
    q=np.full((4,1),.5)
    _,b1,w1=context_parts(e,p,w,iv,2)
    _,b2,w2=context_parts(e,q,w,iv,2)
    np.testing.assert_allclose(w1,w2)
    assert (b1>b2).all()
    _,b3,w3=context_parts(e,e,w,iv,2)
    np.testing.assert_allclose(b2,b3);assert (w2>w3).all()
    full={BASE:np.zeros((4,6)),CLIMATE:np.full((4,6),.3)}
    pred={k:np.full((4,6),.6) for k in EXT}
    pred[SOIL][0]=np.nan
    x=gated(full,pred,np.array([False,True,True,True]),np.array([False,False,True,False]))
    np.testing.assert_allclose(x[SOIL][:,0],[0,.3,.6,.3])
    print("PASS: exact context identity, between-only and within-only change, whole-arm gating")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--species",choices=tuple(F.COUNTS))
    parser.add_argument("--weight",choices=F.WEIGHTS)
    parser.add_argument("--self-test",action="store_true")
    a=parser.parse_args()
    if a.self_test:self_test()
    elif a.species and a.weight:run(a.species,a.weight)
    else:parser.error("--species and --weight required")
