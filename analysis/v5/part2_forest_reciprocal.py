"""Final fixed reciprocal range transfer; aggregate-only, no target tuning."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_forest_tail_ablation as A
from analysis.v5 import part2_forest_environment_extension as E

OUT=Path("work/submission/part2_forest_reciprocal")
METHODS=("record","observer","equal_depth")
MODELS=("same_M0","other_M0","same_RF","other_RF","prior_adjusted_other")
PAIRS=(("other_RF","same_RF"),("other_M0","same_M0"),("other_RF","prior_adjusted_other"),
       ("prior_adjusted_other","same_RF"),("same_M0","same_RF"),("other_M0","other_RF"))
ENDPOINTS=A.ENDPOINTS

def categorical(p):
    v=np.stack([p[...,:3],1-p[...,:3]-p[...,3:],p[...,3:]],axis=-1)
    assert np.isfinite(v).all() and v.min()>-1e-10
    v=np.maximum(v,0)
    return v/v.sum(axis=-1,keepdims=True)

def adjust_prior(p,other,same):
    # Multinomial prior-ratio sensitivity, independent per trait.
    eps=1e-6
    v=categorical(p)
    a,b=categorical(other),categorical(same)
    ratio=(b+eps)/(a+eps)
    u=v*ratio
    u/=u.sum(axis=-1,keepdims=True)
    return np.concatenate([u[...,0],u[...,2]],axis=-1)

def one_per_observer(mask,users,rng):
    ix=np.flatnonzero(mask)
    ix=ix[rng.permutation(len(ix))]
    _,j=np.unique(users[ix],return_index=True)
    return ix[j]

def equal_sets(a,b,users,seed):
    rng=np.random.default_rng(seed)
    x=one_per_observer(a,users,rng)
    y=one_per_observer(b,users,rng)
    n=min(len(x),len(y))
    out=[]
    for ix in (x,y):
        mask=np.zeros(len(users),bool)
        mask[rng.choice(ix,n,replace=False)]=True
        out.append(mask)
        assert mask.sum()==len(set(users[mask]))==n
    return out

def support_all(panels,a,b,t,blocks):
    keep=np.ones(int(t.sum()),bool)
    for x in panels.values():
        ok,_,_=F.support_gate(x[a],x[b],x[t],blocks[a],blocks[b])
        keep&=ok
    return keep

def summary(e,p,users,blocks,region,native,core,common,valid,species,method,original):
    rows=[];pairs=[];six=[];counts=[]
    mode="record" if method=="record" else "observer"
    for arm,side in (("native_holdout",native),("introduced",~native)):
        masks=[("all",side),("bilateral_supported",side&common),("bilateral_unsupported",side&~common),
               ("original_native_supported",side&original)]
        if arm=="introduced":
            masks.extend([("core95_"+s+"_supported",side&common&(core==k)) for k,s in ((0,"inside"),(1,"exterior"),(-1,"unclassified"))])
            masks.extend([("destination_"+r+"_supported",side&common&(region==r)) for r in sorted(set(region[side]))])
        for scope,mask in masks:
            keep=mask&valid
            meta=dict(species=species,method=method,arm=arm,scope=scope)
            n=int(keep.sum());nu=len(set(users[keep]));nb=len(np.unique(blocks[keep]))
            if n<32 or nu<8:
                counts.append(dict(**meta,status="insufficient_or_failed"));continue
            meta.update(records=n,observers=nu,blocks=nb,coverage=n/max(1,int(mask.sum())))
            counts.append(dict(**meta,status="scored"))
            w=F.weights(users[keep],mode)
            obs,pm,loss=A.group_stats(e[keep],{k:v[keep] for k,v in p.items()},w,blocks[keep],
                                     F.stable_seed((species,method,arm,scope,"reciprocal")))
            for model in MODELS:
                gap=obs-pm[model]
                for j,ep in enumerate(ENDPOINTS):
                    lo,hi=A.interval(gap,j)
                    rows.append(dict(**meta,model=model,endpoint=ep,observed=obs[0,j],predicted=pm[model][0,j],
                                     gap=gap[0,j],gap_lo=lo,gap_hi=hi,brier=loss[model][0,j]))
            for base,new in PAIRS:
                gb=obs-pm[base];gn=obs-pm[new]
                g=abs(gb)-abs(gn);b=loss[base]-loss[new]
                for j,ep in enumerate(ENDPOINTS):
                    lo,hi=A.interval(g,j);bl,bh=A.interval(b,j)
                    pairs.append(dict(**meta,base=base,new=new,endpoint=ep,base_gap=gb[0,j],new_gap=gn[0,j],
                        abs_gap_reduction=g[0,j],reduction_lo=lo,reduction_hi=hi,
                        relative_gap_reduction=g[0,j]/abs(gb[0,j]) if abs(gb[0,j])>=.02 else np.nan,
                        brier_gain=b[0,j],brier_gain_lo=bl,brier_gain_hi=bh))
                gg=g.sum(1,keepdims=True);bb=b.mean(1,keepdims=True)
                lo,hi=A.interval(gg,0);bl,bh=A.interval(bb,0)
                six.append(dict(**meta,base=base,new=new,base_abs_gap_sum=abs(gb[0]).sum(),
                    new_abs_gap_sum=abs(gn[0]).sum(),abs_gap_sum_reduction=gg[0,0],reduction_lo=lo,reduction_hi=hi,
                    mean_brier_gain=bb[0,0],brier_gain_lo=bl,brier_gain_hi=bh))
    return rows,pairs,six,counts

def run(species,method):
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as clock
    sn,si=B.load("Cirsium "+species)
    assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    annual=f[B.CLIMATE].to_numpy(float)
    x,month,complete,_=clock.build_climate(f)
    assert complete.all()
    phase=(month+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    panels=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),x[np.arange(len(x)),month])
    assert tuple(panels)==A.PANELS and all(np.isfinite(v).all() for v in panels.values())
    x=panels[A.FULL]
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.to_numpy()=="native";users=f.user_id.astype(str).to_numpy()
    blocks=B.R.block(f);region=np.asarray(B.R.region(f)).astype(str);core=f.core95.to_numpy()
    q20,q80=np.quantile(y[native],[.2,.8],axis=0);e=A.tails(y,q20,q80)
    n=len(f);orig=np.zeros(n,bool);common=orig.copy();valid=orig.copy();folds=[]
    p={k:np.full((n,6),np.nan) for k in MODELS}
    mode="observer" if method=="observer" else "record"
    for z1,z2 in zip(F.split_masks(native,blocks,users),F.split_masks(~native,blocks,users),strict=True):
        g,h,an,bn,t=z1;g2,h2,ai,bi,t2=z2
        assert g==g2 and h==h2 and np.array_equal(t,t2)
        if not t.any():continue
        assert native[an|bn].all() and (~native[ai|bi]).all()
        native_support=support_all(panels,an,bn,t,blocks);orig[t]=native_support
        seed=F.stable_seed((species,g,h))
        if method=="equal_depth":
            an,ai=equal_sets(an,ai,users,F.stable_seed((species,g,h,"structure")))
            bn,bi=equal_sets(bn,bi,users,F.stable_seed((species,g,h,"calibration")))
        meta=dict(species=species,method=method,geo_fold=g,observer_half=h,
                  structure_native=int(an.sum()),structure_introduced=int(ai.sum()),
                  calibration_native=int(bn.sum()),calibration_introduced=int(bi.sum()),targets=int(t.sum()))
        if min(an.sum(),ai.sum(),bn.sum(),bi.sum())<256:
            folds.append(dict(**meta,status="insufficient_donor_depth"));continue
        try:
            n_support=support_all(panels,an,bn,t,blocks) if method=="equal_depth" else native_support
            i_support=support_all(panels,ai,bi,t,blocks)
        except ValueError as exc:
            folds.append(dict(**meta,status="support_gate_failed",reason=str(exc)));continue
        common[t]=native_support&n_support&i_support
        wa,wb=F.weights(users[an],mode),F.weights(users[bn],mode)
        va,vb=F.weights(users[ai],mode),F.weights(users[bi],mode)
        m0n=wb@e[bn];m0i=vb@e[bi]
        pn,fn=A.exact_forest(x[an],y[an],wa,x[bn],e[bn],wb,x[t],seed)
        pi,fi=A.exact_forest(x[ai],y[ai],va,x[bi],e[bi],vb,x[t],seed)
        k=native[t][:,None]
        p["same_M0"][t]=np.where(k,m0n,m0i)
        p["other_M0"][t]=np.where(k,m0i,m0n)
        p["same_RF"][t]=np.where(k,pn,pi)
        p["other_RF"][t]=np.where(k,pi,pn)
        p["prior_adjusted_other"][t]=np.where(k,adjust_prior(pi,m0i,m0n),adjust_prior(pn,m0n,m0i))
        valid[t]=True
        folds.append(dict(**meta,status="scored",native_support=int(n_support.sum()),introduced_support=int(i_support.sum()),
                          common_support=int(common[t].sum()),native_fallback=fn,introduced_fallback=fi))
        print(species,method,"fold",g,h,flush=True)
    def count_pair(mask):return (int((mask&native).sum()),int((mask&~native).sum()))
    assert count_pair(orig)==E.PRIOR_COUNTS[species],count_pair(orig)
    assert valid.any() and not (common&~(valid&orig)).any()
    rows,pairs,six,counts=summary(e,p,users,blocks,region,native,core,common,valid,species,method,orig)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (("predictions",rows),("pairs",pairs),("six_tail",six),("groups",counts),("folds",folds)):
        pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False)
    s=dict(species=species,method=method,records=n,original_support=count_pair(orig),valid=count_pair(valid),
           bilateral_support=count_pair(common),folds=len(folds),rows=dict(predictions=len(rows),pairs=len(pairs),
           six_tail=len(six),groups=len(counts),folds=len(folds)),scope="exploratory reciprocal predictive diagnosis, not causal")
    (OUT/"summary.json").write_text(json.dumps(s,indent=2)+"\n");print(json.dumps(s),flush=True)

def self_test():
    a=np.array([.1,.2,.3,.2,.3,.1]);b=np.array([.3,.1,.2,.1,.2,.3])
    p=np.stack([a,a]);np.testing.assert_allclose(adjust_prior(p,a,b),np.stack([b,b]),atol=2e-6)
    np.testing.assert_allclose(adjust_prior(p,a,a),p,atol=1e-12)
    u=np.array(["a","a","b","b","c","d","d","e"])
    n=np.arange(8)<4
    x,y=equal_sets(n,~n,u,3)
    assert x.sum()==y.sum()==2 and len(set(u[x]))==len(set(u[y]))==2
    print("PASS: prior-ratio normalization and deterministic equal observer donor depth")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--species",choices=tuple(F.COUNTS))
    parser.add_argument("--method",choices=METHODS)
    parser.add_argument("--self-test",action="store_true")
    a=parser.parse_args()
    if a.self_test:self_test()
    elif a.species and a.method:run(a.species,a.method)
    else:parser.error("--species and --method required")
