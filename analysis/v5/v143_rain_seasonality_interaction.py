"""Fixed native-range precipitation interaction, separate from adopted R2."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analysis.v5.v143_part1_processed_inputs import EXPECTED, read_processed
from analysis.v5.v143_part1_refined_workflow import (
    AXES, TRAITS, B, DRAWS, SEED, N_BLOCKS, REFERENCE,
    endpoint_moments, node_weights, pool, fit, sidecar, selftest,
)
from analysis.v4 import s1_h3_climate_analogue_alignment as h

NAMES = (*AXES, "rain_squared", "seasonality_squared", "rain_x_seasonality")
SPECS = {"M0_additive": [0,1,2,3,4],
         "M1_product": [0,1,2,3,4,7],
         "M2_curvature": [0,1,2,3,4,5,6],
         "M3_curvature_product": list(range(8))}
PRIMARY = "M3_curvature_product"
FAMILY = 6


def augment(x):
    p, s = x[...,0], x[...,4]
    return np.concatenate((x, np.stack((p*p, s*s, p*s), axis=-1)), axis=-1)


def subfit(acc, inds):
    xx, xy, ok = acc
    return fit(xx[:,inds][:,:,inds], xy[:,inds], ok)


def test():
    selftest()
    rng = np.random.default_rng(320)
    x = augment(rng.normal(size=(6,40,5)))
    beta = rng.normal(size=(8,3))
    y = x @ beta + rng.normal(size=(6,1,3))
    xx, xy = endpoint_moments(x,y,np.ones((1,6,40)))
    i,j = np.triu_indices(6,1)
    nw,ok = node_weights(np.ones((1,6)),i,j,6)
    got = fit(pool(nw,xx),pool(nw,xy),ok)[0]
    np.testing.assert_allclose(got,beta,atol=1e-10)
    # Direct finite difference of the full polynomial.
    p,s = .8,-.4
    x0 = np.array([p,0,0,0,s])
    dx = np.zeros(5); dx[4] = 1e-5
    fd = ((augment(x0+dx)-augment(x0-dx)) @ beta)/(2e-5)
    np.testing.assert_allclose(fd,beta[4]+2*s*beta[6]+p*beta[7],atol=1e-8)
    print("Synthetic recovery with arbitrary taxon means and derivative checks passed.",flush=True)


def bounds(a, alpha=.05):
    return np.quantile(a,[alpha/2,1-alpha/2],axis=0)


def finite(a,n):
    mask=np.isfinite(a).all(axis=(1,2))
    if mask.sum()<.95*n:
        raise ValueError("Insufficient identifiable resampling fits")
    return a[mask],int(mask.sum())


def support_table(taxa, represented, grain):
    x=np.vstack([t["x"] for t in taxa])
    labels=np.repeat(np.arange(len(taxa)),[len(t["x"]) for t in taxa])
    used=np.concatenate(represented)
    pq=np.quantile(x[:,0],[.2,.5,.8])
    sq=np.quantile(x[:,4],[.2,.5,.8])
    edges_p=np.quantile(x[:,0],[1/3,2/3])
    edges_s=np.quantile(x[:,4],[1/3,2/3])
    pi=np.digitize(x[:,0],edges_p)
    si=np.digitize(x[:,4],edges_s)
    rows=[]
    for a in range(3):
        for b in range(3):
            mask=(pi==a)&(si==b)
            m=mask&used
            rows.append(dict(degrees=grain,rain_tercile=a,seasonality_tercile=b,
                qualified_cells=int(mask.sum()),qualified_taxa=int(len(np.unique(labels[mask]))),
                represented_cells=int(m.sum()),represented_taxa=int(len(np.unique(labels[m])))))
    return pq,sq,edges_p,edges_s,rows


def grain_fit(path, grain, reference):
    taxa,n,_=read_processed(path/f"grain_{grain}.npz",grain)
    k=len(taxa)
    blocks=sidecar(path,grain,k,n)
    sectors=np.array([t["sector"] for t in taxa])
    represented=[np.zeros(len(t["x"]),bool) for t in taxa]
    rng=np.random.default_rng(20261109)
    oldmult=np.vstack([np.ones(k),np.random.default_rng(20261112).multinomial(k,np.full(k,1/k),size=499)])
    mult=np.random.default_rng(SEED+grain).multinomial(k,np.full(k,1/k),size=B)
    blockmult=np.random.default_rng(SEED).exponential(size=(B,N_BLOCKS))
    modes={"old":oldmult,"taxon":mult,"crossed":mult}
    acc={key:[np.zeros((len(m),8,8)),np.zeros((len(m),8,3)),np.ones(len(m),bool)]
         for key,m in modes.items()}
    for _ in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][a] for t,a in zip(taxa,picks,strict=True)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,picks,strict=True)])
        b=np.stack([v[a] for v,a in zip(blocks,picks,strict=True)])
        p,status=h.matched_pairs(x0,y,sectors,h.CLIMATE_ANALOG_Z*np.sqrt(5/3))
        if status["status"]!="qualified":
            raise ValueError("Original draw support drift")
        i,j=p["i"],p["j"]
        for t in np.unique(np.r_[i,j]):
            represented[t][picks[t]]=True
        x=augment(x0)  # product at the endpoint BEFORE within-pair centering
        base=endpoint_moments(x,y,np.ones((1,k,8)))
        cross=endpoint_moments(x,y,blockmult[:,b])
        for key,m in modes.items():
            nw,ok=node_weights(m,i,j,k)
            cx,cy=cross if key=="crossed" else base
            acc[key][0]+=pool(nw,cx)/DRAWS
            acc[key][1]+=pool(nw,cy)/DRAWS
            acc[key][2]&=ok

    old=subfit(acc["old"],SPECS["M0_additive"])
    if not np.isfinite(old).all():
        raise ValueError("Original fit drift")
    ref=reference[(reference.degrees==grain)&(reference["sample"]=="all_cells")&
                  (reference.scale=="within_pair")].set_index(["axis","trait"])
    if len(ref)!=15:
        raise ValueError("Original reference schema drift")
    oldlo,oldhi=bounds(old[1:])
    for a,axis in enumerate(AXES):
        for t,trait in enumerate(TRAITS):
            r=ref.loc[(axis,trait)]
            np.testing.assert_allclose([old[0,a,t],oldlo[a,t],oldhi[a,t]],
                [r.beta,r.lo,r.hi],rtol=1e-8,atol=1e-10)
    pq,sq,ep,es,support=support_table(taxa,represented,grain)
    lookup={(r["rain_tercile"],r["seasonality_tercile"]):r for r in support}
    rows=[]; slopes=[]; valid={}
    for model,inds in SPECS.items():
        point=subfit(acc["old"],inds)[0]
        if not np.isfinite(point).all():
            raise ValueError("Nonidentifiable full-cohort specification")
        q,n1=finite(subfit(acc["taxon"],inds),B)
        r,n2=finite(subfit(acc["crossed"],inds),B)
        valid[model]={"taxon":n1,"crossed":n2}
        tlo,thi=bounds(q); clo,chi=bounds(r)
        flo,fhi=bounds(r,.05/FAMILY)
        for a,g in enumerate(inds):
            for t,trait in enumerate(TRAITS):
                is_primary=model==PRIMARY and g==7
                rows.append(dict(degrees=grain,model=model,axis=NAMES[g],trait=trait,
                    beta=point[a,t],taxon_lo=tlo[a,t],taxon_hi=thi[a,t],
                    crossed_lo=clo[a,t],crossed_hi=chi[a,t],
                    family_lo=flo[a,t] if is_primary else np.nan,
                    family_hi=fhi[a,t] if is_primary else np.nan,
                    primary=is_primary,valid_taxon=n1,valid_crossed=n2))
        if model==PRIMARY:
            for varying, quantiles in (("seasonality",pq),("rain",sq)):
                for quant,value in zip((.2,.5,.8),quantiles,strict=True):
                    if varying=="seasonality":
                        p,s=value,sq[1]
                        w=np.zeros(8); w[4]=1; w[6]=2*s; w[7]=p
                    else:
                        p,s=pq[1],value
                        w=np.zeros(8); w[0]=1; w[5]=2*p; w[7]=s
                    key=(int(np.digitize(p,ep)),int(np.digitize(s,es)))
                    sup=lookup[key]
                    v=np.einsum("a,at->t",w,point)
                    bq=np.einsum("a,bat->bt",w,r)
                    lo,hi=bounds(bq)
                    for t,trait in enumerate(TRAITS):
                        slopes.append(dict(degrees=grain,trait=trait,varying=varying,
                            moderator_quantile=quant,rain_z=p,seasonality_z=s,
                            derivative=v[t],crossed_lo=lo[t],crossed_hi=hi[t],
                            joint_stratum_represented_taxa=sup["represented_taxa"],
                            joint_stratum_represented_cells=sup["represented_cells"]))
    print(f"{grain} degree: 15 additive rows and limits replayed; new aggregate fits complete.",flush=True)
    return rows,slopes,support,{"degrees":grain,"taxa":k,"cells":n,"valid":valid}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--self-test",action="store_true")
    parser.add_argument("--input",type=Path,default=Path("work/v143_part1_private_inputs"))
    parser.add_argument("--output",type=Path,default=Path("work/part1_rain_seasonality_aggregate"))
    args=parser.parse_args()
    test()
    if args.self_test:
        return
    inp,out=args.input.resolve(),args.output.resolve()
    if inp==out or inp in out.parents or out in inp.parents or out.exists():
        raise ValueError("Input and new aggregate output must be separate")
    ref=pd.read_csv(REFERENCE)
    rows=[]; slopes=[]; support=[]; receipts=[]
    for grain in EXPECTED:
        a,b,c,d=grain_fit(inp,grain,ref)
        rows+=a; slopes+=b; support+=c; receipts.append(d)
    assert len(rows)==156 and sum(r["primary"] for r in rows)==6
    assert len(slopes)==36 and len(support)==18
    out.mkdir(parents=True)
    pd.DataFrame(rows).to_csv(out/"coefficients.csv",index=False)
    pd.DataFrame(slopes).to_csv(out/"conditional_slopes.csv",index=False)
    pd.DataFrame(support).to_csv(out/"joint_support.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(status="PART1_INTERACTION_COMPLETE",
        historical_additive_replay_rows=30,bootstrap=B,primary_family=FAMILY,grains=receipts,
        limitations="Conditional fixed-support resampling, no calibrated spatial null or causal inference. Both grains share observations. Slopes are local polynomial derivatives on the original climate scale; stratum occupancy is descriptive, not a point-level support guarantee."),indent=2)+"\n")
    print("Primary interaction coefficients and conditional crossed intervals:",flush=True)
    for r in rows:
        if r["primary"]:
            print({k:r[k] for k in ("degrees","trait","beta","crossed_lo","crossed_hi","family_lo","family_hi")},flush=True)


if __name__=="__main__":
    main()
