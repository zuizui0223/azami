"""V18 fixed covariance observation-level precipitation moderation."""
import argparse
import gc
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v18_r2_section_decomposition as D

V,H,M,G,B,S = D.V,D.H,D.M,D.G,D.B,D.S
TRAITS=G.TRAITS
BASE_NAMES=("intercept", *("among_"+a for a in B.AXES),
            *("within_"+a for a in B.AXES),"known_section")
NONLIN=("rain_squared","seasonality_squared","rain_x_seasonality")
NAMES=(*BASE_NAMES,*("among_"+a for a in NONLIN),*("within_"+a for a in NONLIN))
P=list(B.AXES).index("annual_rain")
SAX=list(B.AXES).index("precipitation_seasonality")
SPECS={"M0_additive":list(range(12)),
       "M1_product":[*range(12),14,17],
       "M2_curvature":[*range(12),12,13,15,16],
       "M3_curvature_product":list(range(18))}
PRIMARY="M3_curvature_product"


def augment(a):
    x=a[:,1:6]+a[:,6:11]
    p,s=x[:,P],x[:,SAX]
    z=np.column_stack([p*p,s*s,p*s])
    mu=z.mean(0)
    out=np.column_stack([a[:,:-1],np.broadcast_to(mu,z.shape),z-mu,a[:,-1]])
    np.testing.assert_allclose(out[:,12:15]+out[:,15:18],z,atol=1e-12)
    np.testing.assert_allclose(out[:,15:18].mean(0),0,atol=1e-12)
    return out


def selftest():
    V.selftest()
    rng=np.random.default_rng(42)
    data=[];grams=[]
    truth=rng.normal(size=18)
    for j in range(32):
        x=rng.normal(size=(80,5))+rng.normal(size=5)
        mu=x.mean(0)
        a=np.column_stack([np.ones(len(x)),np.broadcast_to(mu,x.shape),x-mu,
                           np.full(len(x),j%2),np.zeros(len(x))])
        z=augment(a)
        z[:,-1]=z[:,:-1]@truth+rng.normal(scale=.0001,size=len(x))
        data.append(dict(n=len(x),group=("unknown",j),label="unmapped"))
        grams.append((z.T@z,0.))
    bl,ld=V.blocks(data,grams,[.4,.2,.5,.3])
    det=V.fit(bl,ld,32*80)
    np.testing.assert_allclose(det["beta"],truth,atol=.001)
    p,s=.4,-.7
    u=np.zeros(18);u[6+SAX]=1;u[16]=2*s;u[17]=p
    eps=1e-5
    f=lambda q: truth[6+SAX]*q+truth[16]*q*q+truth[17]*p*q
    np.testing.assert_allclose(u@truth,(f(s+eps)-f(s-eps))/(2*eps),atol=1e-8)
    print("PASS nonlinear within/among identity, synthetic recovery and derivative",flush=True)


def project(grams,inds):
    ix=[*inds,18]
    return [(g[np.ix_(ix,ix)],ld) for g,ld in grams]


def contrast(det,u,method):
    cov=det["cov"] if method=="block_score" else det["jcov"]
    value=float(u@det["beta"])
    var=float(u@cov@u)
    if not np.isfinite(var) or var<=0:
        return dict(beta=value,lo=np.nan,hi=np.nan,p=np.nan)
    se=np.sqrt(var); crit=student_t.ppf(.975,det["g"]-1)
    return dict(beta=value,lo=value-crit*se,hi=value+crit*se,
                p=float(2*student_t.sf(abs(value/se),det["g"]-1)))


def support_stats(T,trait):
    z=np.concatenate([t["A"][:,1:6]+t["A"][:,6:11] for t in T])
    keys=np.repeat(np.arange(len(T)),[t["n"] for t in T])
    p,s=z[:,P],z[:,SAX]
    pq=np.quantile(p,[.2,.5,.8]); sm=float(np.median(s))
    pi=np.digitize(p,np.quantile(p,[1/3,2/3]))
    si=np.digitize(s,np.quantile(s,[1/3,2/3]))
    rows=[]
    for a in range(3):
        for b in range(3):
            m=(pi==a)&(si==b)
            rows.append(dict(trait=trait,rain_tercile=a,seasonality_tercile=b,
                observations=int(m.sum()),taxa=int(len(np.unique(keys[m])))))
    return pq,sm,rows


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):
        parser.add_argument("--"+k,type=Path)
    a=parser.parse_args()
    selftest()
    if a.self_test:return
    assert all(x is not None for x in (a.source,a.receipt,a.out))
    ref=D.frozen_reference()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=set(d.accepted_key);_,mean,sd=B.prepare(d,"photo_equal")
    single,_=D.trait_cohorts(a.source)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    _,old_v=M.reference_tables()
    rows=[];replay=[];slopes=[];support=[];diag=[]
    for i,trait in enumerate(TRAITS):
        df=single[trait];taxa,_=G.prepare(df,trait,mean,sd)
        keys=list(df.groupby("accepted_key",sort=True).groups)
        lab=D.resolve(raw,keys,mp)
        T=H.prepare(taxa,lab,20261208+10000*i,H.M)
        theta=M.reference_theta(old_v,trait,"vecchia15")
        ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
        selected=[];grams=[];original=[]
        for t,k in zip(T,keys,strict=True):
            if k not in roster:continue
            selected.append(t)
            g,ld=V.whiten_gram(t,augment(t["A"]),ratio,scale)
            g0,ld0=H.vecchia_gram(t,ratio,scale)
            ix=[*range(12),18]
            np.testing.assert_allclose(g[np.ix_(ix,ix)],g0,rtol=1e-10,atol=1e-7)
            np.testing.assert_allclose(ld,ld0,rtol=1e-10,atol=1e-9)
            grams.append((g,ld));original.append((g0,ld0))
        n=sum(t["n"] for t in selected)
        assert len(selected)==242 and n==[170064,186436,176047][i]
        b,ld=V.blocks(selected,original,ratios)
        base=V.fit(b,ld,n);assert base["g"]==152
        replay+=V.emit(base,trait,"common242_original")
        pq,sm,sup=support_stats(selected,trait);support+=sup
        for model,inds in SPECS.items():
            b,ld=V.blocks(selected,project(grams,inds),ratios)
            det=V.fit(b,ld,n)
            assert det["g"]==152 and np.isfinite(det["condition"]) and det["condition"]<1e10
            if model=="M0_additive":
                np.testing.assert_allclose(det["beta"],base["beta"],atol=1e-8,rtol=1e-8)
            diag.append(dict(trait=trait,model=model,taxa=242,observations=n,
                modeled_blocks=det["g"],condition=det["condition"],range_km=scale))
            for j,g in enumerate(inds):
                primary=model==PRIMARY and g in (14,17)
                for method in ("block_score","delete_modeled_block"):
                    rows.append(dict(trait=trait,model=model,axis=NAMES[g],method=method,
                        primary=primary,**contrast(det,np.eye(len(inds))[j],method)))
            if model==PRIMARY:
                for label,p in zip(("q20","q50","q80","q80_minus_q20"),(*pq,pq[2]-pq[0]),strict=True):
                    u=np.zeros(18)
                    if label!="q80_minus_q20":u[6+SAX]=1;u[16]=2*sm
                    u[17]=p
                    for method in ("block_score","delete_modeled_block"):
                        slopes.append(dict(trait=trait,contrast=label,method=method,
                            rain_z=float(p),seasonality_z=sm,**contrast(det,u,method)))
        print("PASS",trait,"exact matched V18 geometry and four designs",flush=True)
        del T,taxa,selected,grams,original;gc.collect()
    q=pd.DataFrame(replay)
    for _,ix in q.groupby("uncertainty").groups.items():
        assert len(ix)==45;q.loc[ix,"holm_p"]=multipletests(q.loc[ix,"p"],method="holm")[1]
    z=q[q.uncertainty=="block_score"].merge(ref,on=["trait","axis","level"],validate="one_to_one")
    assert len(z)==45
    np.testing.assert_allclose(z.beta,z.beta_ref,atol=5.1e-7,rtol=0)
    np.testing.assert_allclose(z.holm_p,z.holm_ref,rtol=2e-6,atol=1e-10)
    assert int((q[q.uncertainty=="block_score"].holm_p<.05).sum())==8
    assert int((q[q.uncertainty=="delete_modeled_block"].holm_p<.05).sum())==5
    f=pd.DataFrame(rows);f["holm6"]=np.nan
    assert len(f)==360 and len(slopes)==24 and len(support)==27 and len(diag)==12
    for _,g in f[f.primary].groupby("method"):
        assert len(g)==6
        f.loc[g.index,"holm6"]=np.where(g.p.notna(),multipletests(g.p.fillna(1),method="holm")[1],np.nan)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,tab in (("v18_replay",q),("coefficients",f),("conditional_slopes",pd.DataFrame(slopes)),
                     ("joint_support",pd.DataFrame(support)),("diagnostics",pd.DataFrame(diag))):
        assert not set(tab)&{"accepted_key","obs_id","latitude","longitude","taxon_name"}
        tab.to_csv(a.out/(name+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V18_RAIN_SEASONALITY_COMPLETE",
        global_roster=242,replayed_coefficients=45,primary_family=6,source=prov,
        limitations="Conditional fixed historical covariance ratios and original modeled-block uncertainty; not geographic-block inference or independent replication. Among terms are means of nonlinear columns. Cross-sectional image associations, not adaptation."),indent=2)+"\n")
    print(f[f.primary].to_csv(index=False),flush=True)

if __name__=="__main__":main()
