"""Final V18 diagnostic: exact decomposition of nonlinear within-taxon columns."""
import argparse
import gc
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import f as f_dist
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v18_rain_seasonality as R

D,V,H,M,G,B,S=R.D,R.V,R.H,R.M,R.G,R.B,R.S
METHODS=("block_score","delete_modeled_block")
NAMES=(*R.NAMES[:15],"pure_within_rain_squared","mean_rain_x_within_rain_x2",
       "pure_within_seasonality_squared","mean_seasonality_x_within_seasonality_x2",
       "pure_within_rain_x_seasonality","mean_rain_x_within_seasonality","mean_seasonality_x_within_rain")
# Column projection from expanded design+response to the constrained PR264 design+response.
PROJ=np.zeros((23,19))
PROJ[:15,:15]=np.eye(15)
PROJ[15:17,15]=1
PROJ[17:19,16]=1
PROJ[19:22,17]=1
PROJ[22,18]=1
BASE=[*range(12),18]
REF={
    "angle":((.011191,.748968,.765309),(.024881,.151252,.252044)),
    "chroma":((-.075218,.056877,.084006),(-.006315,.835542,.867041)),
    "outline":((.008476,.766351,.821595),(.015194,.230745,.427813))
}


def augment(a):
    old=R.augment(a)
    wp,ws=a[:,6+R.P],a[:,6+R.SAX]
    mp,ms=a[0,1+R.P],a[0,1+R.SAX]
    center=lambda x:x-x.mean()
    u=np.column_stack((center(wp*wp),2*mp*wp,center(ws*ws),2*ms*ws,
                       center(wp*ws),mp*ws,ms*wp))
    out=np.column_stack((old[:,:15],u,a[:,-1]))
    np.testing.assert_allclose(out@PROJ,old,atol=1e-10,rtol=1e-10)
    np.testing.assert_allclose(u.mean(0),0,atol=1e-10)
    return out


def selftest():
    R.selftest()
    rng=np.random.default_rng(20261211)
    truth=rng.normal(size=22)
    taxa=[];grams=[]
    for j in range(48):
        x=rng.normal(size=(80,5))*rng.uniform(.3,1.4,size=5)+rng.normal(size=5)
        mu=x.mean(0)
        a=np.column_stack((np.ones(len(x)),np.broadcast_to(mu,x.shape),x-mu,
                           np.full(len(x),j%2),np.zeros(len(x))))
        z=augment(a);z[:,-1]=z[:,:-1]@truth+rng.normal(scale=.0001,size=len(x))
        old=z@PROJ
        g=z.T@z
        np.testing.assert_allclose(PROJ.T@g@PROJ,old.T@old,atol=1e-9,rtol=1e-10)
        taxa.append(dict(n=len(z),label="unmapped",group=("unknown",j)))
        grams.append((g,0.))
    bl,ld=V.blocks(taxa,grams,[.4,.2,.5,.3])
    det=V.fit(bl,ld,48*80)
    np.testing.assert_allclose(det["beta"],truth,atol=.001)
    print("PASS exact expanded design, Gram projection and synthetic component recovery",flush=True)


def equal_test(det,method):
    C=det["cov"] if method=="block_score" else det["jcov"]
    L=np.zeros((2,22));L[0,19]=1;L[0,20]=-1;L[1,19]=1;L[1,21]=-1
    d=L@det["beta"];var=L@C@L.T
    if not np.isfinite(var).all() or np.linalg.eigvalsh(var).min()<=0:
        return dict(beta=np.nan,lo=np.nan,hi=np.nan,p=np.nan,statistic=np.nan)
    stat=float(d@np.linalg.solve(var,d)/2)
    return dict(beta=np.nan,lo=np.nan,hi=np.nan,p=float(f_dist.sf(stat,2,det["g"]-1)),statistic=stat)


def support_stats(T,trait):
    n=[];counts=[]
    for t in T:
        a=t["A"];wp,ws=a[:,6+R.P],a[:,6+R.SAX]
        counts.append([int(((wp*p>0)&(ws*s>0)).sum()) for p in (-1,1) for s in (-1,1)])
        n.append(t["n"])
    c=np.array(counts);n=np.array(n)
    return dict(trait=trait,taxa=len(n),records=int(n.sum()),
                taxa_all4=int((c.min(1)>0).sum()),taxa_all4_ge5=int((c.min(1)>=5).sum()),
                records_taxa_all4=int(n[c.min(1)>0].sum()),
                records_taxa_all4_ge5=int(n[c.min(1)>=5].sum()),
                strict_quadrant_records=int(c.sum()))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):parser.add_argument("--"+k,type=Path)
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
    rows=[];replay=[];replay_m3=[];old_contrasts=[];support=[];diag=[]
    for i,trait in enumerate(R.TRAITS):
        df=single[trait];taxa,_=G.prepare(df,trait,mean,sd)
        keys=list(df.groupby("accepted_key",sort=True).groups)
        lab=D.resolve(raw,keys,mp)
        T=H.prepare(taxa,lab,20261208+10000*i,H.M)
        theta=M.reference_theta(old_v,trait,"vecchia15")
        ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
        selected=[];grams=[];original=[];old=[]
        for t,k in zip(T,keys,strict=True):
            if k not in roster:continue
            selected.append(t)
            g,ld=V.whiten_gram(t,augment(t["A"]),ratio,scale)
            g3,ld3=V.whiten_gram(t,R.augment(t["A"]),ratio,scale)
            np.testing.assert_allclose(PROJ.T@g@PROJ,g3,rtol=1e-9,atol=1e-7)
            g0,ld0=H.vecchia_gram(t,ratio,scale)
            np.testing.assert_allclose(g3[np.ix_(BASE,BASE)],g0,rtol=1e-10,atol=1e-7)
            np.testing.assert_allclose([ld,ld3],[ld0,ld0],rtol=1e-10,atol=1e-9)
            grams.append((g,ld));old.append((g3,ld3));original.append((g0,ld0))
        n=sum(t["n"] for t in selected)
        assert len(selected)==242 and n==[170064,186436,176047][i]
        bl,ld=V.blocks(selected,original,ratios)
        base=V.fit(bl,ld,n);assert base["g"]==152
        replay+=V.emit(base,trait,"common242_original")
        bl,ld=V.blocks(selected,old,ratios)
        m3=V.fit(bl,ld,n)
        for k,j in enumerate((14,17)):
            vals=[]
            for method in METHODS:
                r=R.contrast(m3,np.eye(18)[j],method)
                replay_m3.append(dict(trait=trait,level=("among","within")[k],method=method,**r))
                vals.append(r["p"])
            np.testing.assert_allclose([m3["beta"][j],*vals],REF[trait][k],atol=5.1e-7,rtol=0)
        u=np.eye(18)[14]-np.eye(18)[17]
        for method in METHODS:
            old_contrasts.append(dict(trait=trait,contrast="M3_among_minus_within",method=method,**R.contrast(m3,u,method)))
        bl,ld=V.blocks(selected,grams,ratios)
        det=V.fit(bl,ld,n)
        assert det["g"]==152 and np.isfinite(det["condition"]) and det["condition"]<1e10
        diag.append(dict(trait=trait,observations=n,taxa=242,modeled_blocks=152,
                         condition=det["condition"],range_km=scale))
        support.append(support_stats(selected,trait))
        for j,name in enumerate(NAMES):
            for method in METHODS:
                rows.append(dict(trait=trait,axis=name,method=method,primary=j>=19,
                                 **R.contrast(det,np.eye(22)[j],method),statistic=np.nan))
        for method in METHODS:
            rows.append(dict(trait=trait,axis="product_components_equal",method=method,primary=True,
                             **equal_test(det,method)))
        print("PASS",trait,"exact V18/M3 replay and expanded model",flush=True)
        del T,taxa,selected,grams,old,original;gc.collect()
    q=pd.DataFrame(replay)
    for _,ix in q.groupby("uncertainty").groups.items():
        assert len(ix)==45;q.loc[ix,"holm_p"]=multipletests(q.loc[ix,"p"],method="holm")[1]
    z=q[q.uncertainty=="block_score"].merge(ref,on=["trait","axis","level"],validate="one_to_one")
    assert len(z)==45
    np.testing.assert_allclose(z.beta,z.beta_ref,atol=5.1e-7,rtol=0)
    np.testing.assert_allclose(z.holm_p,z.holm_ref,rtol=2e-6,atol=1e-10)
    assert int((q[q.uncertainty=="block_score"].holm_p<.05).sum())==8
    assert int((q[q.uncertainty=="delete_modeled_block"].holm_p<.05).sum())==5
    f=pd.DataFrame(rows);f["holm12"]=np.nan
    assert len(f)==138 and len(replay_m3)==12 and len(old_contrasts)==6 and len(support)==3 and len(diag)==3
    for _,g in f[f.primary].groupby("method"):
        assert len(g)==12
        f.loc[g.index,"holm12"]=np.where(g.p.notna(),multipletests(g.p.fillna(1),method="holm")[1],np.nan)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,tab in (("v18_replay",q),("m3_replay",pd.DataFrame(replay_m3)),("components",f),
        ("old_contrasts",pd.DataFrame(old_contrasts)),("within_support",pd.DataFrame(support)),("diagnostics",pd.DataFrame(diag))):
        assert not set(tab)&{"accepted_key","obs_id","latitude","longitude","taxon_name"}
        tab.to_csv(a.out/(name+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V18_PRECIPITATION_COMPONENTS_COMPLETE",
        global_roster=242,replayed_v18_coefficients=45,replayed_m3_interactions=6,primary_family=12,source=prov,
        limitations="Exact algebraic decomposition under fixed historical covariance and original modeled blocks. No independent geographic uncertainty or causal inference. Joint sign quadrants describe support only."),indent=2)+"\n")
    print(f[f.primary].to_csv(index=False),flush=True)
    print(pd.DataFrame(old_contrasts).to_csv(index=False),flush=True)

if __name__=="__main__":main()
