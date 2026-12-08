"""Independent offline aggregate audit of full raw-observation Part II.
Does not access records, refit KDEs or change the frozen hypotheses.
"""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import t, f
from statsmodels.stats.multitest import multipletests

COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}
KEYS=("climate_pca","classification","geometry","mc_halves","bootstrap","intervals",
      "membership","rarity","curve_coefficients","trait_tests","curves",
      "local_profiles","joint_gains","same_climate")
MODES={"records","observer_balanced","local_density_balanced"}
TRAITS={"chroma","angle","outline"}
GEOKEYS=["species","space","design"]
R4KEYS=["species","definition","subset","weight","trait"]
TOL=1e-9

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=1e-8)

def geo_identity(d):
    for k in ("native_volume","comparison_volume","union"):
        assert (d[k]>0).all(),k
    close(d.native_unique,d.native_volume-d.intersection)
    close(d.comparison_unique,d.comparison_volume-d.intersection)
    close(d.union,d.native_volume+d.comparison_volume-d.intersection)
    close(d.volume_ratio,d.comparison_volume/d.native_volume)
    close(d.shared_fraction,d.intersection/d.comparison_volume)
    close(d.novel_only_fraction,1-d.shared_fraction)
    close(d.jaccard,d.intersection/d.union)
    close(d.sorensen,2*d.intersection/(d.native_volume+d.comparison_volume))
    for k in ("shared_fraction","novel_only_fraction","jaccard","sorensen"):
        assert d[k].between(-TOL,1+TOL).all(),k

def partitions(d,keys,counts):
    for name,g in d.groupby(keys,dropna=False):
        vals=[int(g.loc[g.group_type==k,"records"].sum())
              for k in ("pooled","hemisphere","destination")]
        assert vals[0]==vals[1]==vals[2],(name,vals)
    for sp,N in counts.items():
        z=d[(d.species==sp)&(d.group_type=="pooled")]
        others=[k for k in keys if k!="species"]
        # Grouping factors in keys may include subcategories; sum them separately below.
        if not others:assert z.records.sum()==N

def holm(d,mask,size):
    assert int(mask.sum())==size
    assert d.loc[~mask,"p"].isna().all()
    a=d.loc[mask];ok=a.p.notna().to_numpy()
    p=a.p.fillna(1).to_numpy()
    assert ((p>=0)&(p<=1)).all()
    h=multipletests(p,method="holm")[1]
    close(a.holm.to_numpy()[ok],h[ok])
    assert d.loc[d.p.isna(),"holm"].isna().all()
    return {"planned":size,"estimated":int(ok.sum()),"holm_supported":int((h[ok]<.05).sum())}

def check(path,digest=None):
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest:assert sha==digest.removeprefix("sha256:")
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        assert set(z.namelist())=={k+".csv" for k in KEYS}|{"receipt.json"}
        receipt=json.loads(z.read("receipt.json"))
        data={}
        for k in KEYS:
            try:data[k]=pd.read_csv(z.open(k+".csv"))
            except pd.errors.EmptyDataError:data[k]=pd.DataFrame()
    assert receipt["status"]=="COMPLETE" and receipt["aggregate_only"]
    assert receipt["analysis_unit"]=="original observation"
    assert {k:tuple(v) for k,v in receipt["native_and_introduced_eligible_counts"].items()}==COUNTS
    assert receipt["importance_draws_per_group"]==16000 and receipt["block_bootstrap_draws"]==199
    pca=data["climate_pca"]
    assert len(pca)==8
    assert pca.schoener_d.between(0,1).all() and pca.introduced_mass_outside_native_core95.between(0,1).all()
    old=pca[pca.weight=="old_reference"].set_index("species")
    close(old.loc["Cirsium arvense","schoener_d"],.47393796854546466)
    close(old.loc["Cirsium vulgare","schoener_d"],.4424543915282124)
    c=data["classification"]
    assert len(c)==198
    partitions(c,["species","definition","novel"],{})
    for (sp,definition),g in c[c.group_type=="pooled"].groupby(["species","definition"]):
        assert g.records.sum()==COUNTS[sp][1]
        assert set(g.novel)=={-1,0,1}
    g=data["geometry"]
    assert not g.duplicated(GEOKEYS+["weight"]).any()
    good=g[g.status.isin(["estimated","low_mc_ess"])]
    geo_identity(good)
    for sp,(N,I) in COUNTS.items():
        for design,space,n1 in (("native_all","climate",I),("native_novel","trait",None),
                                ("native_analogous","trait",None),("native_old_core95_novel","trait",None)):
            a=g[(g.species==sp)&(g.space==space)&(g.design==design)]
            if n1 is None:
                definition="old_core95" if design=="native_old_core95_novel" else "raw_core95"
                novelty=0 if design=="native_analogous" else 1
                n1=c[(c.species==sp)&(c.group_type=="pooled")&(c.definition==definition)&(c.novel==novelty)].records.item()
            assert (a.native_records==N).all() and (a.comparison_records==n1).all()
            assert (a.dimensions==(5 if space=="climate" else 3)).all()
            assert set(a.weight)==(MODES if n1>=20 else {"records"})
    half=data["mc_halves"]
    geo_identity(half)
    for _,a in half.groupby(GEOKEYS):
        assert set(a.half)=={1,2} and len(a)==2
    b=data["bootstrap"];i=data["intervals"]
    assert len(i)==12
    assert not b.duplicated(GEOKEYS+["draw"]).any()
    for _,v in i.iterrows():
        sel=np.logical_and.reduce([b[k]==v[k] for k in GEOKEYS])
        a=b[sel]
        assert len(a)==v.valid and v.planned==199
        orig=g[(g.weight=="records")&np.logical_and.reduce([g[k]==v[k] for k in GEOKEYS])]
        close(orig[v.endpoint].item(),v.estimate)
        if v.status=="estimated":
            assert len(a)>=190
            close([v.lo,v.hi],np.quantile(a[v.endpoint],[.0125,.9875]))
        else:assert pd.isna(v.lo) and pd.isna(v.hi)
    m=data["membership"]
    assert len(m)==396
    partitions(m,["species","definition","climate_novel","trait_native_supported"],{})
    for (sp,definition),a in m[m.group_type=="pooled"].groupby(["species","definition"]):
        assert a.records.sum()==COUNTS[sp][1]
        assert len(a)==6
        if definition in ("raw_core95","old_core95"):
            ref=c[(c.species==sp)&(c.definition==definition)&(c.group_type=="pooled")].set_index("novel")
            close(a.groupby("climate_novel").records.sum().loc[[-1,0,1]],ref.records.loc[[-1,0,1]])
    # Actual support shares are count ratios; never substitute volume fractions.
    for sp,(N,I) in COUNTS.items():
        a=m[(m.species==sp)&(m.group_type=="pooled")]
        counts=a.groupby("definition").apply(lambda q:q.loc[q.trait_native_supported,"records"].sum(),include_groups=False)
        assert counts.nunique()==1
    r=data["rarity"];cc=data["curve_coefficients"];tt=data["trait_tests"]
    assert len(r)==6 and len(cc)==144 and len(tt)==72
    result={}
    for k,d,size in (("rarity",r,2),("coefficients",cc,24),("trait_blocks",tt,12)):
        mask=d.weight.eq("records")
        if k!="rarity":mask &= d.subset.eq("all_local")
        result[k]=holm(d,mask,size)
        a=d[d.p.notna()]
        if len(a):
            df=np.minimum(a.blocks,a.observers)-1
            assert (df>=9).all()
            if k=="trait_blocks":
                close(a.df,df);close(a.p,f.sf(a.F,2,df))
            else:
                close(a.p,2*t.sf(abs(a.beta/a.se),df))
                q=t.ppf(.975,df);close(a.lo,a.beta-q*a.se);close(a.hi,a.beta+q*a.se)
    cur=data["curves"]
    if not cur.empty:
        for key,a in cur.groupby(R4KEYS,dropna=False):
            assert len(a)==101 and a.value.is_monotonic_increasing
            v=cc[np.logical_and.reduce([cc[k]==x for k,x in zip(R4KEYS,key)])].set_index("term")
            assert set(v.index)=={"linear","quadratic"}
            close(a.log_relative_odds,v.loc["linear","beta"]*a.native_z+v.loc["quadratic","beta"]*a.native_z**2)
            ok=a.relative_odds.notna()
            close(a.loc[ok,"relative_odds"],np.exp(a.loc[ok,"log_relative_odds"]))
    lp=data["local_profiles"]
    if not lp.empty:
        partitions(lp,["species","definition","subset","novel","weight"],{})
        for (sp,defn,subset,weight),a in lp[lp.group_type=="pooled"].groupby(["species","definition","subset","weight"]):
            ref=cc[(cc.species==sp)&(cc.definition==defn)&(cc.subset==subset)&(cc.weight==weight)]
            counts=a.set_index("novel").records
            assert (ref.analogous==counts[0]).all() and (ref.novel==counts[1]).all()
        for tr in TRAITS:
            z=lp[[tr+"_low",tr+"_high"]].dropna()
            assert (z>=0).all().all() and (z.sum(1)<=1+TOL).all()
    j=data["joint_gains"]
    if not j.empty:
        close(j.total_positive_gain,j.native_supported_gain+j.outside_support_gain)
        a=j[j.total_positive_gain>0]
        close(a.native_supported_gain_fraction,a.native_supported_gain/a.total_positive_gain)
    sc=data["same_climate"]
    assert len(sc)==24
    for (sp,state,trait),a in sc.groupby(["species","range","trait"]):
        assert a.records.sum()==COUNTS[sp][0 if state=="native" else 1]
    # Warnings are numerical diagnostics, not alternative significance filters.
    warnings=[]
    for _,v in good.iterrows():
        if v.status!="estimated":warnings.append(f"Low volume ESS: {v.species}, {v.design}, {v.weight}")
        if max(abs(v.native_mass-1),abs(v.comparison_mass-1))>.05:
            warnings.append(f"Importance-mass discrepancy >5%: {v.species}, {v.design}, {v.weight}")
    return data,{"sha256":sha,"status":"aggregate_checks_passed",
                 "families":result,"warnings":warnings,"rows":{k:len(a) for k,a in data.items()}}

def main():
    p=argparse.ArgumentParser();p.add_argument("zip",type=Path);p.add_argument("--digest")
    a=p.parse_args();d,s=check(a.zip,a.digest)
    print(json.dumps(s,indent=2))
    for k in ("climate_pca","geometry","intervals","rarity","trait_tests"):
        x=d[k]
        if "weight" in x:x=x[x.weight.isin(["records","old_reference"])]
        print(k,x.to_string(index=False))
if __name__=="__main__":main()
