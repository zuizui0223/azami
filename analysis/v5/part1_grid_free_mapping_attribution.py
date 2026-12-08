"""Attribution of section mapping sensitivity using identical grid-free moments."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_grid_free_continuous_scale as C
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_integration import resolve

def residual_contribution(A,C,axis):
    """FWL decomposition at common pooled adjustment, one row per taxon."""
    a=A.sum(0);c=C.sum(0)
    other=np.arange(a.shape[0])!=axis
    r=np.eye(len(a))[axis]
    r[other]=-np.linalg.solve(a[np.ix_(other,other)],a[other,axis])
    den=np.einsum("i,nij,j->n",r,A,r)
    gamma=np.linalg.solve(a[np.ix_(other,other)],c[other])
    # Residualize the response using the same pooled nuisance regression.
    num=np.einsum("i,nij->nj",r,C-A[:,:,other]@gamma)
    beta=G.fit(a[None],c[None])[0,axis]
    np.testing.assert_allclose(num.sum(0)/den.sum(),beta,rtol=1e-7,atol=1e-8)
    return den/den.sum(),num/den.sum()

def analyze(df,cohort,mean,sd,raw,mp,seed):
    data,traits=G.prepare(df,cohort,mean,sd)
    keys=list(df.groupby("accepted_key",sort=True).groups)
    lab=resolve(raw,keys,mp);known=lab!="unmapped"
    valid=np.array([t["n"]>=2 for t in data])
    coverage=[]
    for name,mask in (("all",np.ones(len(data),bool)),("mapped",known),("unmapped",~known)):
        counts=np.array([t["n"] for t,k in zip(data,mask) if k])
        coverage.append(dict(cohort=cohort,scope=name,taxa=len(counts),records=int(counts.sum()),
            pair_taxa=int((mask&valid).sum()),median_records=float(np.median(counts)),
            singleton_taxa=int((counts==1).sum()),taxa_2_to_5=int(((counts>=2)&(counts<=5)).sum())))
    q=[]
    for i,t in enumerate(data):
        if valid[i]:q.append(C.integrate(t,seed+3*i))
    mapped=known[valid];n=len(mapped);k=len(traits)
    H=np.stack([r["half"] for r in q]);X=np.stack([r["exact"] for r in q]);M=H.mean(1)
    W=G.counts(n,seed+1_000_000).astype(float)
    masks={"all":np.ones(n,bool),"mapped":mapped,"unmapped":~mapped}
    names=[("whole_range_exact",0.)]+[("smooth_near",h) for h in C.BANDWIDTH]+[("complement",h) for h in C.BANDWIDTH]
    rows=[];support=[];contribution=[];contrast=[];cache={}
    for j,(kernel,h) in enumerate(names):
        q=X if j==0 else M[:,j]
        mass,A,XY,_=C.unpack(q,k)
        for arr in (A,XY):
            np.testing.assert_allclose(arr.sum(0),arr[mapped].sum(0)+arr[~mapped].sum(0),atol=1e-9)
        for scope,mask in masks.items():
            ww=G.normalize(W[:,mask]);v=ww@q[mask]
            m,AA,BB,_=C.unpack(v,k)
            beta=G.fit(AA,BB);cache[scope,j]=beta
            w=mass[mask]
            support.append(dict(cohort=cohort,scope=scope,kernel=kernel,bandwidth_km=h,
                taxa=int(mask.sum()),kernel_mass=float(w.mean()),
                effective_taxa=float(w.sum()**2/(w@w)) if w@w>0 else 0))
            for i,axis in enumerate(B.AXES):
                for t,trait in enumerate(traits):
                    rows.append(dict(cohort=cohort,scope=scope,kernel=kernel,bandwidth_km=h,axis=axis,trait=trait,
                        **G.report(beta[:,i,t])))
        allA=A.sum(0);allB=XY.sum(0)
        beta=G.fit(allA[None],allB[None])[0]
        # Delete one taxon without refitting any observation-level moments.
        loo=G.fit(allA[None]-A,allB[None]-XY)
        for i,axis in enumerate(B.AXES):
            if not np.isfinite(beta[i]).all():continue
            den,num=residual_contribution(A,XY,i)
            np.testing.assert_allclose(den.sum(),1.,atol=1e-8)
            den=np.maximum(den,0.)
            for scope,mask in masks.items():
                for t,trait in enumerate(traits):
                    v=loo[mask,i,t];v=v[np.isfinite(v)]
                    contribution.append(dict(cohort=cohort,scope=scope,kernel=kernel,bandwidth_km=h,
                        axis=axis,trait=trait,partial_information_share=float(den[mask].sum()),
                        additive_global_slope=float(num[mask,t].sum()),
                        max_taxon_information_share=float(den[mask].max()),
                        top5_taxon_information_share=float(np.sort(den[mask])[-5:].sum()),
                        loo_global_min=float(v.min()) if len(v) else np.nan,
                        loo_global_max=float(v.max()) if len(v) else np.nan))
        for scope,delta in (("all_minus_mapped",cache["all",j]-cache["mapped",j]),
                            ("unmapped_minus_mapped",cache["unmapped",j]-cache["mapped",j])):
            for i,axis in enumerate(B.AXES):
                for t,trait in enumerate(traits):
                    contrast.append(dict(cohort=cohort,scope=scope,kernel=kernel,bandwidth_km=h,
                        axis=axis,trait=trait,comparison="coverage_contrast",**G.report(delta[:,i,t])))
    for j,h in enumerate(C.BANDWIDTH,start=1):
        far=j+len(C.BANDWIDTH)
        d={s:cache[s,far]-cache[s,j] for s in masks}
        d["all_minus_mapped"]=d["all"]-d["mapped"]
        d["unmapped_minus_mapped"]=d["unmapped"]-d["mapped"]
        for scope,delta in d.items():
            for i,axis in enumerate(B.AXES):
                for t,trait in enumerate(traits):
                    contrast.append(dict(cohort=cohort,scope=scope,kernel="far_minus_near",bandwidth_km=h,
                        axis=axis,trait=trait,comparison="scale_contrast",**G.report(delta[:,i,t])))
    if cohort=="joint":
        # Same global ordered anchors, seeds and bootstrap as the successful run.
        expected={6:-.01818301559,7:.03949612876,13:.3482528523,14:.396936762}
        for j,v in expected.items():
            np.testing.assert_allclose(cache["all",j][0,0,0],v,atol=1e-7,rtol=0)
    return coverage,support,rows,contribution,contrast

def main():
    p=argparse.ArgumentParser()
    for name in ("source","receipt","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    single,_=trait_cohorts(a.source)
    assert (len(single["angle"]),single["angle"].accepted_key.nunique())==(170066,244)
    out=[[] for _ in range(5)]
    for i,(cohort,df) in enumerate((("joint",d),("angle",single["angle"]))):
        for dst,src in zip(out,analyze(df,cohort,mean,sd,raw,mp,20261208+i*100000)):dst.extend(src)
        print("PASS matched-moment coverage attribution",cohort,flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    for name,rows in zip(("coverage","support","signed","contribution","contrasts"),out):
        f=pd.DataFrame(rows)
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(name+".csv"),index=False)
        if name in ("signed","contribution","contrasts"):
            f=f[f.axis.eq("annual_rain")&f.trait.eq("angle")]
        print(name.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    receipt=dict(status="mapping_attribution_diagnostic",source=prov,map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),
        bootstrap=G.BOOT,no_geographic_cells=True,no_taxon_cutoff=True,no_raw_exports=True,
        shared_global_pair_moments=True,descriptive_only=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS attribution diagnostic",flush=True)
if __name__=="__main__":main()
