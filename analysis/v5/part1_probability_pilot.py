"""Part I probability mass pilot: native regional resemblance and signed composition.
Original 1/5 degree climate medians, scaling and two-sided 8-cell x24 comparison
structure. Regional trait distributions retain all eligible records within a cell.
A distinct-record distance requires n>=2; R1 uses taxa with >=8 such cells.
R2 retains all occupied cells, including singletons, and all eligible taxa.
Never exports taxa, cells, coordinates or record identifiers.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import probability_distribution_pilot as P
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_bidirectional_distance as D
from analysis.v5 import part1_all_eligible as A
from analysis.v4.s1_climate_trait_hypervolume import standardise_cells
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

METRICS=("distinct_l2","tv_plugin","median_distance")
NBOOT=1999
SIGNED_BOOT=9999
AXES=B.AXES
TRAITS=B.TRAITS
CLIM=B.CLIMATE+B.EXTRA

def regional(d,degree,cut):
    legacy,_=B.geo_aggregate(d,degree,B.EXTRA)
    _,scale=standardise_cells(legacy,B.EXTRA)
    legacy_names=set(legacy.accepted_key)
    assert (len(legacy_names),len(legacy))=={1:(63,7117),5:(31,814)}[degree]
    work=d.copy()
    work["_a"],work["_b"]=B.codes(work[["latitude","longitude"]].to_numpy(float),degree).T
    taxa=[]
    for name,g in work.groupby("accepted_key",sort=True):
        coords=[];xs=[];med=[];ct=[];rel=[];nn=[]
        reference=g[list(B.PHENOTYPE)].to_numpy(float)
        cr=np.quantile(reference,[.2,.8],axis=0)
        for _,q in g.groupby(["_a","_b"],sort=True):
            v=q[list(B.PHENOTYPE)].to_numpy(float)
            xy=q[list(CLIM)].median().to_numpy(float)
            y=np.median(v,axis=0)
            xs.append([(xy[j]-scale["global_mean"][k])/scale["global_sd"][k] for j,k in enumerate(CLIM)])
            med.append([(y[j]-scale["global_mean"][k])/scale["global_sd"][k] for j,k in enumerate(B.PHENOTYPE)])
            coords.append(q[["latitude","longitude"]].median().to_numpy(float))
            ct.append(P.counts(v,cut))
            rel.append(np.array(P.counts(v,cr)[1:])/len(v))
            nn.append(len(v))
        geo=np.stack(coords)
        counts=[np.stack([c[j] for c in ct]) for j in range(4)]
        taxa.append(dict(legacy=name in legacy_names,x=np.asarray(xs),y=np.asarray(med),geo=geo,
            counts=counts,relative=np.stack(rel),n=np.asarray(nn),ties=int((cr[0]>=cr[1]).sum()),
            sector=int(np.bincount(geographic_sector(geo[:,1]),minlength=3).argmax())))
    assert sum(t["n"].sum() for t in taxa)==len(d)
    return taxa

def select(t):
    keep=np.flatnonzero(t["n"]>=2)
    if len(keep)<D.RAREFY:return None
    return dict(sector=t["sector"],x=t["x"][keep],y=t["y"][keep],geo=t["geo"][keep],
                counts=[c[keep] for c in t["counts"]],n=t["n"][keep])

def group_data(a,b,ia,ib,within):
    if within:
        i,j=np.triu_indices(len(ia),1)
    else:i,j=np.indices((len(ia),len(ib))).reshape(2,-1)
    i,j=ia[i],ib[j]
    delta=np.abs(a["x"][i]-b["x"][j])
    geo=np.log1p(D.great_circle(a["geo"][i],b["geo"][j])/100)
    x=np.column_stack([np.linalg.norm(delta,axis=1)/np.sqrt(5),geo])
    axes=np.column_stack([delta,geo])
    med=np.abs(a["y"][i]-b["y"][j])
    med=np.column_stack([np.linalg.norm(med,axis=1),med])
    ys=[np.column_stack([fun(c[i],e[j]) for c,e in zip(a["counts"],b["counts"])])
        for fun in (P.distinct_l2,P.tv)]+[med]
    return x,axes,ys

def assemble(taxa,within):
    sector=np.array([t["sector"] for t in taxa])
    i,j=D.groups_for(sector,within)
    n=len(i);k=len(METRICS)
    xx=np.zeros((n,2,2));xy=np.zeros((k,n,2,4));yy=np.zeros((k,n,4))
    ax=np.zeros((n,6,6));axy=np.zeros((k,n,6,4))
    ac=np.zeros((k,n,4));tight=ac.copy();nc=np.zeros(n,int);nt=nc.copy();matched=nc.copy()
    rng=np.random.default_rng(20261109)
    for _ in range(D.DRAWS):
        ids=[rng.choice(len(t["x"]),D.RAREFY,replace=False) for t in taxa]
        for g,(a,b) in enumerate(zip(i,j)):
            x,z,ys=group_data(taxa[a],taxa[b],ids[a],ids[b],within)
            xc=x-x.mean(0);zc=z-z.mean(0)
            xx[g]+=xc.T@xc/len(x);ax[g]+=zc.T@zc/len(x)
            for m,y in enumerate(ys):
                yc=y-y.mean(0)
                xy[m,g]+=xc.T@yc/len(x);yy[m,g]+=(yc**2).mean(0)
                axy[m,g]+=zc.T@yc/len(x)
                con=D.analogue_contrast(x,y)
                con2=D.analogue_contrast(x,y,np.log(1.10))
                if con is not None:
                    ac[m,g]+=con[0]
                    if m==0:nc[g]+=1;matched[g]+=con[1]
                if con2 is not None:
                    tight[m,g]+=con2[0]
                    if m==0:nt[g]+=1
    ac=np.divide(ac,nc[None,:,None],out=np.full_like(ac,np.nan),where=nc[None,:,None]>0)
    tight=np.divide(tight,nt[None,:,None],out=np.full_like(tight,np.nan),where=nt[None,:,None]>0)
    common=dict(i=i,j=j,sector=sector,xx=xx/D.DRAWS,ok=nc>=12,ok_tight=nt>=12,nc=nc,matched_cells=matched)
    return [dict(common,xy=xy[m]/D.DRAWS,yy=yy[m]/D.DRAWS,ac=ac[m],ac_tight=tight[m]) for m in range(k)],ax/D.DRAWS,axy/D.DRAWS

def distance(taxa,degree,out,axisout,support):
    if len(taxa)<3:
        support.append(dict(degrees=degree,taxa=len(taxa),status="insufficient_taxa"));return
    for within in (True,False):
        aa,ax,axy=assemble(taxa,within)
        ref=aa[0];i,j=ref["i"],ref["j"];sec=ref["sector"]
        level="within_taxon" if within else "cross_sector_taxon_pair"
        support.append(dict(degrees=degree,level=level,taxa=len(taxa),cells=sum(len(t["n"]) for t in taxa),
                            records=sum(int(t["n"].sum()) for t in taxa),groups=len(i),
                            analogue_groups=int(ref["ok"].sum()),status="estimated"))
        if not len(i):continue
        W=D.taxon_weights(sec,NBOOT,np.random.default_rng(D.SEED));B.BOOT=NBOOT
        eligible=np.ones(len(i),bool)
        for m,metric in enumerate(METRICS):
            rows=D.summarize(aa[m],degree,within,nboot=NBOOT)
            out.extend(dict(r,metric=metric) for r in rows)
            C=A.weighted_groups(axy[m],W,i,j,within,eligible)
            M=A.weighted_groups(ax,W,i,j,within,eligible)
            if D.support(i,j,eligible):
                coef=A.safe_slopes(M,C)
            else:coef=np.full((len(W),6,4),np.nan)
            for h,axis in enumerate((*AXES,"geographic_distance")):
                for l,endpoint in enumerate(D.ENDPOINTS):
                    axisout.append(dict(degrees=degree,level=level,metric=metric,axis=axis,endpoint=endpoint,
                                        **B.report(coef[:,h,l],metric=="distinct_l2")))

def signed(taxa,degree,scope,out):
    """Linear probability projections, pp per common climate SD; not probability forecasts."""
    if len(taxa)<3:return
    B.BOOT=SIGNED_BOOT
    W=A.norm_rows(np.vstack([np.ones(len(taxa)),np.random.default_rng(20261208+degree).multinomial(
        len(taxa),np.full(len(taxa),1/len(taxa),size=SIGNED_BOOT)]))
    for mode in ("absolute","relative","median"):
        mats=[];mu=[]
        for t in taxa:
            if mode=="median":y=t["y"]
            elif mode=="relative":y=t["relative"][:,:,[0,2]].reshape(len(t["n"]),6)
            else:y=np.stack([P.normalize(c)[:,[0,2]] for c in t["counts"][1:]],axis=1).reshape(len(t["n"]),6)
            z=np.column_stack([t["x"],y])
            # Equal occupied-cell mass within each taxon, equal taxon mass across taxa.
            w=np.full(len(z),1/len(z));mats.append(B.cov(z,w));mu.append(w@z)
        V=B.aggregate(np.stack(mats),W);M=B.batched_cov(np.stack(mu),W)
        levels={"within_taxon_regional":A.safe_slopes(V[:,:5,:5],V[:,:5,5:]),
                "between_taxon_means":A.safe_slopes(M[:,:5,:5],M[:,:5,5:])}
        if mode=="relative":levels.pop("between_taxon_means")
        for level,v in levels.items():
            for h,axis in enumerate(AXES):
                for j,trait in enumerate(TRAITS):
                    for l,term in enumerate(("median",) if mode=="median" else ("low","high")):
                        k=j if mode=="median" else 2*j+l
                        primary=scope=="all_eligible" and mode=="absolute"
                        f=B.report(v[:,h,k],primary)
                        out.append(dict(degrees=degree,scope=scope,mode=mode,level=level,axis=axis,
                            trait=trait,component=term,taxa=len(taxa),cells=sum(len(t["n"]) for t in taxa),
                            records=sum(int(t["n"].sum()) for t in taxa),**f))

def adjust(frame,mask,p_col,out_col):
    if out_col not in frame:frame[out_col]=np.nan
    if mask.any():
        p=frame.loc[mask,p_col]
        frame.loc[mask,out_col]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)

def self_test():
    P.self_test()
    a=dict(x=np.zeros((2,5)),y=np.zeros((2,3)),geo=np.array([[1,2],[1,3]]),
           counts=[np.array([[4,0],[0,4]]) for _ in range(4)],n=np.array([4,4]),sector=0)
    _,_,y=group_data(a,a,np.array([0,1]),np.array([0,1]),True)
    np.testing.assert_allclose(y[0],2);np.testing.assert_allclose(y[1],1);np.testing.assert_allclose(y[2],0)
    print("Part I paired distribution distance checks passed")

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    d,prov=B.load_source(args.source,args.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    w=d.accepted_key.map(1/d.accepted_key.value_counts()).to_numpy(float)
    cut=P.cuts(d[list(B.PHENOTYPE)].to_numpy(float),[.2,.8],w)
    dist=[];axis=[];s=[];sup=[];coverage=[]
    for deg in (1,5):
        taxa=regional(d,deg,cut)
        legacy=[t for t in taxa if t["legacy"]]
        supported=[q for t in legacy if (q:=select(t)) is not None]
        coverage.append(dict(degrees=deg,all_taxa=len(taxa),all_records=len(d),all_cells=sum(len(t["n"]) for t in taxa),
            legacy_taxa=len(legacy),legacy_cells=sum(len(t["n"]) for t in legacy),
            legacy_records=sum(int(t["n"].sum()) for t in legacy),
            legacy_singletons=sum(int((t["n"]==1).sum()) for t in legacy),
            distance_taxa=len(supported),distance_cells=sum(len(t["n"]) for t in supported),
            distance_records=sum(int(t["n"].sum()) for t in supported),
            relative_degenerate_cutpoint_taxon_traits=sum(t["ties"] for t in taxa)))
        distance(supported,deg,dist,axis,sup)
        signed(taxa,deg,"all_eligible",s);signed(legacy,deg,"legacy_eligible",s)
    df=pd.DataFrame(dist);ax=pd.DataFrame(axis);sf=pd.DataFrame(s)
    if len(df):
        for joint in (True,False):
            adjust(df,df.metric.eq("distinct_l2")&(df.endpoint.eq("joint")==joint),"bootstrap_p","holm")
        df.loc[~df.metric.eq("distinct_l2"),"bootstrap_p"]=np.nan
    if len(ax):
        for joint in (True,False):
            adjust(ax,ax.metric.eq("distinct_l2")&(ax.endpoint.eq("joint")==joint),"p","holm")
    adjust(sf,sf.scope.eq("all_eligible")&sf["mode"].eq("absolute"),"p","holm")
    args.out.mkdir(parents=True,exist_ok=True)
    for name,f in (("coverage",pd.DataFrame(coverage)),("pair_support",pd.DataFrame(sup)),
                    ("R1_distances",df),("R1_climate_axes",ax),("R2_frequency_slopes",sf)):
        f.to_csv(args.out/(name+".csv"),index=False)
        if name=="coverage" or name=="pair_support":print(f.to_string(index=False),flush=True)
        elif name=="R1_distances" and len(f):print(f[(f.endpoint=="joint")&(f.metric=="distinct_l2")].to_string(index=False),flush=True)
        elif name=="R2_frequency_slopes":print(f[(f.scope=="all_eligible")&(f["mode"]=="absolute")&(f.trait=="chroma")].to_string(index=False),flush=True)
    (args.out/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=prov,
        cutpoints=cut.tolist(),traits=TRAITS,cutpoint_target="equal taxon native photos, 20/80 percentiles",
        R1="legacy taxon-cell cohorts; n>=2 cell; >=8 supported cells; fixed rarefaction; median and TV comparison",
        R2="all occupied cells, all eligible taxa; equal cell and equal taxon linear probability projections; legacy sensitivity",
        distance_bootstrap=NBOOT,signed_bootstrap=SIGNED_BOOT,aggregate_only=True,
        independent_record_assumption_not_verified=True,observational_not_causal=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
