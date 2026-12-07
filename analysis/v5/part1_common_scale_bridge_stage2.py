"""Stage 2 fixed support sensitivity; no private row-level output."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

BOOT=19999
ENDPOINTS=("joint3","joint2_angle_chroma")+B.TRAITS
COMPONENTS=B.COMPONENTS
MIN_TAXA=15

def filter_supported(t):
    geo=t["geo"]; w=t["w"]; z=t["z"]
    _,idx=np.unique(B.codes(geo,1),axis=0,return_inverse=True)
    n=int(idx.max())+1
    count=np.bincount(idx);mass=np.bincount(idx,weights=w);sq=np.bincount(idx,weights=w*w)
    # Count unique coordinates, not merely distinct images at the same point.
    _,first=np.unique(geo,axis=0,return_index=True)
    distinct=np.bincount(idx[first],minlength=n)
    good=(count>=5)&(distinct>=3)&(mass**2/sq>=3-1e-12)
    return good[idx]

def eligible(t):
    return len(t["z"])>=40 and len(np.unique(B.codes(t["geo"],1),axis=0))>=8 and len(np.unique(B.codes(t["geo"],5),axis=0))>=4

def subset(t,mask):
    return dict(z=t["z"][mask],geo=t["geo"][mask],w=B.norm(t["w"][mask]))

def equal(taxa):
    return [dict(z=t["z"],geo=t["geo"],w=np.full(len(t["z"]),1/len(t["z"]))) for t in taxa]

def select(taxa):
    selected=[]
    for t in taxa:
        mask=filter_supported(t)
        if mask.sum()<40:continue
        q=subset(t,mask)
        if eligible(q):selected.append(q)
    return selected

def noise(c):
    h=c["kish_inv"]
    if np.any(h>=1-1e-12):raise ValueError("UNSUPPORTED_MEAN_NOISE_CELL")
    return c["var"]*h[:,None]/(1-h[:,None])

def endpoints(v):
    return np.column_stack([v.sum(1),v[:,:2].sum(1),v])

def moments(c,correct):
    # Same pairs and predictors in both versions, correction preserves total.
    n=len(c["mass"]); k=30 if correct else 15
    sx=np.zeros(2);sy=np.zeros(k);xx=np.zeros((2,2));xy=np.zeros((2,k));mass=0.;pairs=0
    q=noise(c) if correct else None
    for start in range(0,n,128):
        stop=min(start+128,n)
        i,j=np.indices((stop-start,n));i=i.ravel()+start;j=j.ravel()
        keep=i<j;i,j=i[keep],j[keep]
        if not len(i):continue
        w=c["mass"][i]*c["mass"][j]
        diff=c["mu"][i]-c["mu"][j]
        x=np.column_stack([np.linalg.norm(diff[:,:5],axis=1)/np.sqrt(5),
                     np.log1p(B.great_circle(c["geo"][i],c["geo"][j])/100)])
        cent=endpoints(diff[:,5:]**2)
        spread=endpoints(c["var"][i]+c["var"][j])
        expected=cent+spread
        if correct:
            delta=endpoints(q[i]+q[j])
            y=np.column_stack([cent,spread,expected,cent-delta,spread+delta,expected])
        else:y=np.column_stack([cent,spread,expected])
        mass+=w.sum();pairs+=len(i)
        sx+=w@x;sy+=w@y;xx+=x.T@(x*w[:,None]);xy+=x.T@(y*w[:,None])
    if mass<=0:raise ValueError("NO_SUPPORTED_PAIR")
    xx=xx/mass-np.outer(sx/mass,sx/mass);xy=xy/mass-np.outer(sx/mass,sy/mass)
    np.testing.assert_allclose(xy[:,:5]+xy[:,5:10],xy[:,10:15],atol=1e-9)
    if correct:
        np.testing.assert_allclose(xy[:,15:20]+xy[:,20:25],xy[:,25:30],atol=1e-9)
        np.testing.assert_allclose(xy[:,10:15],xy[:,25:30],atol=1e-9)
    return xx,xy,pairs

def point(v):
    return dict(estimate=float(v[0]),lo=np.nan,hi=np.nan,p=np.nan,valid=0)

def distance(by,W,variant,correct,point_only=False):
    rows=[]
    for grain in (1,5):
        m=[moments(c,correct) for c in by[grain]]
        beta=B.slopes(B.aggregate(np.stack([r[0] for r in m]),W),B.aggregate(np.stack([r[1] for r in m]),W))
        for k,mode in enumerate(("raw","iid_corrected") if correct else ("raw",)):
            z=beta[:,:,15*k:15*(k+1)]
            np.testing.assert_allclose(z[:,:,:5]+z[:,:,5:10],z[:,:,10:15],atol=1e-8,equal_nan=True)
            if correct and k==1:np.testing.assert_allclose(z[:,:,10:15],beta[:,:,10:15],atol=1e-8,equal_nan=True)
            for p,pred in enumerate(("climate_rms","log_geographic_distance")):
                for j,comp in enumerate(COMPONENTS):
                    for t,end in enumerate(ENDPOINTS):
                        v=z[:,p,j*5+t]
                        inf=point(v) if point_only else B.report(v,variant=="supported_density100" and mode=="iid_corrected")
                        rows.append(dict(variant=variant,mode=mode,grain=grain,predictor=pred,component=comp,trait=end,
                                  taxa=len(m),cell_pairs=sum(r[2] for r in m),**inf))
    return rows

def boot(n):
    w=np.vstack([np.ones(n),np.random.default_rng(202612072).multinomial(n,np.full(n,1/n),size=BOOT)])
    return w/w.sum(1,keepdims=True)

def group_cells(taxa,mean,sd):
    return {g:[B.cell_moments((t["z"]-mean)/sd,t["geo"],t["w"],g) for t in taxa] for g in (1,5)}

def signed_point(taxa,by,mean,sd,variant):
    mu=np.stack([t["w"]@((t["z"]-mean)/sd) for t in taxa])
    between=B.cov(mu,np.full(len(taxa),1/len(taxa)))
    rows=[]
    for g in (1,5):
        local=np.mean([c["local"] for c in by[g]],axis=0)
        regional=np.mean([c["regional"] for c in by[g]],axis=0)
        mats=dict(local=local,regional=regional,within_taxon=local+regional,among_taxa=between)
        bs={k:B.slopes(v[None,:5,:5],v[None,:5,5:])[0] for k,v in mats.items()}
        bs["regional_minus_local"]=bs["regional"]-bs["local"]
        bs["among_taxa_minus_regional"]=bs["among_taxa"]-bs["regional"]
        for level,b in bs.items():
            for i,axis in enumerate(B.AXES):
                for j,tr in enumerate(B.TRAITS):
                    rows.append(dict(variant=variant,weight="density100",grain=g,level=level,axis=axis,trait=tr,**point([b[i,j]])))
    return rows

def holm(df,mask,expected):
    if "holm_p" not in df:df["holm_p"]=np.nan
    assert mask.sum()==expected
    df.loc[mask,"holm_p"]=multipletests(df.loc[mask,"p"].fillna(1),method="holm")[1]
    df.loc[df.p.isna(),"holm_p"]=np.nan

def main():
    B.BOOT=BOOT
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    c1,_=B.geo_aggregate(d,1,B.EXTRA);c5,_=B.geo_aggregate(d,5,B.EXTRA)
    common=set(c1.accepted_key)&set(c5.accepted_key)
    assert (len(set(c1.accepted_key)),len(set(c5.accepted_key)),len(common))==(63,31,31)
    d=d[d.accepted_key.isin(common)]
    assert len(d)==132998
    full,mean,sd=B.prepare(d,"density100")
    np.testing.assert_allclose(sd,[654.5956734273515,6.177209550004056,3.2156570083300156,292.0144549507852,23.558244033102213,42.7696742691359,13.542973597829107,.15286806112731482],rtol=1e-10)
    supported=select(full)
    A=[];R=[];D=[];C=[];coverage=[]
    for pop,taxa in (("full",full),("supported",supported)):
        coverage.append(dict(variant=pop,taxa=len(taxa),records=sum(len(t["z"]) for t in taxa),status="estimated" if len(taxa)>=MIN_TAXA else "insufficient_taxa"))
        if len(taxa)<MIN_TAXA:continue
        W=boot(len(taxa))
        for weight,ts in (("density100",taxa),("photo_equal",equal(taxa))):
            variant=pop+"_"+weight
            v,s,c,by=B.covariance_stage(ts,mean,sd,W,weight)
            for arr in (v,s,c):
                for row in arr:row["variant"]=variant
            A+=v;R+=s;C+=c
            D+=distance(by,W,variant,pop=="supported")
            print("PASS",variant,len(ts),sum(len(t["z"]) for t in ts),flush=True)
    if len(supported)>=MIN_TAXA:
        for sector in (0,1,2):
            ts=[]
            for t in supported:
                keep=geographic_sector(t["geo"][:,1])!=sector
                if keep.sum()<40:continue
                q=subset(t,keep)
                # sector boundaries align with historic 1°/5° grid, no partial cells
                if eligible(q):ts.append(q)
            variant="supported_density100_omit_sector_"+str(sector)
            coverage.append(dict(variant=variant,taxa=len(ts),records=sum(len(t["z"]) for t in ts),status="estimated" if len(ts)>=MIN_TAXA else "insufficient_taxa"))
            if len(ts)<MIN_TAXA:continue
            by=group_cells(ts,mean,sd)
            R+=signed_point(ts,by,mean,sd,variant)
            D+=distance(by,np.full((1,len(ts)),1/len(ts)),variant,True,True)
            print("PASS",variant,len(ts),flush=True)
    S=pd.DataFrame(R);F=pd.DataFrame(D)
    holm(S,S.variant.eq("full_density100"),180)
    if len(supported)>=MIN_TAXA:
        holm(S,S.variant.eq("supported_density100"),180)
        holm(F,F.variant.eq("supported_density100")&F["mode"].eq("iid_corrected"),60)
    else:F["holm_p"]=np.nan
    frames={"covariance":pd.DataFrame(A),"signed":S,"distance":F,"coverage":pd.DataFrame(C),"sample_support":pd.DataFrame(coverage)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(k+".csv"),index=False)
        if k=="covariance":f=f[(f.metric=="trace_share")&(f.grain=="nested")]
        elif k=="signed":f=f[((f.axis=="annual_rain")&(f.trait=="angle")|(f.axis=="precipitation_seasonality")&(f.trait=="chroma"))&f.level.isin(["local","regional","among_taxa","regional_minus_local","among_taxa_minus_regional"])]
        elif k=="distance":f=f[(f.trait.isin(["joint3","joint2_angle_chroma"]))&(f.predictor=="climate_rms")]
        print(k.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="exploratory_stage2_common_scale",source=prov,common_taxa=len(full),supported_taxa=len(supported),
                 common_records=len(d),supported_records=sum(len(t["z"]) for t in supported),bootstrap=BOOT,
                 support="fine cell >=5 records, >=3 distinct coordinates, Kish>=3; taxon >=40 records, >=8 fine cells, >=4 coarse cells",
                 signed_family_per_density_cohort=180,distance_family_supported_corrected=60,scale_same_stage1=True,
                 iid_correction_diagnostic_only=True,spatial_leave_sector_point_only=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT_BEGIN\n"+json.dumps(receipt)+"\nRECEIPT_END",flush=True)
    print("PASS stage2 fixed-support robustness",flush=True)
if __name__=="__main__":main()
