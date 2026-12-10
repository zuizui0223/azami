"""R4 fixed native-region calibration of signed phenotype composition.
Replay original A cohort and depth16 trait TV, no new models or protected exports.
"""
import hashlib
import json
import zipfile
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from analysis.v5 import part2_unconditioned_niche_phenotype as U

S,R,F,A,N,T=U.S,U.R,U.F,U.A,U.N,U.T
OUT=A.ROOT/"part2_native_calibrated_redistribution"
ARCHIVE=A.ROOT/"private/part2_A_16363638749.zip"
SHA="ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f"
KEY=U.KEY
TRAITS=S.TRAITS
ENDPOINTS=tuple(f"{kind}_{t}" for kind in ("mean","variance","low","high") for t in TRAITS)+("trace",)
MODES=("record","observer","depth16")
COUNTS={"Cirsium arvense":(40,50),"Cirsium vulgare":(37,74)}

def stats(y,w,cut):
    assert len(y)==len(w) and np.isclose(w.sum(),1.) and np.isfinite(y).all()
    mu=w@y
    var=w@((y-mu)**2)
    return np.r_[mu,var,w@(y<cut[0]),w@(y>cut[1]),var.sum()]

def group_support(meta,n,i,draws):
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=U.HALF
    return dict(**meta,reference_records=len(n["ix"]),target_records=len(i["ix"]),
        reference_observers=len(n["users"]),target_observers=len(i["users"]),
        shared_observers=len(np.intersect1d(n["users"],i["users"])),
        reference_half0=len(n["uf"][0]),reference_half1=len(n["uf"][1]),
        target_half0=len(i["uf"][0]),target_half1=len(i["uf"][1]),
        eligible=ok,split_eligible=split,depth16_eligible=draws is not None,
        status="descriptive" if ok else "insufficient_records_or_observers")

def compare(meta,n,i,y,cut,fold,old,rows,drawrows,support):
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=U.HALF
    draws=U.depth_draws(meta["species"],meta,n,i) if split else None
    support.append(group_support(meta,n,i,draws))
    key=tuple(meta[k] for k in KEY)
    if key not in old.index:return
    assert draws is not None and len(draws)==4
    base=old.loc[key]
    assert len(base)==3 and set(base.weight)==set(MODES)
    w=np.ones(2*U.HALF)/(2*U.HALF)
    ds=[];rs=[];ts=[];tvs=[]
    for k,(a,b) in enumerate(draws):
        r=stats(y[a],w,cut);t=stats(y[b],w,cut)
        tv=U.geometry(U.hdr(y[a],w),U.hdr(y[b],w))["TV"]
        ds.append(t-r);rs.append(r);ts.append(t);tvs.append(tv)
        for j,e in enumerate(ENDPOINTS):
            drawrows.append(dict(**meta,draw=k,endpoint=e,reference=r[j],target=t[j],delta=t[j]-r[j],trait_TV=tv))
    expected=1-float(base.loc[base.weight=="depth16","trait3"].iloc[0])
    err=abs(np.mean(tvs)-expected)
    assert err<1e-8,("depth16_TV_replay",meta,err)
    for mode in MODES:
        r0=base.loc[base.weight==mode].iloc[0]
        for field in ("reference_records","target_records","reference_observers","target_observers"):
            assert int(r0[field])==support[-1][field]
        hv=None
        if mode=="depth16":
            r=np.mean(rs,axis=0);t=np.mean(ts,axis=0);d=np.asarray(ds)
        else:
            r=stats(y[n["ix"]],n["weights"][mode],cut)
            t=stats(y[i["ix"]],i["weights"][mode],cut)
            d=np.asarray([t-r])
            if mode=="observer":
                hv=[]
                for h in (0,1):
                    a=fold[n["ix"]]==h;b=fold[i["ix"]]==h
                    p=n["weights"][mode][a];q=i["weights"][mode][b]
                    hv.append(stats(y[i["ix"][b]],q/q.sum(),cut)-stats(y[n["ix"][a]],p/p.sum(),cut))
                hv=np.array(hv)
        np.testing.assert_allclose(d.mean(0),t-r,atol=1e-12)
        for j,e in enumerate(ENDPOINTS):
            rows.append(dict(**meta,weight=mode,endpoint=e,reference=r[j],target=t[j],delta=t[j]-r[j],
                draw_min=d[:,j].min(),draw_max=d[:,j].max(),trait_TV=1-float(r0.trait3),
                annual_TV=1-float(r0.annual3),flowering_TV=1-float(r0.flowering3),
                target_records=int(r0.target_records),target_observers=int(r0.target_observers),
                half0_delta=hv[0,j] if hv is not None else np.nan,
                half1_delta=hv[1,j] if hv is not None else np.nan,
                depth_TV_replay_error=err))

def species(sp,sn,si,old,out):
    frame=pd.concat([sn,si],ignore_index=True);n=len(sn);m=len(si)
    assert len(TRAITS)==3 and TRAITS==("chroma","angle","outline")
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0);y=np.vstack((y,z))
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    ng=U.group(ni,user,fold)
    for scale,region,continent,mask in S.groups(si):
        if scale!="TDWG3":continue
        meta=dict(species=sp,comparison="introduced_vs_native",scale=scale,region=region,continent=continent)
        compare(meta,ng,U.group(ii[mask],user,fold),y,cut,fold,old,*out)
    for scale,region,continent,mask in S.groups(sn):
        if scale!="TDWG3":continue
        meta=dict(species=sp,comparison="native_leave_region_out",scale=scale,region=region,continent=continent)
        compare(meta,U.group(ni[~mask],user,fold),U.group(ni[mask],user,fold),y,cut,fold,old,*out)
    print(sp,"native calibration complete",flush=True)

def summarize(d):
    rows=[];omits=[]
    for (sp,w,e),g in d.groupby(["species","weight","endpoint"],sort=True):
        n=g[g.comparison=="native_leave_region_out"];i=g[g.comparison=="introduced_vs_native"]
        a=n.delta.to_numpy();b=i.delta.to_numpy()
        assert (len(a),len(b))==COUNTS[sp]
        q05,q10,q50,q90,q95=np.quantile(a,[.05,.1,.5,.9,.95])
        pair=b[:,None]-a
        row=dict(species=sp,weight=w,endpoint=e,native_regions=len(a),introduced_regions=len(b),
            native_mean=a.mean(),introduced_mean=b.mean(),excess=b.mean()-a.mean(),
            native_median=q50,introduced_median=np.median(b),
            native_q05=q05,native_q10=q10,native_q90=q90,native_q95=q95,
            introduced_below_q05=int((b<q05).sum()),introduced_below_q10=int((b<q10).sum()),
            introduced_above_q90=int((b>q90).sum()),introduced_above_q95=int((b>q95).sum()),
            native_negative=int((a<0).sum()),native_positive=int((a>0).sum()),
            introduced_negative=int((b<0).sum()),introduced_positive=int((b>0).sum()),
            probability_intro_larger=float((pair>0).mean()+.5*(pair==0).mean()))
        if w=="observer":
            for label,v in (("native",n),("introduced",i)):
                row[label+"_both_halves_negative"]=int(((v.half0_delta<0)&(v.half1_delta<0)).sum())
                row[label+"_both_halves_positive"]=int(((v.half0_delta>0)&(v.half1_delta>0)).sum())
        vals=[]
        for label,v,o in (("native",n,i),("introduced",i,n)):
            for c in sorted(v.continent.unique()):
                z=v[v.continent!=c]
                if z.empty:continue
                value=o.delta.mean()-z.delta.mean() if label=="native" else z.delta.mean()-o.delta.mean()
                vals.append(value)
                omits.append(dict(species=sp,weight=w,endpoint=e,omitted_range=label,omitted_continent=c,
                    retained_regions=len(z),excess=value))
        row.update(omission_n=len(vals),omission_min=min(vals) if vals else np.nan,omission_max=max(vals) if vals else np.nan)
        rows.append(row)
    return pd.DataFrame(rows),pd.DataFrame(omits)

def self_test():
    y=np.array([[0.,1.,2.],[2.,3.,4.]])
    w=np.ones(2)/2;cut=np.array([[1.,2.,3.],[1.,2.,3.]])
    v=stats(y,w,cut)
    np.testing.assert_allclose(v[:6],[1,2,3,1,1,1])
    np.testing.assert_allclose(v[6:12],.5)
    assert v[-1]==3 and len(v)==13
    np.testing.assert_allclose(stats(y,w,cut)-stats(y,w,cut),0.)
    print("PASS thirteen signed endpoint, weighted variance trace and frequency identities",flush=True)
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
        old_s=pd.read_csv(z.open("support.csv"),dtype={"region":str,"continent":str})
    old=old[(old.scale=="TDWG3")&(old.complete_weights==3)].set_index(KEY)
    assert len(old)==603 and old.index.nunique()==201
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    rows=[];drawrows=[];supp=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        species(sp,sn,si,old,(rows,drawrows,supp))
    assert total==161089
    support=pd.DataFrame(supp)[old_s.columns]
    pd.testing.assert_frame_equal(support.sort_values(KEY).reset_index(drop=True),
        old_s[old_s.scale=="TDWG3"].sort_values(KEY).reset_index(drop=True),check_dtype=False)
    d=pd.DataFrame(rows);draw=pd.DataFrame(drawrows)
    assert len(d)==201*3*13 and len(draw)==201*4*13
    assert not d.duplicated(KEY+["weight","endpoint"]).any()
    assert not draw.duplicated(KEY+["draw","endpoint"]).any()
    np.testing.assert_allclose(d.delta,d.target-d.reference,atol=1e-12)
    q=d.pivot(index=KEY+["weight"],columns="endpoint",values="delta")
    np.testing.assert_allclose(q.trace,q[[f"variance_{k}" for k in TRAITS]].sum(1),atol=1e-10)
    summ,omit=summarize(d)
    assert len(summ)==78
    for name,v in (("support",support),("regional",d),("draws",draw),("summary",summ),("omissions",omit)):
        assert not set(v)&{"obs_id","user_id","latitude","longitude","siteid"}
        v.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",cohort=total,groups=201,
        weights=MODES,endpoint_count=13,rows=len(d),draw_rows=len(draw),summary_rows=len(summ),
        depth_TV_max_error=float(d.depth_TV_replay_error.max()),original_A_SHA256=SHA,
        native_region_calibration_not_causal=True,no_pvalues=True,aggregate_only=True),indent=2)+"\n")
    print(summ[["species","weight","endpoint","native_mean","introduced_mean","excess","probability_intro_larger"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
