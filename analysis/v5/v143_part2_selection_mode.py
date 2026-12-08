"""Exploratory uncertainty of geographic-weighted relative representation, NOT fitness."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_full_redistribution as red
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_controlled_aggregation as ag
from analysis.v5 import v143_part2_geographic_standardized as geo
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_selection_mode"
B=199
SEED=20261208
DEFS=("raw_core95","old_core95","raw_density_surplus","geographic_core95")
TRAITS=raw.TRAITS

def weights(fr,ll,g):
    cell=ag.cell_ids(fr,"degree1")
    w=np.zeros(len(fr))
    for k in np.unique(g):
        for lab in (0,1):
            ix=(g==k)&(ll==lab)
            assert ix.any()
            _,inv,cnt=np.unique(cell[ix],return_inverse=True,return_counts=True)
            w[ix]=1/(len(cnt)*cnt[inv])
            assert np.isclose(w[ix].sum(),1)
    assert np.all(w>0)
    return w

def coefficient_only(z,y,g,w):
    _,ix=np.unique(g,return_inverse=True)
    ng=ix.max()+1
    X=np.column_stack([z,z*z,np.eye(ng)[ix]])
    w=w/w.mean()
    sc=np.sqrt(np.average(X*X,weights=w,axis=0))
    if np.any(sc<=1e-12) or len(y)<=X.shape[1]:raise ValueError("constant/rank")
    X=X/sc
    if np.linalg.matrix_rank(X)<X.shape[1]:raise ValueError("rank")
    fit=sm.GLM(y,X,family=sm.families.Binomial(),freq_weights=w).fit(maxiter=100,tol=1e-9)
    if not fit.converged or not np.isfinite(fit.params).all():raise ValueError("nonconvergence")
    p=fit.fittedvalues
    H=X.T@((w*p*(1-p))[:,None]*X)
    if np.linalg.cond(H)>1e12:raise ValueError("ill-conditioned")
    return fit.params[:6]/sc[:6]

def tail_freq(x,y,w,q20,q80):
    a=[]
    for k in (0,1):
        ix=y==k
        a.append(np.stack([np.average(x[ix]<q20,weights=w[ix],axis=0),
                           np.average(x[ix]>=q80,weights=w[ix],axis=0)]))
    return a

def metrics(beta,a):
    low,high=a[1]-a[0]
    return dict(linear=beta[:3],quadratic=beta[3:],
        log_ratio_minus1=-beta[:3]+beta[3:],log_ratio_plus1=beta[:3]+beta[3:],
        low_diff=low,middle_diff=-low-high,high_diff=high)

def compare(sp,definition,sn,si,ll,ref,out,seed):
    native=sn[raw.cols()].to_numpy(float)
    center=np.median(native,axis=0);scale=native.std(0)
    assert np.all(scale>0)
    qs=np.quantile(native,[.05,.2,.8,.95],axis=0)
    g0=np.array([f"{a}:{b}" for a,b in zip(raw.region(si),raw.block(si))])
    keep=red.both_classes(g0,ll,raw.local_support(si,ll)&(ll>=0))
    fr=si.loc[keep].reset_index(drop=True);y=ll[keep];g=g0[keep]
    x=fr[raw.cols()].to_numpy(float);z=(x-center)/scale
    counts=np.bincount(y,minlength=2)
    blocks=raw.block(fr);users=fr.user_id.to_numpy();ids,bi=np.unique(blocks,return_inverse=True)
    nb=len(ids);nu=len(np.unique(users))
    meta=dict(species=sp,definition=definition,records=len(fr),analogous=int(counts[0]),
              novel=int(counts[1]),blocks=nb,observers=nu,strata=len(np.unique(g)))
    if len(fr)<60 or min(counts)<20 or meta["strata"]<3:
        if definition!="geographic_core95":raise ValueError("previous cohort lost")
        out["support"].append(dict(**meta,status="insufficient_support",valid=0,planned=0));return
    w=weights(fr,y,g)
    beta,cov,df=red.conditional(z,y,g,blocks,users,w)
    np.testing.assert_allclose(coefficient_only(z,y,g,w),beta,rtol=1e-8,atol=1e-9)
    a=tail_freq(x,y,w,qs[1],qs[2]);point=metrics(beta,a)
    if definition!="geographic_core95":
        rr=ref[(ref.species==sp)&(ref.definition==definition)&(ref.weight=="shared_stratum_cell")]
        assert len(rr)==3
        for j,tr in enumerate(TRAITS):
            v=rr[rr.trait==tr].iloc[0]
            assert (v.records,v.analogous,v.novel)==(len(fr),counts[0],counts[1])
            np.testing.assert_allclose([beta[j],beta[j+3],a[0][0,j],a[0][1,j],a[1][0,j],a[1][1,j]],
                [v.linear,v.quadratic,v.analogous_low,v.analogous_high,v.novel_low,v.novel_high],rtol=1e-7,atol=1e-8)
    for j,tr in enumerate(TRAITS):
        b,c=beta[j],beta[j+3];lo,hi=(qs[[0,3],j]-center[j])/scale[j]
        peak=-b/(2*c) if c<0 else np.nan
        row=dict(**meta,trait=tr,**{k:v[j] for k,v in point.items()},
            native_z05=lo,native_z95=hi,concave_peak_z=peak,peak_inside_native_q05_q95=bool(np.isfinite(peak) and lo<=peak<=hi),
            covariance_status="available" if cov is not None else "unavailable")
        if cov is not None:
            ix=[j,j+3];v=cov[np.ix_(ix,ix)]
            for k,h in (("linear",np.array([1.,0.])),("quadratic",np.array([0.,1.])),
                        ("log_ratio_minus1",np.array([-1.,1.])),("log_ratio_plus1",np.array([1.,1.]))):
                se=np.sqrt(max(float(h@v@h),0));delta=t.ppf(.975,df)*se
                row[k+"_lo"]=point[k][j]-delta;row[k+"_hi"]=point[k][j]+delta
        out["point"].append(row)
        for at in (-1,0,1):
            for lab in (0,1):
                m=(abs(z[:,j]-at)<=.2)&(y==lab)
                out["anchors"].append(dict(**meta,trait=tr,anchor=at,climate_class=lab,
                    anchor_records=int(m.sum()),anchor_blocks=len(np.unique(blocks[m]))))
    valid=[];planned=B if nb>=10 and nu>=10 else 0
    if planned:
        rng=np.random.default_rng(seed)
        for k in range(B):
            mult=rng.multinomial(nb,np.ones(nb)/nb)[bi]
            ix=mult>0;ww=w[ix]*mult[ix]
            try:
                bb=coefficient_only(z[ix],y[ix],g[ix],ww)
                aa=tail_freq(x[ix],y[ix],ww,qs[1],qs[2])
                mm=metrics(bb,aa)
                if not all(np.isfinite(v).all() for v in mm.values()):continue
            except (ValueError,np.linalg.LinAlgError,RuntimeError,red.PerfectSeparationError):continue
            valid.append(mm)
            for j,tr in enumerate(TRAITS):
                out["bootstrap"].append(dict(species=sp,definition=definition,draw=k+1,trait=tr,**{key:v[j] for key,v in mm.items()}))
    status="conditional_interval" if len(valid)>=190 else ("insufficient_valid_draws" if planned else "insufficient_blocks")
    out["support"].append(dict(**meta,status=status,valid=len(valid),planned=planned))
    for j,tr in enumerate(TRAITS):
        for key,v in point.items():
            row=dict(**meta,trait=tr,endpoint=key,estimate=v[j],valid=len(valid),planned=planned,status=status)
            if len(valid)>=190:row["lo"],row["hi"]=np.quantile([m[key][j] for m in valid],[.0125,.9875])
            out["intervals"].append(row)
    print(sp,definition,status,"records",len(fr),"blocks",nb,"valid draws",len(valid),flush=True)

def species(sp,f,env,ref_ids,ref,out,index):
    cf=f.dropna(subset=list(r.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in r.RANGES]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in r.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,full.OLD_D[sp],atol=1e-5)
    nat,inv=full.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[raw.eligible(f.loc[f.range_state==k]) for k in r.RANGES]
    assert (len(sn),len(si))==full.COUNTS[sp]
    lab=full.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==geo.EXPECTED[sp]
    bn=geo.pca_density(tr,edges,en,sn0,geo.cell_weights(sn0,"degree1"))
    bi=geo.pca_density(tr,edges,ei,si0,geo.cell_weights(si0,"degree1"))
    labs=(lab,full.labels(si,tr,edges,oldnat,oldinv,"core95"),
          full.labels(si,tr,edges,nat,inv,"surplus"),full.labels(si,tr,edges,bn,bi,"core95"))
    for j,(definition,ll) in enumerate(zip(DEFS,labs)):
        compare(sp,definition,sn,si,ll,ref,out,SEED+100*index+j)

def self_test():
    rng=np.random.default_rng(123)
    z=rng.normal(size=(600,3));p=1/(1+np.exp(-(.25*z[:,0]-.3*z[:,0]**2)))
    y=rng.binomial(1,p);g=np.repeat(np.arange(12).astype(str),50);b=np.repeat(np.arange(12),50)
    users=np.arange(600).astype(str);w=rng.uniform(.2,2,600)
    a,_,_=red.conditional(z,y,g,b,users,w)
    np.testing.assert_allclose(coefficient_only(z,y,g,w),a,rtol=1e-8,atol=1e-9)
    q=np.quantile(z,[.2,.8],axis=0)
    m=metrics(a,tail_freq(z,y,w,q[0],q[1]))
    np.testing.assert_allclose(m["low_diff"]+m["middle_diff"]+m["high_diff"],0)
    print("same-model coefficient replay and tail decomposition passed",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    ref=pd.read_csv(r.ROOT/"private/controlled_aggregation_local.csv")
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("point","anchors","bootstrap","support","intervals")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,ref,out,i)
    for k,rows in out.items():
        if rows:pd.DataFrame(rows).to_csv(OUT/(k+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,new_p_values=0,
        analysis="post-result relative representation uncertainty; NOT relative fitness",definitions=DEFS,
        paired_block_draws=B,prior_geographic_point_replay="passed",weight="shared_stratum_cell"),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
