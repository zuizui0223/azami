"""Describe the real observations supporting the original core95 trait-space extension.

R density cutoffs are recovered from the verified replay artifact. Both Gaussian
membership approaches are evaluated on the same original cell medians. Only
aggregate group/axis summaries are exported. No new significance search.
"""
from pathlib import Path
import json,hashlib,zipfile,io,sys
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from analysis.v5.v143_gaussian_membership_bridge import (
    ROOT,EXPECTED,VARIABLES,T,SEED,authority_source,angular_cells,background_mesh,
    apply_original_five_CHELSA,make_joint_cells,make_cells,_background_species_audit,
    _pca_env_2d,_probability_content,fit,assess,nearest_residual,check)
OUT=ROOT/"core95_boundary_profile"
RZIP=Path("work/r_membership_reference.zip")
GZIP=Path("work/gaussian_membership_reference.zip")
R_SHA="e3d4b2b5b4c1a22f9f2f8fdd468892db3791b469d7cbb485600b84a97d2a2d1a"
G_SHA="b0ad86832341e7d8f48b1be5e1c8c5b5abc54bc7eb36b88cea4a7e29032a875f"
NAMES=tuple(VARIABLES)+("angle","chroma","outline")
GROUPS=("shared_native_novel_HDR","native_only_HDR","novel_only_HDR","outside_both_HDR")

def load_ref(path,sha):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==sha,"reference archive digest mismatch")
    z=zipfile.ZipFile(path)
    check(z.testzip() is None,"reference archive CRC failure")
    return z

def read(z,name):return pd.read_csv(io.BytesIO(z.read(name+".csv")))

def aligned_core(sn,si,env):
    tr,edges,nat,inv=_pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    coords=tr(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,j],side="right")-1 for j,e in enumerate(edges)])
    for j,e in enumerate(edges):uv[coords[:,j]==e[-1],j]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy()
    lab["novel"]=(~_probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    c=make_cells(lab)
    # Same classified records and same eligible cell medians as original R model.
    cc=make_joint_cells(lab)
    pd.testing.assert_frame_equal(c[["i","j",*T]].reset_index(drop=True),
                                  cc[["i","j",*T]].reset_index(drop=True))
    c=c.merge(cc[["i","j",*VARIABLES]],on=["i","j"],validate="one_to_one",sort=False)
    return c.loc[c.novel!=.5].reset_index(drop=True)

def classify(ref,query,cut):
    a=assess(dict(ref=ref,threshold=float(cut),full_threshold=float(cut)),query)
    return a["inside"]

def code(a,b):return 2*(~a).astype(int)+(~b).astype(int)

def count_rows(sp,c,lab,method,out):
    counts=np.bincount(lab,minlength=4)
    for k,g in enumerate(GROUPS):
        m=lab==k
        out.append(dict(species=sp,method=method,group=g,cells=int(m.sum()),
                        blocks=int(c.loc[m,"block"].nunique()),total_cells=len(c),fraction=counts[k]/len(c)))
    return counts

def summarize(sp,c,lab,ref,z,rr,raw,out):
    low,high=np.quantile(ref,[.2,.8],axis=0)
    for k,g in enumerate(GROUPS):
        m=lab==k
        n=int(m.sum());ng=int(c.loc[m,"block"].nunique())
        ok=n>=10 and ng>=3
        for j,axis in enumerate(NAMES):
            a=z[m,j];b=raw[m,j];d=rr[m,j]
            blocks=c.loc[m,"block"].to_numpy()
            region_mean=np.mean([a[blocks==q].mean() for q in np.unique(blocks)]) if ok else np.nan
            row=dict(species=sp,group=g,axis=axis,cells=n,blocks=ng,
                     status="descriptive" if ok else "limited_support")
            row.update(mean_raw=float(b.mean()) if ok else np.nan,
                       median_raw=float(np.median(b)) if ok else np.nan,
                       mean_native_z=float(a.mean()) if ok else np.nan,
                       median_native_z=float(np.median(a)) if ok else np.nan,
                       mean_region_equal_native_z=float(region_mean),
                       sd_native_z=float(a.std()) if ok else np.nan,
                       mean_neighbor_residual=float(d.mean()) if ok else np.nan,
                       mean_abs_neighbor_residual=float(abs(d).mean()) if ok else np.nan,
                       lower_native_quintile=float(np.mean(a<low[j])) if ok else np.nan,
                       upper_native_quintile=float(np.mean(a>=high[j])) if ok else np.nan)
            out.append(row)

def match_descriptive(sp,c,lab,z,out):
    # Shared vs novel-only within each original 20 degree region. Match location
    # only, never climate or phenotype values. Great-circle proxy in unit sphere.
    lat=np.radians(c.latitude.to_numpy(float));lon=np.radians(c.longitude.to_numpy(float))
    xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    block=c.block.to_numpy()
    left=[];right=[];groups=[]
    for b in np.unique(block):
        a=np.flatnonzero((block==b)&(lab==0));q=np.flatnonzero((block==b)&(lab==2))
        if len(a)==0 or len(q)==0:continue
        i,j=linear_sum_assignment(cdist(xyz[a],xyz[q]))
        left.extend(a[i]);right.extend(q[j]);groups.extend([b]*len(i))
    left=np.array(left,int);right=np.array(right,int);groups=np.array(groups)
    ok=len(left)>=5 and len(np.unique(groups))>=3
    for j,axis in enumerate(NAMES):
        d=z[right,j]-z[left,j]
        out.append(dict(species=sp,axis=axis,pairs=len(left),blocks=len(np.unique(groups)),
            status="descriptive" if ok else "limited_support",
            shared_mean_native_z=float(z[left,j].mean()) if ok else np.nan,
            novel_only_mean_native_z=float(z[right,j].mean()) if ok else np.nan,
            pair_mean_difference_native_z=float(d.mean()) if ok else np.nan,
            region_equal_difference_native_z=float(np.mean([d[groups==q].mean() for q in np.unique(groups)])) if ok else np.nan))

def species(sp,sn,si,env,r,g,out):
    n=make_joint_cells(sn)
    c=aligned_core(sn,si,env)
    core=c[c.novel==1].reset_index(drop=True)
    check(len(n)==EXPECTED[sp][0] and len(core)==(30 if sp.endswith("arvense") else 190),"core size drift")
    cols=list(VARIABLES)+list(T)
    nr=n[cols].to_numpy(float);q=core[cols].to_numpy(float)
    mu=nr.mean(0);sd=nr.std(0);check(np.all(sd>0),"constant axis")
    ref=(nr-mu)/sd;z=(q-mu)/sd
    y=ref[:,5:];v=z[:,5:]
    boundary=read(r,"density_boundary")
    def cutoff(space):
        a=boundary[(boundary.species==sp)&(boundary.space==space)]
        check(len(a)==1,"R cutoff missing");return float(a.log_density_floor.iloc[0])
    lab=code(classify(y,v,cutoff("native_trait")),classify(v,v,cutoff("novel_trait")))
    obs=count_rows(sp,core,lab,"replayed_R_boundary",out["counts"])
    ref_count=read(r,"core_membership").query("species == @sp").set_index("category").loc[list(GROUPS)]
    np.testing.assert_array_equal(obs,ref_count.observed_cells)
    # Re-evaluate independently integrated cutoffs using pinned numeric receipt.
    t=read(g,"thresholds")
    def gcut(scope):
        a=t[(t.species==sp)&(t.scope==scope)&(t.space=="trait")]
        check(len(a)==1,"Gaussian cutoff missing");return float(a.density_log_cutoff.iloc[0])
    glab=code(classify(y,v,gcut("full_native")),classify(v,v,gcut("original_core95_novel_fit")))
    obs2=count_rows(sp,core,glab,"independent_Gaussian_boundary",out["counts"])
    ref_count2=read(g,"core_membership").query("species == @sp").set_index("category").loc[list(GROUPS)]
    np.testing.assert_array_equal(obs2,ref_count2.observed_cells)
    out["agreement"].append(dict(species=sp,cells=len(core),agreement=int((lab==glab).sum()),
        r_novel_only=int((lab==2).sum()),g_novel_only=int((glab==2).sum()),
        both_novel_only=int(((lab==2)&(glab==2)).sum())))
    rr=np.column_stack([nearest_residual(ref[:,:5],z[:,:5]),nearest_residual(y,v)])
    summarize(sp,core,lab,ref,z,rr,q,out["profiles"])
    match_descriptive(sp,core,lab,z,out["matched"])
    for j,axis in enumerate(NAMES):out["native_scale"].append(dict(species=sp,axis=axis,mean=mu[j],sd=sd[j]))
    print(sp,"core membership replay and aggregate profiles verified",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with load_ref(RZIP,R_SHA) as r,load_ref(GZIP,G_SHA) as g:
        rec=json.loads(r.read("original_geometry_replay_receipt.json"))
        check(rec["status"]=="PRIMARY_HYPERVOLUME_REPLAY_VERIFIED" and rec["max_absolute_difference"]==0,"R replay not verified")
        auth=authority_source((ROOT/"private/authority350.zip").read_bytes())
        wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
        check(len(wild)==297622,"wild roster drift")
        wild["_cell"]=angular_cells(wild.latitude,wild.longitude)
        wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
        land=background_mesh(auth)
        wild,land,_=apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
        measured=pd.read_csv(ROOT/"private/original-measured.csv.gz",usecols=["obs_id",*T],dtype={"obs_id":str})
        wild=wild.drop(columns=T,errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
        out={k:[] for k in ("counts","agreement","profiles","matched","native_scale")}
        for sp,f in wild.groupby("taxon_name"):
            env,_=_background_species_audit(auth,land.dropna(subset=list(VARIABLES)),sp,land)
            f=f.dropna(subset=list(VARIABLES))
            species(sp,f.loc[f.range_state=="native"],f.loc[f.range_state=="introduced"],env,r,g,out)
        for k,rows in out.items():pd.DataFrame(rows).to_csv(OUT/(k+".csv"),index=False)
        check(len(out["counts"])==16 and len(out["profiles"])==64 and len(out["matched"])==16,"output row drift")
        (OUT/"receipt.json").write_text(json.dumps(dict(status="CORE95_BOUNDARY_PROFILE_COMPLETE",
            r_reference_sha256=R_SHA,gaussian_reference_sha256=G_SHA,
            scope="Actual original core95 cell medians; R and Gaussian density thresholds pinned; aggregate axis characterization only, no significance claims or source cell identifiers",rows={k:len(v) for k,v in out.items()}),indent=2)+"\n")
    print("Core95 aggregate output complete",flush=True)

if __name__=="__main__":main()
