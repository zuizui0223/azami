"""Locate climate regions contributing to observed directional chroma redistribution.

Partition the fixed 190 novel cells by Ward linkage in all five original
native-standardized climate axes, K=4 fixed before outcome inspection.
No phenotype-dependent clustering, climate-axis screening, geographic pairs,
or outcome discretization. Compare continuous chroma distribution in each
novel climate group to the SAME pooled 931 analogous-cell distribution.
Exact additive decomposition using a probability-of-superiority score,
and mean C*. Fixed-partition geographic-block bootstrap; exploratory,
not inference about causal drivers, selection gradients or adaptation.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, cut_tree
from analysis.v5 import supervisor_seasonality_distribution_transport as tr
from analysis.v5.phenotype_redistribution import cellkeys,weighted_quantile
ac,w=tr.ac,tr.w
ROOT=tr.ROOT
OUT=ROOT/"supervisor_novel_climate_direction_contributions"
SPECIES="Cirsium vulgare"
AXES=list(w.VARIABLES)
K=4
BOOT=1999
SEED=20261207
BW=.25

def partition(x,k=K):
    assert np.isfinite(x).all() and len(x)>k
    labels=cut_tree(linkage(x,method="ward"),n_clusters=k).ravel()
    # Stable group IDs by climate-only sample sizes and original Ward labels.
    u=np.unique(labels)
    order=sorted(u,key=lambda j:(-int((labels==j).sum()),int(j)))
    return np.array([order.index(j) for j in labels],int)

def direction(P,Q):
    # Distributions over the same ordered fine numerical quadrature grid.
    # This equals 100*(Pr(C_P > C_Q) + 0.5*Pr(tie) - 0.5).
    # No threshold separating low and high chroma. Positive = highward bias.
    return 100*np.sum(P*(np.cumsum(Q,axis=-1)-.5*Q-.5),axis=-1)

def mix(P,counts,mask):
    C=counts*np.asarray(mask,bool)[:,None]
    mass=C.sum(0)
    dist=(C.T@P)/np.maximum(mass[:,None],1.)
    return dist,mass

def ci(v):
    v=np.asarray(v,float);v=v[np.isfinite(v)]
    return tuple(np.quantile(v,[.025,.975])) if len(v)>=int(.95*BOOT) else (np.nan,np.nan)

def analyze(P,mu,x,g,label,classes,grid,median,q20,q80):
    assert P.shape[0]==len(label)==len(mu)==len(x)==len(g)==len(classes)
    np.testing.assert_allclose(P.sum(1),1,atol=1e-9)
    ids,gi=np.unique(g,return_inverse=True)
    rng=np.random.default_rng(SEED)
    C=rng.multinomial(len(ids),np.full(len(ids),1./len(ids)),size=BOOT).T[gi].astype(float)
    C=np.column_stack([np.ones(len(P)),C])
    a,na=mix(P,C,label==0);n,nn=mix(P,C,label==1)
    assert np.all(na>0) and np.all(nn>0)
    total=direction(n,a)
    ma=(C*(label==0)[:,None]).T@mu/na
    mn=(C*(label==1)[:,None]).T@mu/nn
    mean_delta=mn-ma
    sum_d=np.zeros(len(C.T));sum_m=np.zeros_like(sum_d)
    allrows=[];curves=[]
    def profile(p,grp):
        ratio=np.log(np.maximum(p,1e-300)/np.maximum(a[0],1e-300))
        ratio-=np.interp(median,grid,ratio)
        for z,r,di in zip(grid,ratio,p-a[0]):
            curves.append(dict(group=grp,Cstar=float(z),relative_ratio=float(np.exp(r)),mass_difference=float(di)))
        return float(np.interp(q80,grid,ratio)-np.interp(q20,grid,ratio))
    total_ratio=profile(n[0],"all_novel")
    for j in range(K):
        mask=(label==1)&(classes==j)
        other=(label==1)&~mask
        p,nj=mix(P,C,mask);q,nr=mix(P,C,other)
        assert nj[0]>0 and nr[0]>0
        wt=nj/nn
        d=direction(p,a)
        # Missing group in a bootstrap draw has no contribution, but its
        # own direction, difference and conditional mean are undefined.
        cd=wt*d
        mk=np.divide((C*mask[:,None]).T@mu,nj,out=np.zeros(len(nj)),where=nj>0)
        cm=wt*(mk-ma)
        sum_d+=cd;sum_m+=cm
        within=d.copy();within[nj==0]=np.nan
        rest=direction(p,q);rest[(nj==0)|(nr==0)]=np.nan
        strength=mk-ma;strength[nj==0]=np.nan
        l,h=ci(within[1:]);cl,ch=ci(cd[1:]);rl,rh=ci(rest[1:])
        support=bool(mask.sum()>=20 and len(np.unique(g[mask]))>=8)
        # Region removal recomputes both reference and target means with
        # unchanged climate partition; it is a sensitivity, not replication.
        leave=[]
        for r in ids:
            aa=(label==0)&(g!=r);bb=mask&(g!=r)
            if aa.any() and bb.any():leave.append(float(direction(P[bb].mean(0),P[aa].mean(0))))
        allrows.append(dict(group=f"N{j+1}",cells=int(mask.sum()),regions=len(np.unique(g[mask])),
          weight=float(wt[0]),mean_Cstar=float(mu[mask].mean()),mean_shift_Cstar=float(strength[0]),
          direction_pp=float(within[0]),direction_lo=l,direction_hi=h,
          weighted_contribution_pp=float(cd[0]),contribution_lo=cl,contribution_hi=ch,
          weighted_mean_contribution_Cstar=float(cm[0]),log_relative_q80_q20=profile(p[0],f"N{j+1}"),
          direction_vs_other_novel_pp=float(rest[0]),vs_other_lo=rl,vs_other_hi=rh,
          bootstrap_nonempty=int(np.sum(nj[1:]>0)),support_gate=support,
          leave_region_positive=int(np.sum(np.asarray(leave)>0)),leave_region_total=len(leave)))
    np.testing.assert_allclose(sum_d,total,atol=1e-9)
    np.testing.assert_allclose(sum_m,mean_delta,atol=1e-9)
    tl,th=ci(total[1:]);ml,mh=ci(mean_delta[1:])
    summary=dict(analogous_cells=int(na[0]),novel_cells=int(nn[0]),regions=len(ids),
      analogous_mean_Cstar=float(ma[0]),novel_mean_Cstar=float(mn[0]),mean_shift_Cstar=float(mean_delta[0]),
      mean_shift_lo=ml,mean_shift_hi=mh,direction_pp=float(total[0]),direction_lo=tl,direction_hi=th,
      log_relative_q80_q20=total_ratio,bootstrap_draws=BOOT,
      additive_direction_error=float(np.max(abs(sum_d-total))),additive_mean_error=float(np.max(abs(sum_m-mean_delta))))
    return pd.DataFrame(allrows),pd.DataFrame(curves),summary

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=w.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=w.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=w.background_mesh(auth)
    wild,land,_=w.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=w.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    s=wild.loc[wild.taxon_name==SPECIES].dropna(subset=list(w.VARIABLES))
    sn=s.loc[s.range_state=="native"];si=s.loc[s.range_state=="introduced"]
    assert (len(sn),len(si))==(26161,49088)
    env,_=w._background_species_audit(auth,land.dropna(subset=list(w.VARIABLES)),SPECIES,land)
    transform,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    assert abs(1-abs(nat-inv).sum()/2-frozen["species"][SPECIES]["PCA_env_background_corrected_Schoener_D"])<1e-5
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    assert (len(n),len(full))==(1113,1139)
    nv,ni,nw=w.joint_records(fn,n,w.COLS,False)
    iv,ix,_=w.joint_records(fi,full,w.COLS,False)
    assert (len(nv),len(iv))==(13115,25532)
    k=w.NAMES.index("chroma");a=nv[:,k];v=iv[:,k]
    center=np.average(a,weights=nw)
    sd=float(np.sqrt(np.average((a-center)**2,weights=nw)))
    assert sd>0
    q20,median,q80=weighted_quantile(a,nw,[.2,.5,.8])
    bw=BW*sd
    # Fine numerical integration of the same continuous Gaussian density used
    # by the prior transport; outcomes are not assigned to phenotype classes.
    grid=np.linspace(min(a.min(),v.min())-6*bw,max(a.max(),v.max())+6*bw,241)
    mu,_,dens,cnt=tr.cell_features(v,ix,len(full),grid,bw)
    dens[:,[0,-1]]*=.5
    P=dens/dens.sum(1)[:,None]
    native_x=fn.groupby("cellkey")[AXES].median().reindex(cellkeys(n)).to_numpy(float)
    raw_x=fi.groupby("cellkey")[AXES].median().reindex(cellkeys(full)).to_numpy(float)
    x=(raw_x-native_x.mean(0))/native_x.std(0)
    assert x.shape==(1139,5) and np.isfinite(x).all()
    g=full.block.to_numpy()
    assert len(np.unique(g))==34
    ci,_,_=ac.classify(si,transform,edges,nat)
    assert tuple(ci.novel.value_counts().reindex([0.,1.]).to_numpy())==(931,190)
    positions=pd.Index(cellkeys(full)).get_indexer(cellkeys(ci))
    assert np.all(positions>=0) and len(np.unique(positions))==len(ci)
    label=np.full(len(full),-1,int);label[positions]=ci.novel.to_numpy(int)
    np.testing.assert_allclose(mu.mean(),32.2871888,atol=1e-6)
    np.testing.assert_allclose([mu[label==0].mean(),mu[label==1].mean()],[31.987781,33.653892],atol=2e-6)
    classes=np.full(len(x),-1,int)
    classes[label==1]=partition(x[label==1])
    rows,curves,summary=analyze(P,mu,x,g,label,classes,grid,median,q20,q80)
    clim=[]
    pc=transform(pd.DataFrame(raw_x,columns=AXES))
    for group,mask in [("analogous",label==0),("all_novel",label==1)]+[(f"N{j+1}",(label==1)&(classes==j)) for j in range(K)]:
        q=dict(group=group,cells=int(mask.sum()),records=int(cnt[mask].sum()),regions=len(np.unique(g[mask])),
               pc1_centroid=float(pc[mask,0].mean()),pc2_centroid=float(pc[mask,1].mean()))
        for j,name in enumerate(AXES):
            q[name+"_median"]=float(np.median(raw_x[mask,j]))
            q[name+"_q10"]=float(np.quantile(raw_x[mask,j],.1))
            q[name+"_q90"]=float(np.quantile(raw_x[mask,j],.9))
            q[name+"_mean_diff_analogous_native_sd"]=float(x[mask,j].mean()-x[label==0,j].mean())
        clim.append(q)
    c=pd.DataFrame(clim)
    rows=rows.merge(c[["group","records"]],on="group",validate="one_to_one")
    summary.update(training_cells=len(x),training_records=len(v),native_chroma_sd=sd,native_median=median,q20=q20,q80=q80)
    for name,d in (("summary",pd.DataFrame([summary])),("groups",rows),("climates",c),("curves",curves)):
        d.to_csv(OUT/(name+".csv"),index=False)
        if name!="curves":print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
        partition="Ward linkage of all five native-SD climate axes, fixed K=4, no outcomes",
        reference="all 931 analogous cells, targets=fixed 190 novel cells",
        primary="probability-of-superiority minus 0.5 (percentage points) for continuous smoothed Cstar",
        decomposition="overall direction = sum of climate-group mass times group direction; also exact mean decomposition",
        shape="continuous density ratio centered at native median",
        intervals="1999 geographic-block bootstraps with fixed partition; pointwise; min 20 cells and 8 regions for support flag",
        no_pairs=True,no_axis_selection=True,no_trait_classes=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS all 190 novel cells; climate-only partition and exact additive decomposition",flush=True)
if __name__=="__main__":main()
