"""Phenotype-first continuous directional enrichment vector, without climate groups.

For each novel cell, score its continuous chroma distribution against the
same analogous reference: 100*(probability of larger C* + half ties - .5).
Center these scores within novel cells. The climate vector is the weighted
centroid of positive deviations minus that of negative deviations. All
five original axes in native-SD units; no variable/phenotype selection.
Compare this phenotype-derived vector with the observed climate expansion
vector (novel mean minus analogous mean) and examine held-out regions.
This is a descriptive direction of phenotype-climate association, not a
selection gradient, mechanism, or causal climate effect.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import supervisor_seasonality_distribution_transport as tr
from analysis.v5.phenotype_redistribution import cellkeys,weighted_quantile
ac,w=tr.ac,tr.w
ROOT=tr.ROOT
OUT=ROOT/"supervisor_phenotype_first_direction"
SPECIES="Cirsium vulgare"
AXES=list(w.VARIABLES)
BOOT=1999
SEED=20261207
BW=.25

def score(P,ref):
    return 100*(P@(np.cumsum(ref)-.5*ref)-.5)

def vector(x,s,weights=None):
    W=np.ones(len(s)) if weights is None else np.asarray(weights,float)
    assert W.sum()>0
    d=s-np.average(s,weights=W)
    pos=W*np.maximum(d,0);neg=W*np.maximum(-d,0)
    if min(pos.sum(),neg.sum())<=1e-12:return None
    a=np.average(x,axis=0,weights=pos)
    b=np.average(x,axis=0,weights=neg)
    return a-b,a,b

def compare(v,d):
    vn=np.linalg.norm(v);dn=np.linalg.norm(d)
    if min(vn,dn)<=1e-12:return dict(cosine=np.nan,angle_deg=np.nan,parallel_native_sd=np.nan,perpendicular_native_sd=np.nan)
    cos=float(np.clip(v@d/(vn*dn),-1,1))
    par=float(v@d/dn)
    return dict(cosine=cos,angle_deg=float(np.degrees(np.arccos(cos))),
                parallel_native_sd=par,perpendicular_native_sd=float(np.sqrt(max(vn*vn-par*par,0))))

def measure(P,x,label,W):
    a=(label==0);n=(label==1)
    wa=W[a];wn=W[n]
    if min(wa.sum(),wn.sum())<=0:return None
    ref=np.average(P[a],axis=0,weights=wa)
    s=score(P[n],ref);sa=score(P[a],ref)
    t=vector(x[n],s,wn)
    if t is None:return None
    v,high,low=t
    d=np.average(x[n],axis=0,weights=wn)-np.average(x[a],axis=0,weights=wa)
    ta=vector(x[a],sa,wa)
    av=ta[0] if ta is not None else np.full(x.shape[1],np.nan)
    return dict(v=v,d=d,high=high,low=low,analogue_v=av,
        mean_direction_pp=float(np.average(s,weights=wn)),v_norm=float(np.linalg.norm(v)),
        d_norm=float(np.linalg.norm(d)),**compare(v,d))

def validation(P,x,g,label):
    rows=[]
    for r in np.unique(g[label==1]):
        a=(label==0)&(g!=r);n=(label==1)&(g!=r);test=(label==1)&(g==r)
        if min(a.sum(),n.sum())<20 or test.sum()<2:continue
        ref=P[a].mean(0);s=score(P[n],ref);st=score(P[test],ref)
        t=vector(x[n],s)
        if t is None or np.linalg.norm(t[0])<=1e-12:continue
        axis=t[0]/np.linalg.norm(t[0])
        d=x[n].mean(0)-x[a].mean(0)
        if np.linalg.norm(d)<=1e-12:continue
        direction=d/np.linalg.norm(d)
        y=st-st.mean()
        v=x[test]@axis;v-=v.mean()
        p=x[test]@direction;p-=p.mean()
        rows.append(dict(cells=int(test.sum()),ss_y=float(y@y),ss_v=float(v@v),ss_p=float(p@p),
            cross_v=float(v@y),cross_p=float(p@y)))
    df=pd.DataFrame(rows)
    if df.empty:return dict(status="insufficient_support",heldout_regions=0,heldout_cells=0)
    sy=df.ss_y.sum();sv=df.ss_v.sum();sp=df.ss_p.sum()
    return dict(status="estimated",heldout_regions=len(df),heldout_cells=int(df.cells.sum()),
        within_heldout_corr_phenotype_axis=float(df.cross_v.sum()/np.sqrt(sy*sv)) if sy*sv>0 else np.nan,
        within_heldout_corr_expansion_axis=float(df.cross_p.sum()/np.sqrt(sy*sp)) if sy*sp>0 else np.nan,
        regions_positive_phenotype_axis=int((df.cross_v>0).sum()),
        regions_positive_expansion_axis=int((df.cross_p>0).sum()))

def analyze(P,x,g,label):
    assert P.shape[0]==len(x)==len(g)==len(label)
    np.testing.assert_allclose(P.sum(1),1,atol=1e-9)
    full=measure(P,x,label,np.ones(len(x)));assert full is not None
    ids,gi=np.unique(g,return_inverse=True)
    rng=np.random.default_rng(SEED)
    weights=rng.multinomial(len(ids),np.full(len(ids),1./len(ids)),size=BOOT)
    rep=[]
    for W in weights:
        z=measure(P,x,label,W[gi])
        if z is not None and np.isfinite(z["cosine"]):rep.append(z)
    assert len(rep)>=int(.95*BOOT)
    def bounds(v):return tuple(np.quantile(np.asarray(v,float),[.025,.975],axis=0))
    scalar=[]
    for key in ("mean_direction_pp","v_norm","d_norm","cosine","angle_deg","parallel_native_sd","perpendicular_native_sd"):
        lo,hi=bounds([r[key] for r in rep])
        scalar.append(dict(metric=key,estimate=full[key],lo=float(lo),hi=float(hi)))
    stable=[compare(r["v"],full["v"])["cosine"] for r in rep]
    lo,hi=bounds(stable)
    scalar.append(dict(metric="bootstrap_cosine_to_full_phenotype_vector",estimate=1.,lo=float(lo),hi=float(hi)))
    comp=[]
    for key in ("v","d","high","low","analogue_v"):
        lo,hi=bounds([r[key] for r in rep])
        for j,name in enumerate(AXES):
            comp.append(dict(vector=key,axis=name,estimate=float(full[key][j]),lo=float(lo[j]),hi=float(hi[j])))
    cv=validation(P,x,g,label)
    loo=[]
    for r in ids:
        z=measure(P,x,label,(g!=r).astype(float))
        if z is not None and np.isfinite(z["cosine"]):
            loo.append((z["cosine"],compare(z["v"],full["v"])["cosine"]))
    cv.update(bootstrap_retained=len(rep),leave_region_total=len(loo),
        leave_region_alignment_positive=sum(v[0]>0 for v in loo),
        leave_region_direction_cosine_min=min(v[1] for v in loo))
    return full,pd.DataFrame(scalar),pd.DataFrame(comp),cv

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
    full,scalar,comp,cv=analyze(P,x,g,label)
    # Existing PCA-env projection is a visualization of the full 5-D vectors.
    # It is not used to estimate direction or angle.
    center=native_x.mean(0);scale=native_x.std(0)
    pc=lambda xx:transform(pd.DataFrame(np.atleast_2d(xx*scale+center),columns=AXES))
    orig=x[label==0].mean(0)
    A=pc(orig)[0];N=pc(orig+full["d"])[0]
    H=pc(full["high"])[0];L=pc(full["low"])[0]
    proj=pd.DataFrame([dict(point=name,pc1=float(a[0]),pc2=float(a[1])) for name,a in
       [("analogous_centroid",A),("novel_centroid",N),("stronger_highward_bias_centroid",H),("weaker_highward_bias_centroid",L)]])
    # Physical climate centroids for interpretation, not independent tests.
    clim=[]
    for j,name in enumerate(AXES):
        clim.append(dict(axis=name,analogous_mean=float(raw_x[label==0,j].mean()),
            novel_mean=float(raw_x[label==1,j].mean()),stronger_highward_centroid=float(full["high"][j]*scale[j]+center[j]),
            weaker_highward_centroid=float(full["low"][j]*scale[j]+center[j]),native_sd=float(scale[j])))
    cv.update(species=SPECIES,training_cells=len(x),analogous_cells=int((label==0).sum()),
        novel_cells=int((label==1).sum()),novel_regions=len(np.unique(g[label==1])),regions=len(np.unique(g)),records=len(v))
    np.testing.assert_allclose(full["mean_direction_pp"],3.47841564,atol=1e-6)
    for name,df in (("summary",scalar),("components",comp),("validation",pd.DataFrame([cv])),
                    ("pca_projection",proj),("climate_centroids",pd.DataFrame(clim))):
        df.to_csv(OUT/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
       response="continuous probability-of-superiority score versus all analogous cells, 0.25 native SD kernel",
       phenotype_vector="positive minus negative weighted climate centroid, using centered novel-cell continuous scores",
       expansion_vector="novel minus analogous climate mean, all 5 axes in native SD units",
       primary="cosine and angle, signed projection on expansion direction",
       validation="region-held-out direction estimated solely from training cells; pooled within-held-region correlation with continuous score",
       uncertainty="1999 shared geographic block resamples; fixed climate scaling and classification",
       no_pairs=True,no_climate_groups=True,no_trait_thresholds=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS continuous phenotype-first vector, frozen cohort, region-held-out directions",flush=True)
if __name__=="__main__":main()
