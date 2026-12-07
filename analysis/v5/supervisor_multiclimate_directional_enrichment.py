"""All five climate axes and continuous directional phenotype redistribution.
One common density-tilt model for all introduced C. vulgare cells. Model the
linear (directional enrichment at native median) and quadratic (curvature)
components of continuous C* density jointly as functions of the original five
climate variables. No water-axis preference, matching, tail categories, or
outcome-selected bandwidth. Fixed novelty groups only for target integration.
Descriptive association and held-region validation, never fitness inference.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.optimize import minimize
from scipy.stats import t
from analysis.v5 import supervisor_seasonality_distribution_transport as tr
from analysis.v5.phenotype_redistribution import cellkeys,weighted_quantile
ac,w=tr.ac,tr.w
ROOT=tr.ROOT
OUT=ROOT/"supervisor_multiclimate_directional_enrichment"
SPECIES="Cirsium vulgare"
AXES=list(w.VARIABLES)
RIDGE=1.0
BW=.25

def design(x):
    return np.column_stack([np.ones(len(x)),x])

def evaluate(x,b,logbase,F):
    eta=(design(x)@b)@F.T+logbase[None,:]
    return eta-logsumexp(eta,axis=1,keepdims=True)

def fit(x,P,F):
    # P contains cell-balanced numerical masses of smoothed continuous C*;
    # F consists of standardized measured chroma and its square. The base
    # measure is the empirical pooled density of the training cells.
    assert x.ndim==2 and P.shape==(len(x),len(F))
    np.testing.assert_allclose(P.sum(1),1,atol=1e-9)
    D=design(x)
    base=np.maximum(P.mean(0),1e-14);base/=base.sum()
    logbase=np.log(base)
    Y=P@F
    n=len(x);shape=(D.shape[1],2)
    def objective(v):
        B=v.reshape(shape)
        E=(D@B)@F.T+logbase[None,:]
        lz=logsumexp(E,axis=1)
        pred=np.exp(E-lz[:,None])
        val=float((lz-np.sum((D@B)*Y,axis=1)).mean()+RIDGE/(2*n)*np.sum(B[1:]**2))
        grad=D.T@(pred@F-Y)/n
        grad[1:]+=RIDGE/n*B[1:]
        return val,grad.ravel()
    opt=minimize(objective,np.zeros(np.prod(shape)),jac=True,method="L-BFGS-B",
        options=dict(maxiter=1200,ftol=1e-12,gtol=1e-8,maxls=60))
    assert opt.success and np.max(abs(objective(opt.x)[1]))<5e-5,(opt.message,float(np.max(abs(objective(opt.x)[1]))))
    return opt.x.reshape(shape),logbase

def summaries(x,P,F,zgrid,label,b,logbase,qz,extra_pred=None):
    a=label==0;c=label==1
    assert min(a.sum(),c.sum())>=20
    pred=np.exp(evaluate(x,b,logbase,F)) if extra_pred is None else extra_pred
    po=P[a].mean(0);pn=P[c].mean(0);pa=pred[a].mean(0);pb=pred[c].mean(0)
    assert np.min(np.r_[po,pn,pa,pb])>=0
    # Positive floors only at machine-small tail masses; native quantile
    # evaluations are interior and checked.
    o=np.log(np.maximum(pn,1e-15)/np.maximum(po,1e-15))
    r=np.log(np.maximum(pb,1e-15)/np.maximum(pa,1e-15))
    qlo,mid,qhi=qz
    o-=np.interp(mid,zgrid,o);r-=np.interp(mid,zgrid,r)
    dx=x[c].mean(0)-x[a].mean(0)
    contrib=dx[:,None]*b[1:]
    obs=float(np.interp(qhi,zgrid,o)-np.interp(qlo,zgrid,o))
    mod=float(np.interp(qhi,zgrid,r)-np.interp(qlo,zgrid,r))
    d0=np.cumsum(pn-po);d1=np.cumsum(pb-pa)
    err=float(np.linalg.norm(d0-d1)/np.linalg.norm(d0))
    metrics=dict(observed_log_q80_q20=obs,predicted_log_q80_q20=mod,
        residual_log_q80_q20=obs-mod,observed_mean_shift_native_sd=float((pn-po)@zgrid),
        predicted_mean_shift_native_sd=float((pb-pa)@zgrid),
        mean_linear_tilt_shift=float(contrib[:,0].sum()),
        mean_curvature_shift=float(contrib[:,1].sum()),cdf_error_vs_no_shift=err)
    return metrics,contrib,o,r

def analysis(x,P,g,label,zgrid,qz):
    F=np.column_stack([zgrid,zgrid*zgrid])
    b,base=fit(x,P,F)
    full,cont,o,r=summaries(x,P,F,zgrid,label,b,base,qz)
    ids=np.unique(g);n=len(x)
    jack=[];jcont=[];cv=np.full_like(P,np.nan);loss=[]
    for region in ids:
        train=g!=region;test=~train
        bb,ll=fit(x[train],P[train],F)
        lp=evaluate(x[test],bb,ll,F)
        cv[test]=np.exp(lp)
        gains=np.sum(P[test]*(lp-ll[None,:]),axis=1)
        loss.append(dict(cells=int(test.sum()),mean_logscore_gain=float(gains.mean())))
        if min(np.sum(label[train]==0),np.sum(label[train]==1))>=20:
            rr,cc,_,_=summaries(x[train],P[train],F,zgrid,label[train],bb,ll,qz)
            jack.append(rr);jcont.append(cc)
    assert np.isfinite(cv).all()
    assert len(jack)==len(ids)
    cvsum,_,_,cvcurve=summaries(x,P,F,zgrid,label,b,base,qz,extra_pred=cv)
    def jk(v,point):
        v=np.asarray(v)
        se=np.sqrt((len(v)-1)/len(v)*np.sum((v-v.mean(0))**2,axis=0))
        crit=t.ppf(.975,len(v)-1)
        return point-crit*se,point+crit*se
    report=[]
    for key,point in full.items():
        v=np.array([r[key] for r in jack]);lo,hi=jk(v,point)
        report.append(dict(metric=key,estimate=point,lo=float(lo),hi=float(hi),
            leave_region_positive=int((v>0).sum()),leave_region_total=len(v),
            heldout_prediction=(cvsum[key] if key.startswith("predicted_") or key=="cdf_error_vs_no_shift" else np.nan)))
    c_lo,c_hi=jk(np.stack(jcont),cont)
    delta=x[label==1].mean(0)-x[label==0].mean(0)
    terms=[]
    for j,axis in enumerate(AXES):
        terms.append(dict(axis=axis,novel_minus_analogous_native_sd=float(delta[j]),
            linear_tilt_per_native_climate_sd=float(b[j+1,0]),
            quadratic_tilt_per_native_climate_sd=float(b[j+1,1]),
            linear_direction_contribution=float(cont[j,0]),linear_lo=float(c_lo[j,0]),linear_hi=float(c_hi[j,0]),
            curvature_contribution=float(cont[j,1]),curvature_lo=float(c_lo[j,1]),curvature_hi=float(c_hi[j,1])))
    loss=pd.DataFrame(loss)
    validation=dict(heldout_cells=int(loss.cells.sum()),heldout_regions=len(loss),
        mean_logscore_gain=float(np.average(loss.mean_logscore_gain,weights=loss.cells)),
        region_equal_logscore_gain=float(loss.mean_logscore_gain.mean()),
        regions_improved=int((loss.mean_logscore_gain>0).sum()))
    curves=pd.DataFrame(dict(z=zgrid,observed_ratio=np.exp(o),predicted_ratio=np.exp(r),heldout_predicted_ratio=np.exp(cvcurve)))
    return report,terms,validation,curves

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
    mean=np.average(a,weights=nw)
    sd=float(np.sqrt(np.average((a-mean)**2,weights=nw)))
    q01,q05,q20,median,q80,q95,q99=weighted_quantile(a,nw,[.01,.05,.2,.5,.8,.95,.99])
    bw=BW*sd
    # Fixed numerical quadrature of continuous Gaussian-smoothed C* density;
    # bounds encompass all measured C*, with six kernel SD margin.
    grid=np.linspace(min(a.min(),v.min())-6*bw,max(a.max(),v.max())+6*bw,241)
    zgrid=(grid-median)/sd
    _,_,dens,cnt=tr.cell_features(v,ix,len(full),grid,bw)
    dens[:,[0,-1]]*=.5
    P=dens/dens.sum(1)[:,None]
    native_x=fn.groupby("cellkey")[AXES].median().reindex(cellkeys(n)).to_numpy(float)
    raw_x=fi.groupby("cellkey")[AXES].median().reindex(cellkeys(full)).to_numpy(float)
    x=(raw_x-native_x.mean(0))/native_x.std(0)
    assert np.isfinite(x).all() and x.shape==(1139,5)
    g=full.block.to_numpy()
    assert len(np.unique(g))==34
    ci,_,_=ac.classify(si,transform,edges,nat)
    assert tuple(ci.novel.value_counts().reindex([0.,1.]).to_numpy())==(931,190)
    positions=pd.Index(cellkeys(full)).get_indexer(cellkeys(ci))
    assert np.all(positions>=0) and len(np.unique(positions))==len(ci)
    label=np.full(len(full),-1,int);label[positions]=ci.novel.to_numpy(int)
    report,terms,validation,curves=analysis(x,P,g,label,zgrid,(np.array([q20,median,q80])-median)/sd)
    for j,row in enumerate(terms):
        row.update(analogous_mean=float(raw_x[label==0,j].mean()),novel_mean=float(raw_x[label==1,j].mean()),
            native_climate_sd=float(native_x[:,j].std()))
    curves.insert(0,"Cstar",grid)
    info=dict(species=SPECIES,training_cells=len(x),records=len(v),analogous_cells=int((label==0).sum()),
        novel_cells=int((label==1).sum()),other_training_cells=int((label<0).sum()),regions=len(np.unique(g)),
        native_chroma_sd=sd,native_median=median,q20=q20,q80=q80,chroma_bandwidth=bw,**validation)
    dd=pd.DataFrame(report);tt=pd.DataFrame(terms);vv=pd.DataFrame([info])
    for name,d in (("summary",dd),("axes",tt),("validation",vv),("curves",curves)):
        d.to_csv(OUT/(name+".csv"),index=False)
        if name!="curves":print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    pts=pd.DataFrame({"Cstar":[q05,q20,median,q80,q95]})
    for key in ("observed_ratio","predicted_ratio","heldout_predicted_ratio"):
        pts[key]=np.exp(np.interp(pts.Cstar,curves.Cstar,np.log(curves[key])))
    print("CURVE_POINTS_BEGIN\n"+pts.to_csv(index=False,float_format="%.9g")+"CURVE_POINTS_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
        predictor=AXES,model="linear and quadratic Cstar exponential tilt with both coefficients linear in five native-standardized climate axes",
        response="continuous cell-balanced Gaussian-smoothed Cstar density",ridge=RIDGE,
        primary="directional log-ratio contrast at native q80 and q20; observed versus integrated predicted",
        decomposition="mean change in conditional linear coefficient = dot climate mean displacement and environmental tilt slopes; not causal marginal density decomposition",
        intervals="delete-one-region jackknife t, pointwise",validation="leave-region-out density log score vs training marginal distribution",
        no_pairs=True,no_trait_classes=True,no_axis_selection=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS frozen full cohort, all-five-axis continuous tilt and regional holdouts",flush=True)

if __name__=="__main__":main()
