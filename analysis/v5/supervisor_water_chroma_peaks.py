"""Targeted water-phenotype response shape, all cells, no pairs.

Separate estimand from the original relative-enrichment curve on C*.
Freeze source, classification, equal-cell weights, regions and covariates
from supervisor_allcell_water_chroma. Test an interior maximum of mean C*
and upper-tail share, or minimum of lower-tail share, within the central 80%
of each group's observed water gradient. Opposite signs are not selected.
Both endpoint derivatives must be supported (intersection-union test).
Use one-sided region score-sign tests conditional on all nuisance terms.
All 72 planned shapes retained. No fitness optimum or causal inference.
"""
import json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.linalg import null_space
from scipy.stats import t as student_t
from statsmodels.stats.multitest import multipletests
from analysis.v5 import supervisor_allcell_water_chroma as ac
from analysis.v5.phenotype_redistribution import weighted_quantile
w,dry=ac.w,ac.dry
ROOT=ac.ROOT
OUT=ROOT/"supervisor_water_chroma_peaks"
AXES,FOCAL,GROUPS,OUTCOMES=ac.AXES,ac.FOCAL,ac.GROUPS,ac.OUTCOMES
EXPECTED_N,EXPECTED_RECORDS,HASH,Q=ac.EXPECTED_N,ac.EXPECTED_RECORDS,ac.HASH,ac.Q
classify,cell_summary=ac.classify,ac.cell_summary

def one_sided_score(x,y,g,c,sign,flips,add):
    # Restricted-null residuals for one arbitrary derivative contrast.
    z=x@null_space(c[None,:])
    a=ac.residualize(x@c/(c@c),z)
    r=ac.residualize(y,z)
    s=sign*np.array([a[g==k]@r[g==k] for k in np.unique(g)])
    v=flips@s
    return float(((v>=s.sum()-1e-12).sum()+add)/(len(v)+add))

def peak_fit(z,f,y,g,direction):
    f=np.asarray(f,float);y=np.asarray(y,float)
    # Limits chosen from climate distribution, never from phenotype.
    qlo,qmid,qhi=np.quantile(f,[.1,.5,.9])
    Z=ac.center_blocks(z,g)
    F=ac.center_blocks(np.column_stack([f,f*f]),g)
    Y=ac.center_blocks(y[:,None],g).ravel()
    ok,_,eff=ac.design_ok(Z,F,g)
    ids=np.unique(g);n=len(g)
    row=dict(status="estimated" if ok and qlo<qhi else "insufficient_support",
             informative_regions=eff,p_shape=1.,q10=qlo,q50=qmid,q90=qhi,
             regions_below_mid=len(np.unique(g[f<qmid])),
             regions_above_mid=len(np.unique(g[f>qmid])))
    if row["status"]!="estimated":return row,None
    x=np.column_stack([Z,F]);p=x.shape[1]
    beta=np.linalg.lstsq(x,Y,rcond=None)[0]
    resid=Y-x@beta
    bread=np.linalg.inv(x.T@x)
    scores=np.stack([x[g==a].T@resid[g==a] for a in ids])
    cov=bread@(scores.T@scores)@bread*len(ids)/(len(ids)-1)*(n-1)/(n-p-len(ids))
    b1,b2=beta[-2:];C=cov[-2:,-2:];crit=student_t.ppf(.975,len(ids)-1)
    if not np.isfinite(C).all() or np.min(np.diag(C))<=1e-20:
        row["status"]="degenerate_se";return row,None
    flips,add=ac.signs(len(ids))
    deriv=lambda v:np.r_[np.zeros(p-2),1.,2*v]
    cl,ch=deriv(qlo),deriv(qhi)
    pl=one_sided_score(x,Y,g,cl,direction,flips,add)
    ph=one_sided_score(x,Y,g,ch,-direction,flips,add)
    sl,sh=float(cl@beta),float(ch@beta)
    point=-b1/(2*b2) if abs(b2)>1e-12 else np.nan
    interior=bool(np.isfinite(point) and qlo<point<qhi and direction*b2<0)
    # Max of the two one-sided P-values is an IUT, not minimum of tests.
    pshape=max(pl,ph)
    if not interior:pshape=1.
    leave=[]
    for a in ids:
        use=g!=a
        xx=x[use]
        if np.linalg.matrix_rank(xx)!=p:continue
        b=np.linalg.lstsq(xx,Y[use],rcond=None)[0]
        leave.append(bool(direction*(cl@b)>0 and direction*(ch@b)<0))
    # Difference in predictive loss relative to linear-only on held-out
    # within-region centered values; not absolute out-of-region prediction.
    losses=[]
    for a in ids:
        tr=g!=a;te=~tr
        if te.sum()<2 or np.linalg.matrix_rank(x[tr])!=p:continue
        lin=x[:,:-1]
        u=np.linalg.lstsq(lin[tr],Y[tr],rcond=None)[0]
        v=np.linalg.lstsq(x[tr],Y[tr],rcond=None)[0]
        losses.append([np.sum((Y[te]-lin[te]@u)**2),np.sum((Y[te]-x[te]@v)**2)])
    loss=np.asarray(losses,float).reshape(-1,2)
    gain=1-loss[:,1].sum()/loss[:,0].sum() if len(loss) and loss[:,0].sum()>1e-12 else np.nan
    row.update(linear=b1,quadratic=b2,quadratic_lo=b2-crit*np.sqrt(C[1,1]),quadratic_hi=b2+crit*np.sqrt(C[1,1]),
               slope_q10=sl,slope_q90=sh,p_q10_direction=pl,p_q90_direction=ph,
               p_shape=pshape,interior_expected_shape=interior,turning_point=point if interior else np.nan,
               leave_region_valid=len(leave),leave_region_shape=sum(leave),heldout_regions=len(loss),heldout_quadratic_gain=gain)
    rows=[]
    for a in np.linspace(qlo,qhi,41):
        v=np.array([a-qmid,a*a-qmid*qmid])
        delta=float(v@beta[-2:]);se=np.sqrt(max(float(v@C@v),0))
        rows.append(dict(focal_scaled=a,change_from_median=delta,lo=delta-crit*se,hi=delta+crit*se))
    return row,rows

def run_species(sp,sn,si,transform,edges,nat,inv,out):
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    assert (len(n),len(full))==w.EXPECTED[sp][:2]
    nv,ni,nw=w.joint_records(fn,n,w.COLS,False)
    assert len(nv)==EXPECTED_RECORDS[sp][0]
    iv,_,_=w.joint_records(fi,full,w.COLS,False)
    assert len(iv)==EXPECTED_RECORDS[sp][1]
    cuts,lo,hi=w.native_cuts(nv,nw)
    k=w.NAMES.index("chroma")
    grid=weighted_quantile(nv[:,k],nw,Q)
    assert np.all(np.diff(grid)>=0)
    ci,classified,ties=classify(si,transform,edges,nat)
    groups=[n,ci.loc[ci.novel==0].reset_index(drop=True),ci.loc[ci.novel==1].reset_index(drop=True)]
    assert tuple(map(len,groups))==EXPECTED_N[sp],(sp,tuple(map(len,groups)))
    data={group:cell_summary(frame,c,cuts,lo,hi,grid) for group,c,frame in zip(GROUPS,groups,[fn,fi,fi])}
    ref=data["native"]["x"];mu=ref.mean(0);sd=ref.std(0)
    assert np.all(sd>0)
    for group,d in data.items():
        x,y,g=d["x"],d["y"],d["g"]
        info=dict(species=sp,group=group,cells=len(x),records=int(d["records"].sum()),regions=len(np.unique(g)))
        out["cohorts"].append(dict(**info,mean_Cstar=float(y[:,0].mean()),low20_pct=float(y[:,1].mean()),high20_pct=float(y[:,2].mean())))
        for axis,step in FOCAL.items():
            j=AXES.index(axis)
            keep=[AXES.index(k) for k in w.VARIABLES if k!=axis]
            z=(x[:,keep]-mu[keep])/sd[keep]
            f=(x[:,j]-mu[j])/step
            for a,name in enumerate(OUTCOMES):
                direction=-1 if name=="existing_low20_pp" else 1
                row,curve=peak_fit(z,f,y[:,a],g,direction)
                meta=dict(**info,axis=axis,step=step,outcome=name,expected="trough" if direction<0 else "peak")
                for k2 in ("q10","q50","q90","turning_point"):
                    if k2 in row:row[k2]=row[k2]*step+mu[j]
                out["tests"].append(dict(**meta,**row))
                if curve is not None:
                    for r in curve:
                        r["water_value"]=r.pop("focal_scaled")*step+mu[j]
                        out["curves"].append(dict(**meta,**r))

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
    dry.OUT=OUT/"provenance"
    wild=dry.attach_precipitation(wild)
    receipt=json.loads((dry.OUT/"new_source_receipt.json").read_text())
    for name,h in HASH.items():assert receipt[name]["sha256"]==h and receipt[name]["n_missing"]==0
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    out={k:[] for k in ("cohorts","tests","curves")}
    for sp,group in wild.groupby("taxon_name"):
        env,_=w._background_species_audit(auth,land.dropna(subset=list(w.VARIABLES)),sp,land)
        complete=group.dropna(subset=list(w.VARIABLES))
        sn=complete.loc[complete.range_state=="native"];si=complete.loc[complete.range_state=="introduced"]
        transform,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
        assert abs(1-abs(nat-inv).sum()/2-frozen["species"][sp]["PCA_env_background_corrected_Schoener_D"])<1e-5
        run_species(sp,sn,si,transform,edges,nat,inv,out)
    for name,rows in out.items():
        d=pd.DataFrame(rows)
        if name=="tests":
            assert len(d)==72 and not d.duplicated(["species","group","axis","outcome"]).any()
            d["holm24"]=d.groupby("group").p_shape.transform(lambda p:multipletests(p,method="holm")[1])
            d["holm72"]=multipletests(d.p_shape,method="holm")[1]
        d.to_csv(OUT/(name+".csv"),index=False)
        if name!="curves":
            print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
       primary="within each domain and region, quadratic scalar response to one water axis at a time",
       endpoint_derivatives="10th and 90th water percentiles, expected peak for mean/high and trough for low",
       inference="intersection-union max of one-sided region score sign P values; Holm24 per domain and Holm72 overall",
       curves="conditional change from median climate; central 80% observed climate; not fitness",
       no_pairs=True,no_model_selection=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS frozen six cohorts, 72 planned directional shape tests",flush=True)
if __name__=="__main__":main()
