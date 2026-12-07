"""All-cell climate gradients of chroma, no geographic pairing.

Freeze original five-axis 95% native-core classification, 1-degree cells,
and original three-trait eligible records. Four water axes, each with the
other original climate axes as nuisance. Primary within-20-degree-block
linear means/tails and joint linear/quadratic empirical-CDF score tests.
Report all tests, separately Holm-adjusted within three fixed range groups.
No matching, phenotype-selected thresholds, or private records exported.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from itertools import product
from scipy.stats import t as student_t
from scipy.spatial import cKDTree
from statsmodels.stats.multitest import multipletests
from analysis.v5 import phenotype_water_interaction as w
from analysis.v5 import supervisor_dry_season_chelsa as dry
from analysis.v5.phenotype_native_periphery import classify
from analysis.v5.phenotype_redistribution import cellkeys,weighted_quantile

ROOT=w.ROOT
OUT=ROOT/"supervisor_allcell_water_chroma"
HASH={"chelsa_bio14":"629142630d3a46c89f22048eaef13cd7b5789217f8396d31699c0650fccdd428",
      "chelsa_bio17":"ab7367951c2a4b69e9eb0711a23d897e311f5f6b87219abb4d45900ed5cbcf38"}
AXES=list(w.VARIABLES)+list(dry.FIELDS)
FOCAL={"chelsa_bio12":500.,"chelsa_bio15":20.,"chelsa_bio14":10.,"chelsa_bio17":10.}
GROUPS=("native","introduced_analogous","introduced_novel")
OUTCOMES=("mean_chroma","existing_low20_pp","existing_high20_pp")
EXPECTED_N={"Cirsium arvense":(1366,823,30),"Cirsium vulgare":(1113,931,190)}
EXPECTED_RECORDS={"Cirsium arvense":(18505,22269),"Cirsium vulgare":(13115,25532)}
SEED=20261207
Q=np.arange(1,20)/20
MIN_G=8
MIN_N=25

def center_blocks(a,g):
    a=np.asarray(a,float);out=a.copy()
    for v in np.unique(g):
        s=g==v;out[s]-=a[s].mean(axis=0)
    return out

def residualize(a,z):
    if not z.shape[1]:return a.copy()
    return a-z@np.linalg.lstsq(z,a,rcond=None)[0]

def cell_summary(f,c,cuts,lo,hi,grid):
    v,ix,_=w.joint_records(f,c,w.COLS,False)
    n=len(c);k=w.NAMES.index("chroma");a=v[:,k]
    cnt=np.bincount(ix,minlength=n)
    assert np.all(cnt>0)
    def avg(y):return np.bincount(ix,weights=y,minlength=n)/cnt
    y=np.column_stack([avg(a),100*avg((a>=lo[k])&(a<cuts[k,0])),
                       100*avg((a>=cuts[k,-1])&(a<=hi[k]))])
    cdf=np.column_stack([avg(a<t) for t in grid])
    x=f.groupby("cellkey")[AXES].median().reindex(cellkeys(c)).to_numpy(float)
    assert np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(cdf).all()
    return dict(x=x,y=y,cdf=cdf,g=c.block.to_numpy(),records=cnt)

def signs(k):
    if k<=15:return np.array(list(product([-1.,1.],repeat=k))),0
    return np.random.default_rng(SEED).choice([-1.,1.],size=(19999,k)),1

def score_test(scores):
    # Simultaneous max statistic over standardized scores. Region-wide signs
    # preserve all endpoint correlations. Approximate fitted-nuisance test.
    s=np.asarray(scores,float)
    norm=np.sqrt((s*s).sum(0))
    use=norm>1e-12
    if not use.any():return 1.,0,0
    z=s[:,use]/norm[use]
    obs=np.max(abs(z.sum(0)))
    flips,add=signs(len(s))
    t=np.max(abs(flips@z),axis=1)
    return float(((t>=obs-1e-12).sum()+add)/(len(t)+add)),len(t),int(use.sum())

def design_ok(z,f,g):
    n=len(g);ids=np.unique(g)
    full=np.column_stack([z,f])
    informative=sum(np.linalg.norm(f[g==a])>1e-10 for a in ids)
    # Check residualized focal support, not just nonempty region count.
    r=residualize(f,z)
    effective=sum(np.linalg.norm(r[g==a])>1e-10 for a in ids)
    ok=(n>=MIN_N and len(ids)>=MIN_G and effective>=MIN_G
        and n>len(ids)+full.shape[1]+5
        and np.linalg.matrix_rank(full)==full.shape[1]
        and np.linalg.cond(full)<1e6)
    return ok,informative,effective

def scalar(z,f,y,g):
    z=center_blocks(z,g);f=center_blocks(f[:,None],g)
    y=center_blocks(y[:,None],g).ravel()
    ids=np.unique(g);ok,_,eff=design_ok(z,f,g)
    row=dict(status="estimated" if ok else "insufficient_support",informative_regions=eff,p_score=1.)
    if not ok:return row
    x=np.column_stack([z,f]);b=np.linalg.lstsq(x,y,rcond=None)[0];r=y-x@b
    s=np.stack([x[g==a].T@r[g==a] for a in ids])
    bread=np.linalg.inv(x.T@x);n,p=x.shape
    # Absorbed region intercepts consume degrees of freedom.
    cov=bread@(s.T@s)@bread*len(ids)/(len(ids)-1)*(n-1)/(n-p-len(ids))
    se=float(np.sqrt(max(cov[-1,-1],0)))
    if not np.isfinite(se) or se<=1e-12:
        row["status"]="degenerate_se";return row
    xr=residualize(f,z).ravel();yr=residualize(y,z)
    scores=np.array([xr[g==a]@yr[g==a] for a in ids])
    pv,patterns,_=score_test(scores[:,None])
    crit=student_t.ppf(.975,len(ids)-1)
    row.update(beta=float(b[-1]),lo=float(b[-1]-crit*se),hi=float(b[-1]+crit*se),
        p_score=pv,p_t=float(2*student_t.sf(abs(b[-1]/se),len(ids)-1)),
        vif=float(np.sum(f*f)/np.sum(xr*xr)),score_patterns=patterns)
    # Same model and all cells, omit one region at a time for sign diagnostic.
    keep=[]
    for a in ids:
        use=g!=a
        xx=x[use]
        if np.linalg.matrix_rank(xx)==x.shape[1]:
            keep.append(float(np.linalg.lstsq(xx,y[use],rcond=None)[0][-1]))
    row.update(leave_region_valid=len(keep),leave_region_positive=int(sum(q>0 for q in keep)),
               leave_region_min=min(keep) if keep else np.nan,leave_region_max=max(keep) if keep else np.nan)
    return row

def distribution(z,f,y,g):
    # Fixed linear and quadratic water response over 19 native CDF thresholds.
    z=center_blocks(z,g); f=center_blocks(np.column_stack([f,f*f]),g);y=center_blocks(y,g)
    ok,_,eff=design_ok(z,f,g)
    row=dict(status="estimated" if ok else "insufficient_support",informative_regions=eff,p_score=1.)
    if not ok:return row,None
    xr=residualize(f,z);yr=residualize(y,z)
    scores=np.stack([(xr[g==a].T@yr[g==a]).ravel() for a in np.unique(g)])
    p,patterns,k=score_test(scores)
    row.update(p_score=p,score_patterns=patterns,components=k)
    b=np.linalg.lstsq(np.column_stack([z,f]),y,rcond=None)[0][-2:]
    return row,b

def pooled(z,f,y):
    x=np.column_stack([np.ones(len(f)),z,f])
    if np.linalg.matrix_rank(x)<x.shape[1]:return np.full(y.shape[1],np.nan)
    return np.linalg.lstsq(x,y,rcond=None)[0][-1]

def support_fraction(ref,target,sd,cols):
    a=ref[:,cols]/sd[cols];b=target[:,cols]/sd[cols]
    # No paired inference: only fraction of cells with any nearby climate.
    # Exact nearest admissible neighbor in max-axis AND RMS thresholds.
    tree=cKDTree(a);near=tree.query_ball_point(b,r=np.sqrt(len(cols))*.9/np.sqrt(3))
    return np.array([any(np.max(abs(a[j]-v))<=1.+1e-10 for j in ids)
                     for v,ids in zip(b,near)],bool)

def contrast(data,mu,sd,sp,tests,profiles):
    # Same-region, common climate support, no pairing: both domains can
    # contribute any number of cells, only retain cells with some opposite-
    # domain climate neighbor within fixed bounds on all seven axes.
    a,b=data[GROUPS[1]],data[GROUPS[2]]
    aa=np.zeros(len(a["x"]),bool);bb=np.zeros(len(b["x"]),bool)
    for g in np.intersect1d(a["g"],b["g"]):
        ia=np.flatnonzero(a["g"]==g);ib=np.flatnonzero(b["g"]==g)
        cols=np.arange(len(AXES))
        aa[ia]=support_fraction(b["x"][ib],a["x"][ia],sd,cols)
        bb[ib]=support_fraction(a["x"][ia],b["x"][ib],sd,cols)
    x=np.vstack([a["x"][aa],b["x"][bb]])
    y=np.vstack([a["y"][aa],b["y"][bb]])
    g=np.r_[a["g"][aa],b["g"][bb]]
    f=np.r_[np.zeros(aa.sum()),np.ones(bb.sum())]
    common=np.intersect1d(a["g"][aa],b["g"][bb]);use=np.isin(g,common)
    x,y,g,f=x[use],y[use],g[use],f[use]
    info=dict(species=sp,analogous_cells=int((f==0).sum()),novel_cells=int((f==1).sum()),
        regions=len(common),all_analogous=len(aa),all_novel=len(bb))
    profiles.append(info)
    for j,name in enumerate(OUTCOMES):
        if len(g) and min(info["analogous_cells"],info["novel_cells"])>=MIN_N:
            row=scalar((x-mu)/sd,f,y[:,j],g)
        else:row=dict(status="insufficient_support",p_score=1.)
        tests.append(dict(**info,outcome=name,**row))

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
        out["cohorts"].append(dict(**info,mean_Cstar=float(y[:,0].mean()),low20_pct=float(y[:,1].mean()),
             high20_pct=float(y[:,2].mean()),native_Cstar_q20=float(cuts[k,0]),native_Cstar_q80=float(cuts[k,-1])))
        for axis,step in FOCAL.items():
            j=AXES.index(axis)
            keep=[AXES.index(k) for k in w.VARIABLES if k!=axis]
            z=(x[:,keep]-mu[keep])/sd[keep]
            f=(x[:,j]-mu[j])/step
            bp=pooled(z,f,y)
            meta=dict(**info,axis=axis,step=step)
            for a,name in enumerate(OUTCOMES):
                row=scalar(z,f,y[:,a],g)
                out["tests"].append(dict(**meta,outcome=name,pooled_beta=bp[a],**row))
            row,b=distribution(z,f,d["cdf"],g)
            out["tests"].append(dict(**meta,outcome="cdf_linear_quadratic",**row))
            if b is not None:
                for i,p in enumerate(Q):
                    out["cdf_coefficients"].append(dict(**meta,native_quantile=float(p),threshold=grid[i],
                        linear=b[0,i],quadratic=b[1,i]))
            # Descriptive fixed quantile-binned climate/phenotype profile.
            # Equal cell weight, no geographic coordinates or block identifiers.
            # Only >=10 cells per displayed bin.
            bins=np.unique(np.quantile(x[:,j],np.linspace(0,1,6)))
            for h in range(len(bins)-1):
                use=(x[:,j]>=bins[h]) & ((x[:,j]<=bins[h+1]) if h==len(bins)-2 else (x[:,j]<bins[h+1]))
                if use.sum()<10:continue
                out["profiles"].append(dict(**meta,bin=h,cells_in_bin=int(use.sum()),axis_median=float(np.median(x[use,j])),
                    mean_Cstar=float(y[use,0].mean()),low20_pct=float(y[use,1].mean()),high20_pct=float(y[use,2].mean())))
        if group!="native":
            for compare in ("native","introduced_analogous" if group=="introduced_novel" else "introduced_novel"):
                a=data[compare]["x"]
                for typ,cols in [("water4",np.array([AXES.index(k) for k in FOCAL])),("climate7",np.arange(len(AXES)))]:
                    s=support_fraction(a,x,sd,cols)
                    out["support"].append(dict(**info,reference=compare,dimensions=typ,supported_cells=int(s.sum()),fraction=float(s.mean())))
    contrast(data,mu,sd,sp,out["contrast"],out["contrast_support"])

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
    out={k:[] for k in ("cohorts","tests","cdf_coefficients","profiles","support","contrast","contrast_support")}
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
            assert len(d)==96 and not d.duplicated(["species","group","axis","outcome"]).any()
            d["holm32"]=d.groupby("group").p_score.transform(lambda p:multipletests(p,method="holm")[1])
            d["holm96"]=multipletests(d.p_score,method="holm")[1]
        if name=="contrast":
            assert len(d)==6;d["holm6"]=multipletests(d.p_score,method="holm")[1]
        d.to_csv(OUT/(name+".csv"),index=False)
        if name in ("cohorts","tests","support","contrast","contrast_support"):
            print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.8g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory",primary="within region, introduced novel",
       four_water_axes=list(FOCAL),outcomes=list(OUTCOMES)+["CDF at 19 fixed native quantiles, linear and quadratic water terms"],
       inference="region score signs; Holm32 per group; Holm96 also retained",
       no_pairs=True,other_original_climate_axes_adjusted=True,no_phenotype_threshold_search=True,
       shared_support="any opposite-domain cell within same region, 7-axis RMS <= .9/sqrt(3) and max axis <= 1 native SD",no_causal_inference=True),indent=2)+"\n")
    print("PASS verified all six domain cohorts and 96 fixed all-cell tests",flush=True)
if __name__=="__main__":main()
