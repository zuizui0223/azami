"""Protected-source analysis; only aggregate outputs, no raw IDs or locations."""
import argparse, json
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.optimize import minimize
from scipy.special import logsumexp
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import seasonal_exposure as WC
from analysis.v5 import phenotype_probability_field as W

OUT = B.ROOT / "part2_seasonal_climate_clock"
RANGES = ("native", "introduced")
AXES = ("prec", "srad", "previous_tmax")
H, STEP, RIDGE = .5, .25, .1
MODES = ("annual_average", "uniform_month", "observed_month")
WEIGHTS = ("record", "observer")

def weights(u, mode):
    u = np.asarray(u).astype(str)
    if mode == "record":
        return np.full(len(u), 1 / len(u))
    _, inv, counts = np.unique(u, return_inverse=True, return_counts=True)
    return 1 / (len(counts) * counts[inv])

def date_month(f):
    d = pd.to_datetime(f.observed_on, format="mixed", errors="coerce", utc=True)
    return d.dt.month.fillna(0).to_numpy(int) - 1

def load(sp):
    sn, si = B.load(sp)
    joint = pd.concat([sn, si], ignore_index=True)
    wild = pd.read_csv(B.ROOT / "private/focal_wild.csv.gz",
                       dtype={"obs_id": str, "user_id": str}, low_memory=False)
    assert len(wild) == 297622 and wild.obs_id.is_unique
    f = wild.loc[wild.taxon_name == sp].reset_index(drop=True)
    assert f.obs_id.is_unique and joint.obs_id.is_unique
    ix = pd.Index(f.obs_id).get_indexer(joint.obs_id)
    assert (ix >= 0).all()
    j = f.iloc[ix]
    for k in ("latitude", "longitude"):
        np.testing.assert_allclose(j[k], joint[k], atol=1e-10, rtol=0)
    for k in ("range_state", "user_id"):
        assert np.array_equal(j[k].astype(str), joint[k].astype(str))
    assert np.array_equal(date_month(j), date_month(joint))
    mark = np.zeros(len(f), bool); mark[ix] = True
    f["joint"] = mark
    return f, (len(sn), len(si))

def build_climate(f):
    geo = f[["latitude", "longitude"]].to_numpy(float)
    pos = np.isfinite(geo).all(1) & (abs(geo[:, 0]) <= 90) & (abs(geo[:, 1]) <= 180)
    month = date_month(f)
    x = np.full((len(f), 12, 3), np.nan)
    folder = B.ROOT / "temp"; folder.mkdir(parents=True, exist_ok=True)
    monthly = WC.normals(f.loc[pos], folder)
    x[pos] = np.stack([monthly["prec"], monthly["srad"],
                       np.roll(monthly["tmax"], 1, axis=1)], axis=-1)
    complete = pos & (month >= 0) & np.isfinite(x).all((1, 2))
    return x, month, complete, pos

def scale(x):
    y = x.reshape(-1, 3)
    mu, sd = y.mean(0), y.std(0)
    if not np.isfinite(sd).all() or (sd <= 1e-8).any():
        raise ValueError("DEGENERATE_NATIVE_CLIMATE_SCALE")
    return mu, sd

def grid_spec(z):
    q = z.reshape(-1, 3)
    lo = np.floor(q.min(0) / STEP) * STEP - 4 * H - STEP
    hi = np.ceil(q.max(0) / STEP) * STEP + 4 * H + STEP
    shape = tuple((np.ceil((hi - lo) / STEP).astype(int) + 1).tolist())
    if np.prod(shape, dtype=np.int64) > 8_000_000:
        raise ValueError("FEATURE_GRID_MEMORY_GATE")
    return lo, shape

def density(z, w, lo, shape):
    assert z.ndim == 2 and z.shape[1] == 3
    assert len(z) == len(w) and np.isclose(w.sum(), 1)
    a = (z - lo) / STEP
    low = np.floor(a).astype(int); frac = a - low
    assert (low >= 0).all() and (low + 1 < np.array(shape)).all()
    h = np.zeros(np.prod(shape), dtype=float)
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                d = np.array([dx, dy, dz])
                v = w * np.prod(np.where(d, frac, 1-frac), axis=1)
                idx = np.ravel_multi_index((low+d).T, shape)
                h += np.bincount(idx, weights=v, minlength=len(h))
    np.testing.assert_allclose(h.sum(), 1, atol=1e-10)
    p = gaussian_filter(h.reshape(shape), H/STEP, mode="constant", truncate=4)
    np.testing.assert_allclose(p.sum(), 1, atol=1e-9)
    return p / p.sum()

def mode_values(z, month, w, mode):
    if mode == "annual_average": return z.mean(1), w
    if mode == "uniform_month": return z.reshape(-1, 3), np.repeat(w/12, 12)
    if mode == "observed_month": return z[np.arange(len(z)), month], w
    raise ValueError(mode)

def profile(z, month, u, weight, mode, lo, shape):
    w = weights(u, weight)
    a, w = mode_values(z, month, w, mode)
    mu = w @ a
    trace = w @ np.sum((a-mu)**2, axis=1)
    return density(a, w, lo, shape), mu, trace

def overlaps(a, b):
    v = [float(np.minimum(a, b).sum())]
    for i in range(3):
        axes = tuple(k for k in range(3) if k != i)
        v.append(float(np.minimum(a.sum(axes), b.sum(axes)).sum()))
    assert all(-1e-10 <= t <= 1+1e-10 for t in v)
    assert min(v[1:]) >= v[0]-1e-10
    return np.array(v)

def compare(f, x, month, cohort):
    u = f.user_id.astype(str).to_numpy()
    native = f.range_state.to_numpy() == "native"
    mu, sd = scale(x[native])
    z = (x-mu)/sd
    lo, shape = grid_spec(z)
    results, moments = [], []
    regions = [("all", ~native)]
    for region in sorted(f.loc[~native, "tdwg1"].astype(str).unique()):
        regions.append((region, (~native)&(f.tdwg1.astype(str).to_numpy()==region)))
    for weight in WEIGHTS:
        refs = {m: profile(z[native], month[native], u[native], weight, m, lo, shape)
                for m in MODES}
        for region, mask in regions:
            support = mask.sum() >= 20 and len(set(u[mask])) >= 10
            vals = {}
            for mode in MODES:
                rn = refs[mode]
                if support:
                    ri = profile(z[mask], month[mask], u[mask], weight, mode, lo, shape)
                    vals[mode] = overlaps(rn[0], ri[0])
                    for state, v in zip(RANGES, (rn,ri)):
                        moments.append(dict(cohort=cohort, destination=region, weight=weight,
                            mode=mode, range_state=state, trace=v[2],
                            **{f"mean_{a}":v[1][i] for i,a in enumerate(AXES)}))
                else:
                    vals[mode] = np.full(4, np.nan)
            for k, axis in enumerate(("joint",)+AXES):
                a,b,c = [vals[m][k] for m in MODES]
                results.append(dict(cohort=cohort,destination=region,weight=weight,axis=axis,
                    native_records=int(native.sum()), introduced_records=int(mask.sum()),
                    native_observers=len(set(u[native])), introduced_observers=len(set(u[mask])),
                    status="descriptive" if support else "insufficient_support",
                    annual_average_overlap=a,uniform_month_overlap=b,observed_month_overlap=c,
                    timing_alignment=c-b,observed_minus_annual=c-a))
    return results,moments,dict(cohort=cohort,scale_mean=mu.tolist(),scale_sd=sd.tolist(),grid_shape=shape)

def calendar(lat):
    t = (np.arange(12)[None,:] + 6*(lat[:,None] < 0)) * (2*np.pi/12)
    harmonic = np.stack([np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)],axis=-1)
    return np.concatenate([harmonic,harmonic*(np.abs(lat)[:,None,None]/90)],axis=2)

def features(lat,x,mu,sd):
    cal = calendar(lat)
    z=(x-mu)/sd
    return (cal, np.concatenate([cal,z,z*z],axis=2))

def objective(b, x, m, w):
    logit=np.einsum("ijk,k->ij",x,b)
    norm=logsumexp(logit,axis=1)
    target=logit[np.arange(len(x)),m]
    p=np.exp(logit-norm[:,None])
    p[np.arange(len(x)),m]-=1
    val=w@(norm-target)+RIDGE/2*(b@b)
    grad=np.einsum("i,ij,ijk->k",w,p,x)+RIDGE*b
    return float(val),grad

def fit(x,m,u):
    w=weights(u,"observer")
    res=minimize(objective,np.zeros(x.shape[2]),args=(x,m,w),jac=True,method="L-BFGS-B",
                 options=dict(maxiter=500,ftol=1e-13,gtol=1e-8))
    gap=float(np.sum(res.jac**2)/(2*RIDGE))
    if not np.isfinite(gap) or gap>1e-6:
        raise ValueError("CONDITIONAL_MONTH_FIT_NOT_CERTIFIED")
    return res.x,gap

def logp(x,m,b):
    logits=np.einsum("ijk,k->ij",x,b)
    return logits[np.arange(len(x)),m]-logsumexp(logits,axis=1)

def timing(f,x,m,cohort):
    native=f.range_state.to_numpy()=="native"
    u=f.user_id.astype(str).to_numpy()
    geo=f[["latitude","longitude"]].to_numpy(float)
    folds=W.folds(geo); blocks=B.R.block(f); halves=B.E.obs_fold(u)
    all_scores=[]; diagnostics=[]; support=[]
    scenarios=(("native_to_native",native,native),
               ("native_to_introduced",native,~native),
               ("introduced_to_introduced",~native,~native))
    for scenario,src,dst in scenarios:
        saved=[]
        for k in np.unique(folds):
            for h in (0,1):
                test=np.flatnonzero(dst&(folds==k)&(halves==h))
                if len(test)==0:continue
                tb=np.unique(blocks[test])
                tr=np.flatnonzero(src&(folds!=k)&(halves!=h)&~np.isin(blocks,tb))
                nt=np.flatnonzero(native&(folds!=k)&(halves!=h)&~np.isin(blocks,tb))
                valid=len(set(u[tr]))>=20 and len(set(u[nt]))>=20 and len(np.unique(blocks[tr]))>=2
                support.append(dict(cohort=cohort,scenario=scenario,fold=int(k),half=h,
                    train_records=len(tr),test_records=len(test),train_observers=len(set(u[tr])),
                    test_observers=len(set(u[test])),status="eligible" if valid else "insufficient_support"))
                if not valid:continue
                assert not set(u[tr])&set(u[test]) and not set(u[nt])&set(u[test])
                assert not set(blocks[tr])&set(blocks[test]) and not set(blocks[nt])&set(blocks[test])
                mu,sd=scale(x[nt])
                a=features(geo[tr,0],x[tr],mu,sd)
                b=features(geo[test,0],x[test],mu,sd)
                pred=[np.full(len(test),-np.log(12))]
                for name,aa,bb in zip(("calendar","calendar_climate"),a,b):
                    coef,gap=fit(aa,m[tr],u[tr])
                    pred.append(logp(bb,m[test],coef))
                    diagnostics.append(dict(cohort=cohort,scenario=scenario,fold=int(k),half=h,model=name,gap=gap))
                saved.append((test,np.column_stack(pred)))
        if not saved:continue
        ids=np.concatenate([a for a,b in saved]); val=np.concatenate([b for a,b in saved])
        assert len(np.unique(ids))==len(ids) and np.isfinite(val).all()
        for weight in WEIGHTS:
            w=weights(u[ids],weight)
            mean=w@val
            bb=np.unique(blocks[ids])
            # Conditional block-equal paired resampling; point estimand also block-equal.
            group=np.stack([weights(u[ids][blocks[ids]==b],weight)@val[blocks[ids]==b] for b in bb])
            assert np.isfinite(group).all()
            contrast=group[:,2]-group[:,1]
            lo=hi=np.nan
            if len(bb)>=8:
                rng=np.random.default_rng(20261210)
                draws=rng.integers(0,len(bb),size=(399,len(bb)))
                lo,hi=np.quantile(contrast[draws].mean(1),[.025,.975])
            all_scores.append(dict(cohort=cohort,scenario=scenario,weight=weight,
                records=len(ids),observers=len(set(u[ids])),blocks=len(bb),
                uniform_logp=mean[0],calendar_logp=mean[1],calendar_climate_logp=mean[2],
                calendar_gain=mean[1]-mean[0],climate_gain=mean[2]-mean[1],
                block_equal_climate_gain=contrast.mean(),lo=lo,hi=hi,
                status="conditional_pointwise" if len(bb)>=8 else "descriptive_only"))
    return all_scores,diagnostics,support

def self_test():
    rng=np.random.default_rng(71)
    z=rng.normal(size=(240,12,3));m=rng.integers(0,12,240)
    lo,shape=grid_spec(z);w=np.ones(240)/240
    for mode in MODES:
        a,b=mode_values(z,m,w,mode);p=density(a,b,lo,shape)
        np.testing.assert_allclose(overlaps(p,p),1,atol=1e-10)
    # Constant site climate across months has identical uniform and observed distributions.
    q=np.repeat(z[:,:1],12,axis=1);a,b=mode_values(q,m,w,"uniform_month")
    p=density(a,b,lo,shape);a,b=mode_values(q,m,w,"observed_month")
    np.testing.assert_allclose(overlaps(p,density(a,b,lo,shape)),1,atol=1e-10)
    # Conditional model gradient and ability to identify month association.
    x=rng.normal(size=(240,12,3));b=np.array([.2,-.3,.1]);d=rng.normal(size=3)
    val,g=objective(b,x,m,w)
    fd=(objective(b+1e-6*d,x,m,w)[0]-objective(b-1e-6*d,x,m,w)[0])/2e-6
    np.testing.assert_allclose(fd,g@d,atol=1e-7)
    m=x[:,:,0].argmax(1);b,gap=fit(x,m,np.arange(len(m)))
    assert logp(x,m,b).mean()>-np.log(12) and gap<=1e-6
    np.testing.assert_allclose(weights(["a","a","b"],"observer"),[.25,.25,.5])
    print("PASS density mass, identical-location invariant, overlap, conditional likelihood gradient and fit")

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    f,expected=load(sp);x,m,valid,pos=build_climate(f)
    outputs={k:[] for k in ("coverage","overlap","moments","timing_scores","fit_diagnostics","timing_support")}
    scales=[]
    for cohort,base in (("joint",f.joint.to_numpy(bool)),("all_wild",np.ones(len(f),bool))):
        for i,rg in enumerate(RANGES):
            ix=base&(f.range_state.to_numpy()==rg)
            if cohort=="joint":assert ix.sum()==expected[i]
            outputs["coverage"].append(dict(cohort=cohort,range_state=rg,records=int(ix.sum()),
                valid_coordinates=int((ix&pos).sum()),valid_dates=int((ix&(m>=0)).sum()),
                all_months_complete=int((ix&np.isfinite(x).all((1,2))).sum()),
                retained=int((ix&valid).sum()),observers_retained=f.loc[ix&valid,"user_id"].nunique()))
        keep=base&valid
        d=f.loc[keep].reset_index(drop=True);z=x[keep];mm=m[keep]
        if cohort=="joint" and keep.sum()!=base.sum():
            print("JOINT_ROSTER_REDUCED: report exclusions; do not claim original complete roster",flush=True)
        r,p,s=compare(d,z,mm,cohort);outputs["overlap"].extend(r);outputs["moments"].extend(p);scales.append(s)
        r,p,s=timing(d,z,mm,cohort);outputs["timing_scores"].extend(r);outputs["fit_diagnostics"].extend(p);outputs["timing_support"].extend(s)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in outputs.items():
        df=pd.DataFrame(rows);df["species"]=sp
        assert not set(df)&{"obs_id","user_id","latitude","longitude","block","cell"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name in ("coverage","timing_scores"):print(df.to_string(index=False),flush=True)
        if name=="overlap":print(df[(df.destination=="all")&(df.axis=="joint")].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,joint_original=expected,axes=AXES,
        h=H,step=STEP,ridge=RIDGE,scales=scales,aggregate_only=True,
        estimand="same-location climate timing and conditional record-month prediction; not effort-corrected flowering or spatial-month SDM"),indent=2)+"\n")

if __name__=="__main__":main()
