"""Native-only nonlinear S2 photographic phenotype transport, aggregate only.

Distribution-sensitive RFF split forest is a fixed DRF-inspired approximation,
not the published drf package. See frozen design for limits.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge

SEED = 20261213
TREES, DRAWS, FREQ, MC, BOOT = 48, 32, 12, 262144, 399
MODELS = ("M0_native", "ridge_residual", "RF_mean_split", "RF_distribution_split")
WEIGHTS = ("record", "observer")
TRAITS = ("angle", "chroma", "outline")
COLS = ("scan_orientation_image_vertical_angle", "scan_corolla_lab_chroma",
        "scan_capitulum_outline_aspect_ratio")
CENTER = np.array([72.57813529849862, 24.181871830597025, 1.024468170410951])
SCALE = np.array([40.74375173475577, 11.186967902031052, 0.13469279827062752])
COUNTS = {"arvense": (45875, 40577), "vulgare": (30560, 44077)}
OUT = Path("work/submission/part2_distribution_forest_transfer")

def stable_seed(s):
    return int.from_bytes(hashlib.blake2b(str(s).encode(), digest_size=4,
                                         person=b"azamiRF").digest(), "little")

def observer_bucket(users):
    return np.array([stable_seed(u) % 4 for u in users], dtype=int)

def geographic_fold(block):
    p = np.random.default_rng(SEED).permutation(162)
    lookup = np.empty(162, int)
    lookup[p] = np.arange(162) % 4
    return lookup[block]

def weights(users, mode):
    if mode == "record":
        return np.full(len(users), 1. / len(users))
    _, ix, n = np.unique(users, return_inverse=True, return_counts=True)
    return 1. / (len(n) * n[ix])

def split_masks(native, blocks, users):
    gf = geographic_fold(blocks)
    h = observer_bucket(users)
    for g in range(4):
        for k in range(2):
            target = (gf == g) & (h % 2 == k)
            train = native & (gf != g)
            a = train & (h == 1-k)
            b = train & (h == 3-k)
            assert not (a & b).any() and not ((a | b) & target).any()
            assert not set(users[a]) & set(users[b])
            assert not set(users[a | b]) & set(users[target])
            assert not set(blocks[a | b]) & set(blocks[target])
            yield g, k, a, b, target

def support_gate(xa, xb, xt, ba, bb):
    mu, sd = xa.mean(0), xa.std(0)
    if not np.isfinite(sd).all() or (sd <= 1e-10).any():
        raise ValueError("constant feature in native structure")
    a, b, t = [(x-mu)/sd for x in (xa, xb, xt)]
    d = np.full(len(b), np.nan)
    for k in np.unique(bb):
        jj = bb == k
        other = ba != k
        if other.any():
            d[jj] = cKDTree(a[other]).query(b[jj], k=1)[0]
    good = np.isfinite(d)
    if good.sum() < 100:
        raise ValueError("fewer than 100 cross-block native calibration distances")
    cut = float(np.quantile(d[good], .95))
    dist = cKDTree(a).query(t, k=1)[0]
    return dist <= cut + 1e-12, cut, int(good.sum())

def rff(y):
    omega = np.random.default_rng(SEED).normal(size=(y.shape[1], FREQ)) / .5
    z = y @ omega
    return np.column_stack([np.cos(z), np.sin(z)]) / np.sqrt(FREQ)

def forest_samples(model, xc, yc, wc, xt, rng):
    # Structure trees are fitted on independent observers. All response draws
    # come exclusively from calibration donors, not from in-bag outcomes.
    n = len(xt)
    choice = rng.integers(0, len(model.estimators_), size=(n, DRAWS))
    flat = choice.ravel()
    out = np.empty((n*DRAWS, yc.shape[1]), dtype=np.float32)
    fallback = 0
    for t, tree in enumerate(model.estimators_):
        pos = np.flatnonzero(flat == t)
        if not len(pos):
            continue
        dl = tree.apply(xc)
        tl = tree.apply(xt)[pos // DRAWS]
        order = np.argsort(dl, kind="stable")
        cuts = np.r_[0, np.flatnonzero(np.diff(dl[order]))+1, len(dl)]
        donor = {int(dl[order[i]]): order[i:j] for i, j in zip(cuts[:-1], cuts[1:])}
        o = np.argsort(tl, kind="stable")
        cuts = np.r_[0, np.flatnonzero(np.diff(tl[o]))+1, len(tl)]
        for i, j in zip(cuts[:-1], cuts[1:]):
            pp = pos[o[i:j]]
            idx = donor.get(int(tl[o[i]]))
            if idx is None:
                fallback += len(pp)
                idx = np.arange(len(yc))
            w = wc[idx]
            out[pp] = yc[rng.choice(idx, size=len(pp), p=w/w.sum())]
    return out.reshape(n, DRAWS, -1), fallback / (n*DRAWS)

def model_draws(xa, ya, wa, xc, yc, wc, xt, seed):
    # Center/scale inputs on structure only; tree settings frozen.
    mu, sd = xa.mean(0), xa.std(0)
    if (sd <= 1e-10).any():
        raise ValueError("constant structure predictor")
    xa, xc, xt = [(x-mu)/sd for x in (xa, xc, xt)]
    rng = np.random.default_rng(seed)
    ids = rng.choice(len(yc), size=(len(xt), DRAWS), p=wc)
    yield MODELS[0], yc[ids].astype(np.float32), 0.
    reg = Ridge(alpha=1.).fit(xa, ya, sample_weight=wa*len(wa))
    resid = yc-reg.predict(xc)
    yield MODELS[1], (reg.predict(xt)[:,None,:]+resid[ids]).astype(np.float32), 0.
    for name, target in [(MODELS[2], ya), (MODELS[3], rff(ya))]:
        rf = RandomForestRegressor(n_estimators=TREES, min_samples_leaf=64,
                max_features=.8, max_samples=.8, bootstrap=True,
                random_state=seed, n_jobs=2)
        rf.fit(xa, target, sample_weight=wa*len(wa))
        p, fallback = forest_samples(rf, xc, yc, wc, xt, np.random.default_rng(seed+17))
        yield name, p, fallback

def energy_scores(y, p):
    a = np.linalg.norm(p-y[:,None,:], axis=2).mean(1)
    b = np.linalg.norm(p[:,::2,:]-p[:,1::2,:], axis=2).mean(1)
    return a-.5*b

def marginal_distance(y, p, w, seed, mc=MC):
    # Independent pair draws from observed and predicted marginal mixtures.
    # Common random numbers across methods. Keep signed MC estimates.
    rng = np.random.default_rng(seed)
    q = rng.choice(len(y), size=(4, mc), p=w)
    j = rng.integers(0, p.shape[1], size=(2, mc))
    a, b = p[q[0], j[0]], p[q[1], j[1]]
    c, d = y[q[2]], y[q[3]]
    v = (np.linalg.norm(a-c, axis=1)+np.linalg.norm(b-d, axis=1)
         -np.linalg.norm(a-b, axis=1)-np.linalg.norm(c-d, axis=1))
    return float(v.mean()), float(v.std(ddof=1)/np.sqrt(mc))

def block_interval(delta, w, block, seed):
    ids, iv = np.unique(block, return_inverse=True)
    if len(ids) < 8:
        return np.nan, np.nan
    a = np.bincount(iv, weights=w*delta)
    b = np.bincount(iv, weights=w)
    rng = np.random.default_rng(seed)
    z = rng.multinomial(len(ids), np.full(len(ids), 1/len(ids)), size=BOOT)
    v = (z@a)/(z@b)
    return tuple(np.quantile(v, [.025, .975]))

def moment_vector(y, w, q20, q80):
    m = w@y
    z = y-m
    cov = (z*w[:,None]).T@z
    sd = np.sqrt(np.diag(cov))
    low = w@(y < q20)
    high = w@(y >= q80)
    cor = [cov[i,j]/(sd[i]*sd[j]) if min(sd[i],sd[j]) > 1e-10 else np.nan
           for i,j in ((0,1),(0,2),(1,2))]
    return np.r_[m, sd, low, high, cor]

def summarize(y, pred, users, blocks, region, native, core, common, valid,
              mode, panel, q20, q80, species, domain):
    rows, moments, counts = [], [], []
    masks = []
    for name, arm in (("native_holdout", native), ("introduced", ~native)):
        masks.extend([(name, "all", arm), (name, "feature_supported", arm & common),
                      (name, "feature_unsupported", arm & ~common)])
    for k, name in ((0,"core95_inside"), (1,"core95_exterior"), (-1,"core95_unclassified")):
        masks.append(("introduced", name, ~native & (core == k)))
        masks.append(("introduced", name+"_supported", ~native & (core == k) & common))
    for r in sorted(set(region[~native])):
        masks.extend([("introduced", "destination_"+str(r), (~native)&(region==r)),
                      ("introduced", "destination_"+str(r)+"_supported",
                       (~native)&(region==r)&common)])
    endpoints = [f"{a}_{b}" for a in ("mean","sd","low20","high20") for b in TRAITS]
    endpoints += ["corr_angle_chroma","corr_angle_outline","corr_chroma_outline"]
    for arm, scope, mask in masks:
        meta = dict(species=species, domain=domain, panel=panel, weight=mode,
                    arm=arm, scope=scope)
        keep = mask & valid
        n = int(keep.sum())
        nu = len(set(users[keep]))
        if n < 32 or nu < 8:
            counts.append(dict(**meta, status="insufficient_or_failed", records=np.nan,
                               observers=np.nan, blocks=np.nan, coverage=np.nan))
            continue
        b = blocks[keep]
        w = weights(users[keep], mode)
        meta.update(records=n, observers=nu, blocks=len(np.unique(b)),
                    coverage=n/max(1,int(mask.sum())))
        counts.append(dict(**meta, status="scored"))
        yy = y[keep]
        base = pred[MODELS[0]][keep]
        es0 = energy_scores(yy, base)
        seed = stable_seed((species,domain,mode,arm,scope))
        d0, se0 = marginal_distance(yy, base, w, seed)
        obs = moment_vector(yy,w,q20,q80)
        for model in MODELS:
            p = pred[model][keep]
            es = energy_scores(yy,p)
            gain = es0-es
            lo,hi = block_interval(gain,w,b,seed)
            d,se = (d0,se0) if model == MODELS[0] else marginal_distance(yy,p,w,seed)
            ratio = 1-d/d0 if d0 > max(.02,3*se0) else np.nan
            rms = np.sqrt(w@np.mean((p.mean(1)-yy)**2,axis=1))
            rows.append(dict(**meta, model=model, energy_score=w@es, gain_energy=w@gain,
                       gain_lo=lo,gain_hi=hi, marginal_energy_distance=d,
                       marginal_mc_se=se, baseline_distance=d0, baseline_mc_se=se0,
                       distance_reduction=ratio, joint_rmse=rms))
            z = moment_vector(p.reshape(-1,3).astype(float),np.repeat(w/DRAWS,DRAWS),
                              q20,q80)
            for e,a,c in zip(endpoints,obs,z):
                moments.append(dict(**meta,model=model,endpoint=e,observed=a,
                                    predicted=c,residual=a-c))
    return rows,moments,counts

def run(species, domain):
    # Imports are deferred so the synthetic tests never need source access.
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as clock
    sn,si = B.load("Cirsium "+species)
    assert (len(sn),len(si)) == COUNTS[species]
    f = pd.concat([sn,si],ignore_index=True)
    assert f.obs_id.is_unique
    base_n = len(f)
    climate = f[B.CLIMATE].to_numpy(float)
    assert climate.shape[1] == 5 and np.isfinite(climate).all()
    panels = {"annual": climate}
    if domain == "seasonal":
        x,month,complete,_ = clock.build_climate(f)
        f = f.loc[complete].reset_index(drop=True)
        climate = climate[complete]
        month = month[complete]
        x = x[complete]
        phase = (month+6*(f.latitude.to_numpy()<0))*2*np.pi/12
        cal = np.column_stack([np.sin(phase),np.cos(phase)])
        obs_month = x[np.arange(len(x)),month]
        panels = {"calendar":cal, "annual_calendar":np.column_stack([climate,cal]),
                  "annual_calendar_monthly":np.column_stack([climate,cal,obs_month])}
    y = (f[list(COLS)].to_numpy(float)-CENTER)/SCALE
    native = f.range_state.to_numpy()=="native"
    assert np.isfinite(y).all() and native.any() and (~native).any()
    users = f.user_id.astype(str).to_numpy()
    blocks = B.R.block(f)
    region = np.asarray(B.R.region(f)).astype(str)
    core = f.core95.to_numpy()
    n = len(f)
    valid = np.zeros(n,bool)
    common = np.zeros(n,bool)
    folds,support = [],[]
    for g,h,a,b,t in split_masks(native,blocks,users):
        if not t.any():
            continue
        meta = dict(species=species,domain=domain,geo_fold=g,observer_half=h)
        if min(a.sum(),b.sum()) < 256:
            support.append(dict(**meta,panel="all",status="too_few_native_donors"))
            continue
        ok = np.ones(int(t.sum()),bool)
        info = []
        try:
            for panel,x in panels.items():
                flag,cut,ref = support_gate(x[a],x[b],x[t],blocks[a],blocks[b])
                ok &= flag
                info.append(dict(**meta,panel=panel,status="ok",threshold=cut,
                                 reference_count=ref,target_count=int(t.sum()),
                                 supported_count=int(flag.sum()),structure_count=int(a.sum()),
                                 donor_count=int(b.sum())))
        except ValueError as e:
            support.append(dict(**meta,panel="all",status=str(e)))
            continue
        support.extend(info)
        common[t] = ok
        valid[t] = True
        folds.append((g,h,a,b,t))
    if not valid.any():
        raise ValueError("no eligible crossfit folds")
    # Native reference cutoffs are reporting only; never used by a fitted model.
    q20,q80 = np.quantile(y[native],[.2,.8],axis=0)
    out,mom,cnt,diagnostic = [],[],[],[]
    for mode in WEIGHTS:
        for panel,x in panels.items():
            pred = {k:np.full((n,DRAWS,3),np.nan,np.float32) for k in MODELS}
            for g,h,a,b,t in folds:
                wa,wb = weights(users[a],mode),weights(users[b],mode)
                seed = stable_seed((species,g,h))
                for name,p,fallback in model_draws(x[a],y[a],wa,x[b],y[b],wb,x[t],seed):
                    assert p.shape==(int(t.sum()),DRAWS,3) and np.isfinite(p).all()
                    pred[name][t] = p
                    diagnostic.append(dict(species=species,domain=domain,panel=panel,
                            weight=mode,model=name,geo_fold=g,observer_half=h,
                            empty_leaf_draw_fraction=fallback))
            for name in MODELS:
                assert np.array_equal(np.isfinite(pred[name]).all((1,2)),valid)
            r,m,c = summarize(y,pred,users,blocks,region,native,core,common,valid,
                              mode,panel,q20,q80,species,domain)
            out.extend(r);mom.extend(m);cnt.extend(c)
            print(species,domain,mode,panel,"completed aggregate groups",len(c),flush=True)
            del pred
    OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in (("scores",out),("moments",mom),("groups",cnt),
                      ("support",support),("fallback",diagnostic)):
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False)
    summary=dict(species=species,domain=domain,original_records=base_n,
            eligible_records=n,native_records=int(native.sum()),
            introduced_records=int((~native).sum()),valid_records=int(valid.sum()),
            supported_records=int((valid&common).sum()),
            native_supported=int((native&valid&common).sum()),
            introduced_supported=int(((~native)&valid&common).sum()),
            panels=list(panels),models=MODELS,weights=WEIGHTS,
            scoring_draws=DRAWS,mc_pairs=MC,folds=len(folds),
            scope="exploratory statistical transport; no causal contribution or adaptation")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)

def self_test():
    rng = np.random.default_rng(SEED)
    n=2048
    def simulate():
        x=rng.uniform(-1,1,(n,2))
        z=rng.normal(size=n)
        y=np.column_stack([z,np.where(x[:,0]>0,z,-z)+.08*rng.normal(size=n),
                           .15*rng.normal(size=n)])
        return x,y
    a,ya=simulate();b,yb=simulate();t,yt=simulate()
    w=np.full(n,1/n)
    p={k:v for k,v,_ in model_draws(a,ya,w,b,yb,w,t,SEED)}
    q=p[MODELS[3]]
    for sign in (1,-1):
        v=q[t[:,0]*sign>0].reshape(-1,3)
        assert np.corrcoef(v[:,:2].T)[0,1]*sign>.5
    zero=np.zeros((32,3)); z=np.zeros((32,DRAWS,3))
    assert np.all(energy_scores(zero,z)==0)
    assert marginal_distance(zero,z,np.full(32,1/32),SEED,mc=2048)==(0.,0.)
    assert np.isfinite(energy_scores(yt,q)).all()
    aa=rng.uniform(0,1,(300,2));bb=rng.uniform(0,1,(300,2))
    ok,_,ref=support_gate(aa,bb,np.array([[.5,.5],[100,100]]),
                           np.arange(300)%3,np.arange(300)%3)
    assert ref==300 and not ok[1]
    us=np.array(["u"+str(i//2) for i in range(1600)])
    bl=np.arange(1600)%162
    na=np.arange(1600)%3!=0
    seen=np.zeros(1600,int)
    for _,_,a,b,t in split_masks(na,bl,us):
        seen+=t
        assert na[a].all() and na[b].all()
    assert np.all(seen==1)
    print("PASS: covariance-only conditional distribution, energy identities, support and observer/geography disjointness")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--self-test",action="store_true")
    parser.add_argument("--species",choices=tuple(COUNTS))
    parser.add_argument("--domain",choices=("annual","seasonal"),default="annual")
    args=parser.parse_args()
    if args.self_test: self_test()
    elif args.species: run(args.species,args.domain)
    else: parser.error("--species required unless --self-test")
