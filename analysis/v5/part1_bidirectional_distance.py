"""Direction-neutral native Part I: distance gradients and geographic analogues.

Run on the exact verified decoded S1 source only. All exports are aggregates.
No phylogenetic convergence, historical change, or causal effect is inferred.
"""
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

EXTRA = ("chelsa_bio04", "chelsa_bio15")
ENDPOINTS = ("joint", "angle", "chroma", "outline")
EFFECTS = ("climate_distance", "geographic_distance", "analogue_minus_control")
DRAWS = 24
RAREFY = 8
BOOT = 1999
SEED = 20261205
ANALOGUE_RMS = .9 / np.sqrt(3)
GEO_TOL = np.log(1.25)
MIN_GROUPS = 20
MIN_TAXA = 15


def great_circle(a, b):
    """Broadcast lat/lon in degrees; great-circle kilometres."""
    a, b = np.radians(a), np.radians(b)
    delta = b - a
    h = np.sin(delta[..., 0]/2)**2 + np.cos(a[..., 0])*np.cos(b[..., 0])*np.sin(delta[..., 1]/2)**2
    return 6371.0088 * 2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def group_distances(x, y, geo, i, j, within):
    if within:
        u, v = np.triu_indices(RAREFY, 1)
    else:
        u, v = np.indices((RAREFY, RAREFY)).reshape(2, -1)
    dx = np.linalg.norm(x[i, u] - x[j, v], axis=1) / np.sqrt(x.shape[-1])
    dy = np.abs(y[i, u] - y[j, v])
    km = great_circle(geo[i, u], geo[j, v])
    gx = np.log1p(km/100)
    return np.column_stack([dx, gx]), np.column_stack([np.linalg.norm(dy, axis=1), dy])


def moments(x, y):
    """Group-centered moments: one vote per group, not per cell dyad."""
    xc, yc = x-x.mean(axis=0), y-y.mean(axis=0)
    return xc.T@xc/len(x), xc.T@yc/len(x), np.mean(yc**2, axis=0)


def analogue_contrast(x, y, tol=GEO_TOL):
    """Compare climate analogues with nearest geographic-distance controls.

    Fixed log(1+km/100) caliper, matching independent of traits.
    Reused controls are permitted; ties average, then one mean per group.
    Negative = smaller trait distance in similar climates; positive = larger.
    """
    near = np.flatnonzero(x[:, 0] <= ANALOGUE_RMS)
    far = np.flatnonzero(x[:, 0] > ANALOGUE_RMS)
    if len(near) == 0 or len(far) == 0:
        return None
    gap = np.abs(x[near, 1, None] - x[far, 1])
    best = gap.min(axis=1)
    valid = best <= tol
    if not valid.any():
        return None
    tied = np.isclose(gap[valid], best[valid, None], rtol=0, atol=1e-12)
    ref = (tied @ y[far]) / tied.sum(axis=1, keepdims=True)
    return (y[near[valid]]-ref).mean(axis=0), int(valid.sum())


def solve(xx, xy, yy, weights):
    """Pooled within-group standardized slopes. Degenerate fits are missing."""
    weights = np.asarray(weights, float)
    if weights.sum() <= 0:
        return np.full((2, 4), np.nan)
    weights /= weights.sum()
    a = np.einsum("g,gij->ij", weights, xx)
    b = np.einsum("g,gij->ij", weights, xy)
    v = np.einsum("g,gj->j", weights, yy)
    if np.linalg.matrix_rank(a) < 2 or np.linalg.cond(a) > 1e8:
        return np.full((2, 4), np.nan)
    coef = np.linalg.solve(a, b) * np.sqrt(np.diag(a))[:, None]
    return np.divide(coef, np.sqrt(v)[None, :], out=np.full_like(coef, np.nan), where=v[None, :] > 1e-12)


def groups_for(sector, within):
    if within:
        ids = np.arange(len(sector))
        return ids, ids
    return np.where(np.triu(sector[:, None] != sector[None, :], 1))


def taxon_weights(sector, nboot, rng):
    """Same taxon multiplicity in every draw and every incident dyad.
    Resample within dominant geographic sectors to preserve composition.
    """
    result = np.zeros((nboot, len(sector)), int)
    for s in np.unique(sector):
        idx = np.flatnonzero(sector == s)
        result[:, idx] = rng.multinomial(len(idx), np.full(len(idx), 1/len(idx)), size=nboot)
    return np.vstack([np.ones(len(sector), int), result])


def support(i, j, mask, min_groups=MIN_GROUPS, min_taxa=MIN_TAXA):
    return mask.sum() >= min_groups and np.unique(np.r_[i[mask], j[mask]]).size >= min_taxa


def assemble(taxa, within, draws=DRAWS, seed=20261109):
    """Average rarefactions before inferential resampling; stable group IDs."""
    sector = np.array([t["sector"] for t in taxa])
    i, j = groups_for(sector, within)
    n = len(i)
    xx = np.zeros((n, 2, 2))
    xy = np.zeros((n, 2, 4))
    yy = np.zeros((n, 4))
    ac = np.zeros((n, 4))
    ac_tight = np.zeros((n, 4))
    nc = np.zeros(n, int)
    nc_tight = np.zeros(n, int)
    matched_cells = np.zeros(n, int)
    rng = np.random.default_rng(seed)
    for _ in range(draws):
        ids = [rng.choice(len(t["x"]), RAREFY, replace=False) for t in taxa]
        x, y, geo = (np.stack([t[k][p] for t,p in zip(taxa, ids)]) for k in ("x", "y", "geo"))
        for g, (a,b) in enumerate(zip(i, j)):
            d, f = group_distances(x, y, geo, a, b, within)
            u, v, w = moments(d, f)
            xx[g] += u
            xy[g] += v
            yy[g] += w
            m = analogue_contrast(d, f)
            if m is not None:
                ac[g] += m[0]
                nc[g] += 1
                matched_cells[g] += m[1]
            tight = analogue_contrast(d, f, np.log(1.10))
            if tight is not None:
                ac_tight[g] += tight[0]
                nc_tight[g] += 1
    ac = np.divide(ac, nc[:, None], out=np.full_like(ac, np.nan), where=nc[:, None]>0)
    ac_tight = np.divide(ac_tight, nc_tight[:, None], out=np.full_like(ac_tight, np.nan), where=nc_tight[:, None]>0)
    # Analogue groups need recurring support on at least half the draws.
    return dict(i=i,j=j,sector=sector,xx=xx/draws,xy=xy/draws,yy=yy/draws,
                ac=ac,ac_tight=ac_tight,ok=nc >= (draws+1)//2,
                ok_tight=nc_tight >= (draws+1)//2,nc=nc,matched_cells=matched_cells)


def estimates(a, weights, omit=None, tight=False, resample=False):
    i, j = a["i"], a["j"]
    w = np.asarray(weights[i] if np.array_equal(i,j) else weights[i]*weights[j], float)
    if omit is not None:
        w[(a["sector"][i]==omit)|(a["sector"][j]==omit)] = 0
    # The observed support gate must not truncate ordinary bootstrap draws.
    # Bootstrap replicates need only numerical identifiability and 3 taxa/groups.
    gate = (3,3) if resample else (MIN_GROUPS,MIN_TAXA)
    slopes = solve(a["xx"],a["xy"],a["yy"],w.copy()) if support(i,j,w>0,*gate) else np.full((2,4),np.nan)
    mask = a["ok_tight" if tight else "ok"] & (w>0)
    ac = np.average(a["ac_tight" if tight else "ac"][mask],axis=0,weights=w[mask]) if support(i,j,mask,*gate) else np.full(4,np.nan)
    return np.vstack([slopes,ac])


def summarize(a, resolution, within, nboot=BOOT):
    weights = taxon_weights(a["sector"],nboot,np.random.default_rng(SEED))
    point = estimates(a,weights[0])
    boot = np.stack([estimates(a,w,resample=True) for w in weights[1:]])
    leave = np.stack([estimates(a,weights[0],omit=s) for s in np.unique(a["sector"])])
    tight = estimates(a,weights[0],tight=True)
    rows = []
    for e,effect in enumerate(EFFECTS):
        for k,endpoint in enumerate(ENDPOINTS):
            b = point[e,k]
            v = boot[:,e,k]
            v = v[np.isfinite(v)]
            l = leave[:,e,k]
            l = l[np.isfinite(l)]
            valid = np.isfinite(b) and len(v) >= .9*nboot
            ci = np.quantile(v,[.025,.975]) if valid else [np.nan,np.nan]
            # Centered node-bootstrap tail, approximate; not exact permutation.
            p = (1+np.count_nonzero(np.abs(v-b)>=abs(b)))/(len(v)+1) if valid else np.nan
            mask = a["ok"] if e==2 else np.ones(len(a["i"]),bool)
            rows.append(dict(degrees=resolution,level="within_taxon" if within else "cross_sector_taxon_pair",
                effect=effect,endpoint=endpoint,estimate=b,lo=ci[0],hi=ci[1],bootstrap_p=p,
                bootstrap_valid=len(v),groups=int(mask.sum()),
                taxa=int(np.unique(np.r_[a["i"][mask],a["j"][mask]]).size),
                sector_omissions_valid=len(l),sector_omission_min=l.min() if len(l) else np.nan,
                sector_omission_max=l.max() if len(l) else np.nan,
                tight_geo_analogue=tight[e,k] if e==2 else np.nan,
                tight_geo_groups=int(a["ok_tight"].sum()) if e==2 else np.nan,
                mean_matched_cells_per_supported_draw=float(a["matched_cells"][mask].sum()/a["nc"][mask].sum()) if e==2 and mask.any() else np.nan))
    return rows


def main():
    from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
    from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector
    p = argparse.ArgumentParser()
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    d, provenance = load_source(args.source,args.receipt,EXTRA)
    if len(d)!=157822:
        raise ValueError("V5_MATCHED_FIVE_AXIS_COHORT_DRIFT")
    rows,counts = [],[]
    for deg,expected in ((1,(63,7117)),(5,(31,814))):
        cells,_ = geo_aggregate(d,deg,EXTRA)
        z,_ = standardise_cells(cells,EXTRA)
        taxa = []
        for _,t in z.groupby("accepted_key",sort=True):
            if len(t)<RAREFY:
                continue
            sec=geographic_sector(t.longitude.to_numpy(float))
            taxa.append(dict(sector=np.bincount(sec,minlength=3).argmax(),
                x=t[["_z0","_z1","_z2","_z6","_z7"]].to_numpy(float),
                y=t[["_z3","_z4","_z5"]].to_numpy(float),
                geo=t[["latitude","longitude"]].to_numpy(float)))
        if (len(taxa),len(z))!=expected:
            raise ValueError("V5_MATCHED_FIVE_AXIS_CELL_COHORT_DRIFT")
        counts.append(dict(degrees=deg,taxa=len(taxa),cells=len(z)))
        for within in (True,False):
            a=assemble(taxa,within)
            rows.extend(summarize(a,deg,within))
    result=pd.DataFrame(rows)
    result["holm_p"]=np.nan
    # Count unsupported planned tests as p=1 in each frozen family.
    for joint in (True,False):
        m=result.endpoint.eq("joint")==joint
        p=result.loc[m,"bootstrap_p"]
        result.loc[m,"holm_p"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
    args.out.mkdir(parents=True,exist_ok=True)
    result.to_csv(args.out/"part1_bidirectional_distance.csv",index=False)
    (args.out/"part1_bidirectional_distance_receipt.json").write_text(json.dumps(dict(
        status="exploratory_post_result_two_sided",source=provenance,coverage=counts,
        draws=DRAWS,bootstrap=BOOT,rarefy=RAREFY,climate_axes=5,
        climate_analogue_rms=float(ANALOGUE_RMS),geo_log_caliper=float(GEO_TOL),
        primary_family=12,component_family=36,causal_or_evolutionary_inference=False,
        bootstrap_conditional_on_taxa_and_observed_cells=True,
        residual_spatial_dependence_not_eliminated=True,
        no_individual_or_taxon_identifiers=True),indent=2)+"\n")
    print(result.to_string(index=False))


if __name__=="__main__":
    main()
