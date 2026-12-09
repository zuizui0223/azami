"""Matched regional support and outcome-independent R2 scale calibration.

Calibration uses observer split repeatability of photographic traits and
within-neighborhood climate heterogeneity, never climate-trait associations.
Final regions are disjoint. No new significance-based scale search.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import v143_equalarea_taxonomy as old
from analysis.v5 import v143_single_spatial_support as meta
from analysis.v5 import v143_adaptive_regions as adaptive
from analysis.v4.s1_climate_trait_hypervolume import standardise_cells,MIN_CELLS,MIN_PHOTOS,PHENOTYPE
from analysis.v4 import s1_h3_climate_analogue_alignment as h

RADII=(16,32,64,128)
ANCHOR_SPACING_KM=16.
MIN_CAL_TAXA=10
MIN_CAL_ANCHORS=30
MIN_FINAL_TAXA=25
MIN_OBSERVERS=4
MIN_RECORDS=5
SCOPE_NAMES=("angular1_matched","angular5_matched","adaptive_matched","kernel_selected")
XIDX=[0,1,2,6,7]
YIDX=[3,4,5]
EARTH=adaptive.EARTH

def chord(km):
    return 2*np.sin(km/(2*EARTH))

def weighted_median(a,w):
    a=np.asarray(a,float);w=np.asarray(w,float)
    assert a.ndim==2 and len(a)==len(w) and (w>=0).all() and w.sum()>0
    ans=[]
    for j in range(a.shape[1]):
        ix=np.argsort(a[:,j],kind="stable")
        x=a[ix,j];p=np.cumsum(w[ix])
        ans.append(x[min(np.searchsorted(p,p[-1]/2,side="left"),len(x)-1)])
    return np.array(ans)

def weights(d,users,r):
    # A prolific observer's total mass is its mean distance-kernel weight,
    # not the number of their records. All columns use the same weights.
    _,inv=np.unique(users,return_inverse=True)
    n=np.bincount(inv)
    v=np.maximum(0,1-(d/r)**2)**2 / n[inv]
    return v/v.sum()

def hashbit(value,salt):
    return hashlib.sha256((salt+"|"+str(value)).encode()).digest()[0]&1

def anchor_indices(u):
    # Stable greedily spaced observed coordinates; not a probability sample.
    tree=cKDTree(u)
    blocked=np.zeros(len(u),bool);out=[]
    for i in range(len(u)):
        if blocked[i]:continue
        out.append(i)
        blocked[tree.query_ball_point(u[i],chord(ANCHOR_SPACING_KM))]=True
    return out,tree

def taxon_centers(frame):
    # Dominant original record sector shared across representations.
    return old.sector_lookup(frame)

def write_scope(name,c,labels,sectors,sc,root,private,records):
    out=root/name;out.mkdir(exist_ok=False)
    if c.empty:
        (out/"support_receipt.json").write_text(json.dumps(dict(status="ADAPTIVE_NO_SUPPORT",scope=name))+"\n")
        return
    z=old.scale(c,sc)
    z["section"]=z.accepted_key.map(labels)
    z["sector"]=z.accepted_key.map(sectors)
    assert z[["section","sector"]].notna().all().all()
    z[["accepted_key","latitude","longitude","section","sector",*old.XC,*old.YC]].to_csv(private/(name+".csv"),index=False)
    r=dict(status="ADAPTIVE_SUPPORT_COMPLETE",scope=name,eligible_regions=len(z),
        eligible_taxa=int(z.accepted_key.nunique()),eligible_records=int(records),
        common_scale=True,common_taxon_sectors=True)
    (out/"support_receipt.json").write_text(json.dumps(r,indent=2)+"\n")
    print("BRIDGE_SCOPE",json.dumps(r),flush=True)

def matched(frame,c,use,root,private,labels):
    # Exactly the retained adaptive observation IDs. Fixed grids use these
    # records only, not the previously larger historical cohorts.
    f=frame.loc[use].copy()
    a1=old.cell_table(f,1,"angular")
    a5=old.cell_table(f,5,"angular")
    q=old.qualified(a1)&old.qualified(a5)&old.qualified(c)
    parts=[z.loc[z.accepted_key.isin(q)].copy() for z in (a1,a5,c)]
    sub=f.loc[f.accepted_key.isin(q)]
    assert all(int(z.n_photos.sum())==len(sub) for z in parts)
    sectors=taxon_centers(sub)
    if not q:
        raise ValueError("No matched taxonomy support")
    # For the paired comparison only, freeze the same taxon-equal 1° scales.
    _,sc=standardise_cells(parts[0],old.EXTRA)
    for name,z in zip(SCOPE_NAMES[:3],parts,strict=True):
        write_scope(name,z,labels,sectors,sc,root,private,len(sub))
    return dict(taxa=len(q),records=len(sub),regions=[len(z) for z in parts])

def kernel(frame,labels,root,private):
    # Global candidate-scale reference, taxon-equal raw observation scales.
    # All 242 candidates enter; no climate-trait slopes are used here.
    f=frame.copy()
    m=meta.metadata(f)
    assert m.user_id.notna().all()
    user=m.user_id.astype(str).to_numpy()
    codes=pd.factorize(user,sort=False)[0]
    splits=np.array([hashbit(s,"v143-cal-20261209") for s in pd.unique(user)])
    split2=np.array([hashbit(s,"v143-check-20261209") for s in pd.unique(user)])
    _,sc=standardise_cells(f,old.EXTRA)
    vals=f[old.COLS].to_numpy(float)
    mu=np.array([sc["global_mean"][c] for c in old.COLS])
    sd=np.array([sc["global_sd"][c] for c in old.COLS])
    z=(vals-mu)/sd
    u=adaptive.unit_xyz(f.latitude.to_numpy(float),f.longitude.to_numpy(float))
    metrics={r:{} for r in RADII}
    regionbanks={r:[] for r in RADII}
    coverage=[]
    nanchors=0
    for key,q0 in f.groupby("accepted_key",sort=True).indices.items():
        q=np.asarray(q0,int);p=u[q]
        anchors,tree=anchor_indices(p)
        nanchors+=len(anchors)
        # Use same anchors and compare nested neighborhoods for calibration.
        # Final disjoint selection uses metadata and support, not the score.
        for r in RADII:
            candidates=[]
            for i in anchors:
                ids=np.asarray(tree.query_ball_point(p[i],chord(r)),int)
                ix=q[ids]
                d=2*EARTH*np.arcsin(np.clip(np.linalg.norm(p[ids]-p[i],axis=1)/2,0,1))
                m0=d<r
                ix,d=ix[m0],d[m0]
                if len(ix)<MIN_RECORDS or len(np.unique(codes[ix]))<MIN_OBSERVERS:continue
                w=weights(d,codes[ix],r)
                if not np.isfinite(w).all():continue
                candidates.append((i,ix,w))
                def split_error(fold):
                    g=fold[codes[ix]]
                    if any(len(np.unique(codes[ix[g==v]]))<2 for v in (0,1)):return None
                    a,b=[weighted_median(z[ix[g==v]],weights(d[g==v],codes[ix[g==v]],r)) for v in (0,1)]
                    return float(np.mean((a[YIDX]-b[YIDX])**2))
                e=split_error(splits)
                if e is not None:
                    x=z[ix][:,XIDX]
                    xm=w@x
                    hetero=float(np.sum(w[:,None]*(x-xm)**2)/5)
                    e2=split_error(split2)
                    metrics[r][(key,int(i))]=(e,hetero,e2)
            # Final circles are nonoverlapping: center distance > 2r.
            # Sorted stable anchor order is independent of trait values.
            blocked=set();chosen=[]
            for i,ix,w in candidates:
                if i in blocked:continue
                blocked.update(tree.query_ball_point(p[i],chord(2*r)))
                chosen.append((i,ix,w))
            if len(chosen)>=MIN_CELLS and sum(len(ix) for _,ix,_ in chosen)>=MIN_PHOTOS:
                allids=np.concatenate([ix for _,ix,_ in chosen])
                assert len(allids)==len(np.unique(allids))
                for i,ix,w in chosen:
                    row=dict(zip(old.COLS,weighted_median(vals[ix],w)))
                    k=q[i]
                    row.update(accepted_key=key,latitude=float(f.latitude.iloc[k]),
                        longitude=float(f.longitude.iloc[k]),n_photos=len(ix),
                        observers=len(np.unique(codes[ix])),observer_kish=float(1/np.sum(np.bincount(np.unique(codes[ix],return_inverse=True)[1],weights=w)**2)))
                    regionbanks[r].append(row)
    common=set.intersection(*(set(metrics[r]) for r in RADII))
    common=sorted(common)
    # No outcome-driven fallback to a different anchor cohort.
    common_taxa=len({k for k,_ in common})
    for r in RADII:
        bank=pd.DataFrame(regionbanks[r])
        count=0 if bank.empty else int(bank.accepted_key.nunique())
        d=pd.DataFrame([dict(taxon=k,sq=metrics[r][(k,i)][0],
                    hetero=metrics[r][(k,i)][1],check=metrics[r][(k,i)][2]) for k,i in common])
        if d.empty:
            err=het=check=np.nan
        else:
            a=d.groupby("taxon")[["sq","hetero"]].mean().mean()
            err,het=float(np.sqrt(a.sq)),float(np.sqrt(a.hetero))
            v=d.dropna(subset=["check"])
            check=float(np.sqrt(v.groupby("taxon").check.mean().mean())) if len(v) else np.nan
        coverage.append(dict(radius_km=r,common_calibration_anchors=len(common),
            common_calibration_taxa=common_taxa,split_rmse=err,climate_rms=het,
            secondary_split_rmse=check,secondary_split_anchors=0 if d.empty else int(d.check.notna().sum()),
            score=err+het,eligible_taxa=count,regions=len(bank),
            records=0 if bank.empty else int(bank.n_photos.sum()),
            observer_kish_median=np.nan if bank.empty else float(bank.observer_kish.median())))
    # A fixed equal-weight tradeoff in standardized units, no significance.
    valid=[r for r in coverage if r["eligible_taxa"]>=MIN_FINAL_TAXA and np.isfinite(r["score"])
           and common_taxa>=MIN_CAL_TAXA and len(common)>=MIN_CAL_ANCHORS]
    sel=min(valid,key=lambda x:(x["score"],x["radius_km"]))["radius_km"] if valid else None
    for r in coverage:r["selected"]=r["radius_km"]==sel
    pd.DataFrame(coverage).to_csv(root/"kernel_calibration.csv",index=False)
    if sel is None:
        write_scope("kernel_selected",pd.DataFrame(),labels,{},sc,root,private,0)
    else:
        c=pd.DataFrame(regionbanks[sel])
        # Keep original record-sector definition common to all kernel supports.
        sectors=taxon_centers(f.loc[f.accepted_key.isin(c.accepted_key)])
        write_scope("kernel_selected",c,labels,sectors,sc,root,private,int(c.n_photos.sum()))
    result=dict(selected_radius_km=sel,candidate_anchors=nanchors,common_calibration_anchors=len(common),
        common_calibration_taxa=common_taxa,rule="Minimize equal-taxon observer-split trait RMSE plus within-neighborhood climate RMS, identical calibration anchors; at least 25 eligible taxa, 10 calibration taxa and 30 common anchors. Both in raw equal-taxon SD units. Fixed tradeoff; not uniquely optimal.",secondary_split="Same observations, different deterministic hash; diagnostic, not independent validation.",
        final_support="Disjoint circles; known observers weighted by mean biweight kernel mass. No record duplication; repeated observers across regions remain unmodeled. No sampling or measurement covariance claim.",no_slope_used=True)
    print("KERNEL_SELECTION",json.dumps(result),flush=True)
    return result

def evaluate_bridge(frame,c,use,names,root,private):
    root=Path(root);private=Path(private)
    root.mkdir(exist_ok=False,parents=True)
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    assert (len(c),c.accepted_key.nunique(),int(use.sum()))==(6521,55,147261)
    labels=old.section_labels(names,frame.accepted_key.unique())
    m=matched(frame,c,use,root,private,labels)
    k=kernel(frame,labels,root,private)
    (root/"bridge_receipt.json").write_text(json.dumps(dict(matched=m,kernel=k),indent=2)+"\n")

def selftest():
    assert np.allclose(weighted_median([[1,2],[3,4],[5,6]],[1,3,1]),[3,4])
    w=weights(np.array([0.,0.,0.]),np.array([1,1,2]),16)
    assert np.allclose([w[:2].sum(),w[2]],.5)
    p=adaptive.unit_xyz(np.zeros(4),np.array([0.,.001,.2,.4]))
    i,_=anchor_indices(p);assert i==[0,2,3]
    print("PASS weighted medians, observer balancing, observed-anchor spacing",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args();selftest()
