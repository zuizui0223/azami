"""Recompute frozen direct marginal endpoints from prepared numeric input.
Original statistical tails retained, with only non-identifying input assembly changed.
Source commit 00f0c29b1d8496701ad6168cfa6e130fdaeb0efb; no raw observation, photo, climate or geographic source reads.
"""
from pathlib import Path
import hashlib,json,shutil,platform
import numpy as np
import pandas as pd
import scipy,statsmodels
from statsmodels.stats.multitest import multipletests
from analysis.v5.phenotype_redistribution import weighted_quantile
from analysis.v5.phenotype_within_species_enrichment import sign_patterns,group_sums
PRIVATE=Path("work/v143_part2_marginal_private")
OUT=Path("work/v143_part2_marginal_receipt")
REFERENCE=Path("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
SPECIES=("Cirsium arvense","Cirsium vulgare")
SEED=20261201
B=3999
def width(x,w):
    q=weighted_quantile(x,w,[.1,.9])
    return float(q[1]-q[0]),q
def resample_block_weights(a,b,rng):
    # Joint geographic endpoint bootstrap; one draw for a region shared
    # by both ranges, stratified by endpoint membership. Pair weights are
    # products of endpoint multiplicities (one multiplicity for self-loops).
    ids=np.unique(np.r_[a,b])
    ia=np.searchsorted(ids,a);ib=np.searchsorted(ids,b)
    st=np.isin(ids,a).astype(int)+2*np.isin(ids,b).astype(int)
    counts=np.zeros(len(ids),int)
    for k in np.unique(st):
        j=np.flatnonzero(st==k)
        counts[j]=np.bincount(rng.integers(len(j),size=len(j)),minlength=len(j))
    w=counts[ia]*counts[ib]
    w[ia==ib]=counts[ia[ia==ib]]
    return w

def read(sp,kind,keys):
    with np.load(PRIVATE/(sp.split()[-1]+"_"+kind+".npz"),allow_pickle=False) as f:
        assert set(f.files)==set(keys)
        a={k:f[k] for k in keys}
    assert all(v.dtype.kind in "fiu" and np.isfinite(v).all() for v in a.values())
    return a

def range_width(sp):
    d=read(sp,"range",["gn","gi","v0","w0","p0","v1","w1","p1"])
    expect=457 if sp.endswith("arvense") else 338
    gn,gi=d["gn"],d["gi"]
    assert gn.shape==gi.shape==(expect,)
    data=[(d[f"v{k}"],d[f"w{k}"],d[f"p{k}"]) for k in range(2)]
    for v,w,p in data:
        assert v.ndim==1 and v.shape==w.shape==p.shape and (w>0).all()
        assert p.dtype.kind in "iu" and p.min()==0 and p.max()==expect-1
        np.testing.assert_allclose(np.bincount(p,weights=w,minlength=expect),1,atol=1e-10)
    def calc(pairweights):
        return [width(v,w*pairweights[p]) for v,w,p in data]
    aa,bb=calc(np.ones(expect));base=bb[0]-aa[0]
    if sp.endswith("vulgare"):
        np.testing.assert_allclose(np.r_[aa[1],bb[1]],[13.42,47.92,12.37,51.87],atol=.015,rtol=0)
    rng=np.random.default_rng(SEED)
    draws=[]
    for i in range(B):
        w=resample_block_weights(gn,gi,rng)
        if w.sum()==0:continue
        x,y=calc(w);draws.append(y[0]-x[0])
    assert len(draws)>=.95*B
    q=np.quantile(draws,[.0125,.025,.5,.975,.9875])
    return dict(species=sp,contrast="range_width",pairs=expect,reference_regions=len(np.unique(gn)),
                comparison_regions=len(np.unique(gi)),reference=aa[0],comparison=bb[0],
                reference_q10=aa[1][0],reference_q90=aa[1][1],comparison_q10=bb[1][0],comparison_q90=bb[1][1],
                difference=base,relative_change=bb[0]/aa[0]-1,
                q0125=q[0],q025=q[1],bootstrap_median=q[2],q975=q[3],q9875=q[4],resamples=len(draws),
                method="joint_endpoint_block_bootstrap_percentile_CI")

def novel_low(sp):
    d=read(sp,"novel",["a","b","blocks","native_q20","reference_records","comparison_records"])
    expect=30 if sp.endswith("arvense") else 146
    a,b,blocks=d["a"],d["b"],d["blocks"]
    assert a.shape==b.shape==blocks.shape==(expect,)
    assert ((a>=0)&(a<=1)&(b>=0)&(b<=1)).all()
    delta=b-a
    scores=group_sums(delta[:,None],blocks).ravel()
    null=sign_patterns(blocks)@scores/expect
    obs=float(delta.mean())
    p=float(np.mean(abs(null)>=abs(obs)-1e-12))
    counts=np.array([(blocks==k).sum() for k in np.unique(blocks)])
    rng=np.random.default_rng(SEED)
    mult=rng.multinomial(len(counts),np.full(len(counts),1/len(counts)),size=B)
    z=(mult@scores)/(mult@counts)
    q=np.quantile(z,[.0125,.025,.5,.975,.9875])
    return dict(species=sp,contrast="novel_low_chroma",pairs=expect,
                reference_regions=len(counts),comparison_regions=len(counts),
                reference=float(a.mean()),comparison=float(b.mean()),difference=obs,
                reference_native_q20=float(d['native_q20']),reference_records=int(d['reference_records']),
                comparison_records=int(d['comparison_records']),p=p,permutations=len(null),
                q0125=q[0],q025=q[1],bootstrap_median=q[2],q975=q[3],q9875=q[4],
                resamples=B,method="whole_region_sign_reversal_and_paired_block_bootstrap")

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    rows=[]
    for sp in SPECIES:
        rows.extend([range_width(sp),novel_low(sp)])
    d=pd.DataFrame(rows)
    k=d.contrast.eq("novel_low_chroma")
    d.loc[k,"holm2"]=multipletests(d.loc[k,"p"],method="holm")[1]
    ref=pd.read_csv(REFERENCE)
    assert len(ref)==len(d)==4
    assert set(ref.columns)==set(d.columns)
    keys=["species","contrast"]
    a=ref.sort_values(keys).reset_index(drop=True)
    b=d[ref.columns].sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=1e-8,atol=1e-10)
    for c in ("p","holm2"):
        np.testing.assert_array_equal(a[c].to_numpy(),b[c].to_numpy())
    cols=a.select_dtypes(include=[np.number]).columns
    diff=np.abs(a[cols].to_numpy(float)-b[cols].to_numpy(float))
    b.to_csv(OUT/"direct_marginal_replay.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(
        status="PROCESSED_INPUT_DIRECT_MARGINAL_REPLAY_VERIFIED",
        source_commit="00f0c29b1d8496701ad6168cfa6e130fdaeb0efb",reference_sha256=sha(REFERENCE),
        rows=len(b),max_absolute_difference=float(np.nanmax(diff)),
        exact_p_and_holm=True,bootstrap_draws_per_endpoint=3999,
        private_input_hashes={p.name:sha(p) for p in sorted(PRIVATE.glob("*.npz"))},
        versions={"python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__,"statsmodels":statsmodels.__version__},
        scope="Recomputed matched marginal endpoint statistics from prepared numeric data; does not independently validate match selection or image measurements. No original or processed individual records exported."
    ),indent=2)+"\n")
    for name in ["v143_part2_marginal_prepare.py","v143_part2_marginal_replay.py"]:
        shutil.copyfile(Path("analysis/v5")/name,OUT/name)
    print("All four archived direct marginal endpoint rows verified.")
if __name__=="__main__":main()
