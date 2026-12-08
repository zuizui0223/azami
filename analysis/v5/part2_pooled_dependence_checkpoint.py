"""Aggregate-only diagnostic for certified Part II artifact 16128169940.

Usage: python analysis/v5/part2_pooled_dependence_checkpoint.py INPUT.zip OUTPUT.csv
No source records, refits, geographic aggregation, or uncertainty inference.
TV is not additive. Pooled covariance/association includes location mixing.
"""
import argparse,hashlib,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

DIGEST="c75a9dee3e4346fb24ae502ae39807ea8a021f9440ed25b5e986e5e5a9833ca8"
KEYS=["species","section","definition","scope","model","weight"]
CODES=np.indices((3,3,3)).reshape(3,-1).T-1
PAIRS=((0,1),(0,2),(1,2))
NAMES=("angle_chroma","angle_outline","chroma_outline")
def marg(p):
    a=p.reshape(3,3,3)
    return [a.sum(axis=(1,2)),a.sum(axis=(0,2)),a.sum(axis=(0,1))]
def independent(p):
    a,b,c=marg(p)
    return (a[:,None,None]*b[None,:,None]*c[None,None,:]).ravel()
def tv(a,b):
    return float(abs(a-b).sum()/2)
def covariance(p):
    m=p@CODES
    return np.array([p@(CODES[:,i]*CODES[:,j])-m[i]*m[j] for i,j in PAIRS])
def rake(a,b):
    q=a.reshape(3,3,3).copy();m=marg(b)
    for _ in range(10000):
        q*=(m[0]/q.sum(axis=(1,2)))[:,None,None]
        q*=(m[1]/q.sum(axis=(0,2)))[None,:,None]
        q*=(m[2]/q.sum(axis=(0,1)))[None,None,:]
        if max(abs(x-y).max() for x,y in zip(marg(q.ravel()),m))<1e-11:return q.ravel()
    raise RuntimeError("IPF did not converge")
def main():
    ap=argparse.ArgumentParser();ap.add_argument("source",type=Path);ap.add_argument("output",type=Path);args=ap.parse_args()
    assert hashlib.sha256(args.source.read_bytes()).hexdigest()==DIGEST
    with zipfile.ZipFile(args.source) as z:
        assert z.testzip() is None
        f=pd.read_csv(z.open("frequencies.csv"))
        d=pd.read_csv(z.open("fit_diagnostics.csv"))
    assert len(d)==12 and d.converged.all() and d.objective_gap_upper_per_record.max()<=1e-4
    f=f[(f.space=="trait3")&(f.endpoint=="joint")]
    rows=[]
    for key,z in f.groupby(KEYS):
        z=z.sort_values("bin_index")
        np.testing.assert_array_equal(z.bin_index,np.arange(27))
        a,b=z.reference_probability.to_numpy(),z.comparison_probability.to_numpy()
        np.testing.assert_allclose([a.sum(),b.sum()],1.)
        np.testing.assert_allclose(z.estimate,b-a,atol=1e-12)
        assert min(a.min(),b.min())>=0
        aa,bb=independent(a),independent(b)
        r=dict(zip(KEYS,key))
        r.update(joint_tv=tv(a,b),independent_tv=tv(aa,bb),joint_minus_independent=tv(a,b)-tv(aa,bb),
                 dependence_ref=tv(a,aa),dependence_comp=tv(b,bb),min_ref=a.min(),min_comp=b.min())
        for name,x,y in zip(NAMES,covariance(a),covariance(b)):
            r.update({name+"_ref":x,name+"_comp":y,name+"_delta":y-x})
        if min(a.min(),b.min())>0:
            q=rake(a,b)
            np.testing.assert_allclose(b-a,(q-a)+(b-q),atol=1e-12)
            r.update(marginal_only_tv=tv(a,q),association_remainder_tv=tv(q,b))
        else:r.update(marginal_only_tv=np.nan,association_remainder_tv=np.nan)
        rows.append(r)
    out=pd.DataFrame(rows)
    assert len(out)==78
    out.to_csv(args.output,index=False)
    print("PASS exact ZIP digest, CRC, 12 numerical certificates, 78 pooled contrasts, joint/marginal identities")
if __name__=="__main__":main()
