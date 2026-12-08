"""Verify all archived V14.3 R3 bootstrap distributions; no new model fitting."""
import argparse,hashlib,json,math,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

ARCHIVES={
15473340966:("ab8ce40dcebed09b68045602cfe88653ef33de82dd5a2f03984a9872b0ddb824","Cirsium arvense","trait",(1366,30,24,9,0),30000,6000),
15473695626:("3f251a8ef54a77db12b76807145281cd7aa904b6ad64e68c5eb22e9e8bfc82fc","Cirsium vulgare","trait",(1113,190,13,21,1),30000,6000),
15473466510:("4d9a300ede4e18f83f339371b0ed68f99b6f43d138d20e485f4a478af53f1556","Cirsium arvense","climate_raw",(1366,860,24,17,1),30000,6000),
15482492803:("6e5915460d123df00fe906439242e507fe4e4de4973955db99e6218ae394251a","Cirsium vulgare","climate_raw",(1113,1139,13,34,1),100000,12000)}
QCOLS=["q0125","q025","median","q975","q9875"]
def audit(root,out,reference):
    rows=[];receipts=[]
    for ident,(digest,sp,space,counts,target,cap) in ARCHIVES.items():
        p=root/f"azami_v143_r3_{ident}.zip"
        assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
        expected={"bootstrap.csv","intervals.csv","original.csv","numerical_replay.csv","session_info.txt"}
        if space=="trait":expected.add("native_benchmark.csv")
        with zipfile.ZipFile(p) as z:
            assert z.testzip() is None and len(z.namelist())==len(expected) and set(z.namelist())==expected
            def read(n):
                with z.open(n) as f:return pd.read_csv(f)
            b,i,o,r=map(read,["bootstrap.csv","intervals.csv","original.csv","numerical_replay.csv"])
            assert len(b)==199 and set(b.draw)==set(range(1,200)) and (b.status=="ok").all()
            assert len(o)==1 and o.species.iloc[0]==sp and o.space.iloc[0]==space
            assert tuple(o.iloc[0][["native_n","comparison_n","native_blocks","comparison_blocks","shared_blocks"]])==counts
            assert len(r)==5 and set(r.draw)==set(range(1,6))
            metrics=["volume_ratio","shared_fraction","jaccard"] if space=="trait" else ["volume_ratio"]
            assert len(i)==len(metrics) and set(i.metric)==set(metrics)
            assert (i.species==sp).all() and (i.space==space).all()
            assert (i.successful==199).all() and (i.attempted==199).all() and (i.target==target).all() and (i.set_cap==cap).all()
            ratio=r.volume_ratio.to_numpy(float)/o.volume_ratio.iloc[0]
            assert (ratio>0).all() and np.isfinite(ratio).all()
            mean=float(np.log(ratio).mean());mx=float(np.abs(np.log(ratio)).max())
            assert abs(mean)<=math.log(1.08)+1e-12 and mx<=math.log(1.15)+1e-12
            dev=None
            if space=="trait":
                assert (b.shared_fraction.between(0,1)&b.jaccard.between(0,1)).all()
                q=read("native_benchmark.csv")
                assert len(q)==32 and set(q.draw)==set(range(1,33))
                np.testing.assert_allclose(q.novel_shared-q.native_heldout_shared,q.difference,atol=1e-10,rtol=0)
                dev=float(np.abs(r.shared_fraction-o.shared_fraction.iloc[0]).max())
            err=0.
            for metric in metrics:
                v=b[metric].to_numpy(float);ref=i.loc[i.metric==metric].iloc[0]
                assert np.isfinite(v).all() and (v>=0).all()
                est=float(o[metric].iloc[0]);q=np.quantile(v,[.0125,.025,.5,.975,.9875],method="linear")
                np.testing.assert_allclose(est,ref.estimate,atol=1e-12,rtol=0)
                np.testing.assert_allclose(q,ref[QCOLS].to_numpy(float),atol=1e-12,rtol=0)
                err=max(err,float(np.abs(q-ref[QCOLS].to_numpy(float)).max()))
                decision="descriptive"
                if metric=="shared_fraction":decision="majority_shared" if q[0]>.5 else "not_established"
                if space=="climate_raw":decision="expansion" if q[0]>1 else "contraction" if q[-1]<1 else "uncertain"
                rows.append(dict(artifact_id=ident,species=sp,space=space,metric=metric,estimate=est,**dict(zip(QCOLS,q)),successful=199,attempted=199,target=target,set_cap=cap,decision=decision))
            receipts.append(dict(artifact_id=ident,sha256=digest,draws=199,intervals=len(metrics),max_quantile_error=err,numerical_replay_geometric_mean_ratio=math.exp(mean),max_absolute_log_ratio=mx,max_overlap_deviation=dev))
    d=pd.DataFrame(rows);assert len(d)==8 and sum(x["draws"] for x in receipts)==796
    if reference is not None:
        r=pd.concat([pd.read_csv(reference/p) for p in ("part2_direct_trait_hypervolume_intervals_20261201.csv","part2_direct_arvense_climate_interval_20261201.csv","part2_direct_vulgare_climate_interval_20261201.csv")],ignore_index=True)
        key=["species","space","metric"];cols=key+["estimate","successful","attempted"]+QCOLS+["target","set_cap"]
        pd.testing.assert_frame_equal(d[cols].sort_values(key).reset_index(drop=True),r[cols].sort_values(key).reset_index(drop=True),check_dtype=False,rtol=0,atol=1e-12)
    assert (d.loc[d.metric=="shared_fraction","decision"]=="majority_shared").all()
    assert d.loc[(d.space=="climate_raw")&(d.species=="Cirsium arvense"),"decision"].item()=="uncertain"
    assert d.loc[(d.space=="climate_raw")&(d.species=="Cirsium vulgare"),"decision"].item()=="expansion"
    out.mkdir(parents=True,exist_ok=True);d.to_csv(out/"r3_recomputed_intervals.csv",index=False)
    receipt=dict(status="ARCHIVED_BOOTSTRAP_DISTRIBUTIONS_VERIFIED",draws=796,archives=4,interval_rows=8,reference_tables_checked=reference is not None,checks=receipts,new_hypervolume_refit=False,scope="Archived bootstrap quantiles only, not new hypervolume refits or independent evidence.")
    (out/"r3_audit_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--input",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--reference",type=Path)
    a=p.parse_args();audit(a.input,a.out,a.reference)
