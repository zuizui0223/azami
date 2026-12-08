"""Audit and pool the five grid-free taxonomic holdout artifacts.

Run on downloaded aggregate-only fold directories. Never refit a model.
No complete-fold claim if any receipt, coverage, score or fit is missing.
"""
import argparse
import csv
import json
import math
from pathlib import Path

FOLDS=set(range(5))
EXPECTED={
    "angle": dict(taxa=244,records=170066,pairs=207,mapped=100),
    "chroma": dict(taxa=244,records=186439,pairs=209,mapped=100),
    "outline": dict(taxa=243,records=176048,pairs=209,mapped=100),
}
SPECS=("nonspatial","vecchia15")
MODELS=("null","among_only","within_only","both")
METRICS=("taxon_mean","within_taxon","record_prediction")
COMPARISONS=(("among_only","null","taxon_mean"),
             ("both","within_only","taxon_mean"),
             ("both","among_only","within_taxon"),
             ("both","null","record_prediction"))
FLAGS=("known_sections_held_out_whole","training_only_covariance",
       "conditional_reduced_gls","all_records","no_geographic_cells","no_raw_exports")

def need(ok,msg):
    if not ok:raise ValueError(msg)

def csvrows(path):
    with path.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f))

def unique(rows,cols):
    out={}
    for r in rows:
        k=tuple(r[c] for c in cols)
        need(k not in out,"duplicate aggregate key: "+str(k))
        out[k]=r
    return out

def audit(root):
    receipts=sorted(root.rglob("receipt.json"))
    need(len(receipts)==5,"expected exactly 5 fold receipts")
    seen=set();source=None;mapping=None;coverage=[];scores=[];diag=[]
    for p in receipts:
        r=json.loads(p.read_text())
        need(r["status"]=="grid_free_taxonomic_holdout_fold","unexpected receipt type")
        f=r["fold"];need(f in FOLDS and f not in seen,"invalid/duplicate fold")
        seen.add(f);need(r["folds"]==5 and all(r[k] is True for k in FLAGS),"receipt flags")
        if source is None:source=r["source"];mapping=r["map_sha256"]
        need(r["source"]==source and r["map_sha256"]==mapping,"source/map mismatch")
        for name,dst in (("coverage",coverage),("scores",scores),("diagnostics",diag)):
            rows=csvrows(p.parent/(name+".csv"))
            need(all(int(x["fold"])==f for x in rows),"artifact fold mismatch")
            dst.extend(rows)
    need(seen==FOLDS,"missing fold")
    C=unique(coverage,("trait","fold"));D=unique(diag,("trait","fold","spec"))
    S=unique(scores,("trait","fold","spec","model","metric"))
    expected_c={(t,str(f)) for t in EXPECTED for f in FOLDS}
    expected_d={(t,str(f),s) for t in EXPECTED for f in FOLDS for s in SPECS}
    need(set(C)==expected_c and set(D)==expected_d,"missing/unexpected coverage or diagnostics")
    for t,e in EXPECTED.items():
        q=[C[t,str(f)] for f in sorted(FOLDS)]
        for row in q:
            need(int(row["train_taxa"])+int(row["test_taxa"])==e["taxa"],"taxon coverage")
            need(int(row["train_records"])+int(row["test_records"])==e["records"],"record coverage")
            need(int(row["train_known_sections"])+int(row["test_known_sections"])==10,"section split")
        for col,n in (("test_taxa",e["taxa"]),("test_records",e["records"]),
                      ("test_pair_taxa",e["pairs"]),("test_mapped_taxa",e["mapped"]),
                      ("test_known_sections",10)):
            need(sum(int(x[col]) for x in q)==n,"pooled "+col)
    expected_s=set()
    for (t,f,s),d in D.items():
        if d["status"]!="estimated":continue
        need(d["converged"]=="True","estimated model not converged")
        c=C[t,f]
        den={"taxon_mean":int(c["test_taxa"]),"within_taxon":int(c["test_pair_taxa"]),
             "record_prediction":int(c["test_records"])}
        for m in MODELS:
            for metric,n in den.items():
                k=(t,f,s,m,metric);expected_s.add(k)
                # A zero-denominator metric has no rows in the original scorer.
                if n==0:expected_s.remove(k);continue
                need(k in S,"missing estimated score: "+str(k))
                z=S[k];ss=float(z["sum_loss"]);mse=float(z["mse"])
                need(int(z["denominator"])==n and math.isfinite(ss) and ss>=0,"invalid score denominator/loss")
                need(math.isclose(mse,ss/n,rel_tol=2e-8,abs_tol=1e-10),"MSE identity")
    need(set(S)==expected_s,"unexpected score for unavailable fit")
    fold=[];pooled=[]
    for t,e in EXPECTED.items():
        for s in SPECS:
            for model,ref,metric in COMPARISONS:
                rows=[]
                for f in sorted(FOLDS):
                    k=(t,str(f),s)
                    if D[k]["status"]!="estimated":continue
                    a=S.get((*k,model,metric));b=S.get((*k,ref,metric))
                    if a is None or b is None:continue
                    n=int(a["denominator"])
                    need(n==int(b["denominator"]),"mismatched comparison support")
                    a0=float(a["sum_loss"]);b0=float(b["sum_loss"])
                    r=dict(trait=t,spec=s,model=model,reference=ref,metric=metric,fold=f,denominator=n,
                        model_loss=a0,reference_loss=b0,model_mse=a0/n,reference_mse=b0/n,
                        improvement_mse=(b0-a0)/n,relative_improvement=(b0-a0)/b0 if b0>0 else None)
                    fold.append(r);rows.append(r)
                n=sum(r["denominator"] for r in rows);a=sum(r["model_loss"] for r in rows);b=sum(r["reference_loss"] for r in rows)
                target={"taxon_mean":e["taxa"],"within_taxon":e["pairs"],"record_prediction":e["records"]}[metric]
                # Missing model fits are never silently converted to complete CV.
                complete=len(rows)==5 and n==target
                pooled.append(dict(trait=t,spec=s,model=model,reference=ref,metric=metric,
                    status="complete" if complete else "incomplete",folds=len(rows),denominator=n,expected_denominator=target,
                    positive_folds=sum(r["improvement_mse"]>0 for r in rows),
                    model_mse=a/n if complete else None,reference_mse=b/n if complete else None,
                    improvement_mse=(b-a)/n if complete else None,relative_improvement=(b-a)/b if complete and b>0 else None,
                    min_fold_improvement=min((r["improvement_mse"] for r in rows),default=None),
                    max_fold_improvement=max((r["improvement_mse"] for r in rows),default=None)))
    return dict(coverage=coverage,diagnostics=diag,fold_comparisons=fold,pooled_comparisons=pooled)

def write(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();result=audit(a.root);a.out.mkdir(parents=True,exist_ok=True)
    for k,rows in result.items():
        write(a.out/(k+".csv"),rows)
        if k=="pooled_comparisons":
            print("POOLED_COMPARISONS_BEGIN")
            print((a.out/(k+".csv")).read_text(),end="")
            print("POOLED_COMPARISONS_END")
    print("PASS five-fold receipt, coverage and loss audit")
if __name__=="__main__":main()
