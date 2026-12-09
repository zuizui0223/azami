"""One numerical repair of the frozen R1 unified likelihood.

All data, weights, kernels, terms, bounds, and agreement gates unchanged.
Independent restart paths use objective values only, never ecological slopes.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from analysis.v5 import r1_unified_regional_hierarchy as R
W=R.W;A=R.A
ORIGINAL=W.opt
PATHS=[];CALLS=0
REF=Path("analysis/v5/results/r1_unified_regional_hierarchy/contrasts_log.csv")

def evaluate(fun,r):
    val,grad=fun(r.x);pg=grad.copy()
    pg[(r.x<=A.BOUNDS[0]+1e-6)&(grad>0)]=0
    pg[(r.x>=A.BOUNDS[1]-1e-6)&(grad<0)]=0
    return float(val),float(np.max(abs(pg)))

def solve(fun,start,n,polish):
    return minimize(fun,np.clip(start,*A.BOUNDS),jac=True,method="L-BFGS-B",
        bounds=[A.BOUNDS]*n,options=dict(maxiter=800 if polish else 400,
            ftol=1e-14 if polish else 1e-12,gtol=1e-7 if polish else 1e-6,
            maxls=40,maxcor=30 if polish else 10))

def repair(fun,n):
    global CALLS
    if n!=6:return ORIGINAL(fun,n)
    call=CALLS;CALLS+=1
    roots=[solve(fun,np.full(n,s),n,False) for s in (-3.,-7.)]
    chosen=list(roots);iters=sum(r.nit for r in roots)
    def record(path,label,r):
        value,pg=evaluate(fun,r)
        PATHS.append(dict(call=call,metric=R.METRICS[call],path=path,stage=label,
            objective=value,projected_gradient=pg,optimizer_success=bool(r.success),
            iterations=int(r.nit),logs=json.dumps(r.x.tolist(),separators=(",",":"))))
        print("OPT_PATH",json.dumps(PATHS[-1]),flush=True)
    for j,r in enumerate(roots):record(j,"original",r)
    def gate(rs):
        a=[evaluate(fun,r) for r in rs]
        return bool(all(r.success for r in rs) and abs(a[0][0]-a[1][0])<=.05 and max(v[1] for v in a)<=.05)
    if not gate(chosen):
        for j,r in enumerate(roots):
            # Same deterministic repair rule for each original initialization.
            # All three candidates are attempted, whether or not an earlier
            # candidate reaches the better objective.
            starts=[r.x.copy(),np.maximum(r.x,-4),np.clip(r.x+2,*A.BOUNDS)]
            results=[r]
            for label,start in zip(("polish","release_small_components","increase_all"),starts):
                q=solve(fun,start,n,True);iters+=q.nit;record(j,label,q);results.append(q)
            chosen[j]=min(results,key=lambda q:evaluate(fun,q)[0])
        for j,r in enumerate(chosen):record(j,"selected_by_objective",r)
    best=min(chosen,key=lambda r:evaluate(fun,r)[0])
    a=[evaluate(fun,r) for r in chosen]
    return best.x,dict(gate=gate(chosen),gap=abs(a[0][0]-a[1][0]),
        projected_gradient=max(v[1] for v in a),
        boundary=bool(np.any((best.x<=A.BOUNDS[0]+1e-5)|(best.x>=A.BOUNDS[1]-1e-5))),
        iterations=int(iters))

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:
        R.selftest()
        return
    W.opt=repair
    R.run(a.source,a.receipt,a.out)
    rec=json.loads((a.out/"receipt.json").read_text())
    assert rec["status"]=="R1_UNIFIED_HIERARCHY_COMPLETE" and rec["design"]["gate"]
    assert CALLS==2
    old=pd.read_csv(REF);new=pd.read_csv(a.out/"contrasts.csv")
    key=["metric","term"];q=old.merge(new,on=key,suffixes=("_original","_repair"),validate="one_to_one")
    assert len(q)==6
    hdr=q[q.metric=="trait_hdr_jaccard"]
    assert hdr.gate_original.all() and hdr.gate_repair.all()
    for k in ("beta","block_lo","block_hi"):
        np.testing.assert_allclose(hdr[k+"_original"],hdr[k+"_repair"],atol=2e-6,rtol=0)
    tab=pd.DataFrame(PATHS)
    tab.to_csv(a.out/"optimizer_paths.csv",index=False)
    print("OPTIMIZER_PATHS_BEGIN\n"+tab.drop(columns="logs").to_csv(index=False)+"OPTIMIZER_PATHS_END",flush=True)
    rec.update(repair="same objective, same original two starts; deterministic independent restart paths only on failure",
        hdr_replay=True,density_gate=bool(new.loc[new.metric=="trait_density_overlap","gate"].all()))
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("REPAIR_RECEIPT",json.dumps(rec),flush=True)

if __name__=="__main__":main()
