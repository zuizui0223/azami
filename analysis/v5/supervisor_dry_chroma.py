"""Fixed exploratory direct association between dry-season rainfall and chroma.
Reuse the frozen Part II pairs; adjust the original five climate differences.
Two separate dry axes x two endpoints x two species x two definitions = 16
tests. No rematching, variable selection or new climate novelty labels.
"""
import json
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from statsmodels.stats.multitest import multipletests
from analysis.v5 import supervisor_dry_season_chelsa as dry
from analysis.v5 import phenotype_water_interaction as w
OUT=w.ROOT/"supervisor_dry_chroma"
HASH={"chelsa_bio14":"629142630d3a46c89f22048eaef13cd7b5789217f8396d31699c0650fccdd428",
"chelsa_bio17":"ab7367951c2a4b69e9eb0711a23d897e311f5f6b87219abb4d45900ed5cbcf38"}
RESULTS=[]
original_attach=dry.attach_precipitation
original_compare=dry.compare
def attach_verified(frame):
    d=original_attach(frame)
    receipt=json.loads((dry.OUT/"new_source_receipt.json").read_text())
    for name,h in HASH.items():
        assert receipt[name]["sha256"]==h and receipt[name]["n_missing"]==0
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    return d
def estimate(x,y,g):
    n,p=x.shape;groups=np.unique(g)
    if n<25 or len(groups)<8 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.linalg.matrix_rank(x)<p or np.linalg.cond(x)>1e6:
        return dict(status="insufficient_support",p_score=1.,p_t=1.)
    b=np.linalg.lstsq(x,y,rcond=None)[0];r=y-x@b
    bread=np.linalg.inv(x.T@x)
    scores=np.stack([x[g==a].T@r[g==a] for a in groups])
    cov=bread@(scores.T@scores)@bread*len(groups)/(len(groups)-1)*(n-1)/(n-p)
    se=float(np.sqrt(max(cov[-1,-1],0)))
    if not np.isfinite(se) or se<=1e-12:
        return dict(status="degenerate_se",p_score=1.,p_t=1.)
    pv,patterns,npos=w.score_sign_test(x,y,g,np.eye(p)[-1])
    crit=student_t.ppf(.975,len(groups)-1)
    res=x[:,-1]-x[:,:-1]@np.linalg.lstsq(x[:,:-1],x[:,-1],rcond=None)[0]
    return dict(status="estimated",beta=b[-1],se=se,lo=b[-1]-crit*se,hi=b[-1]+crit*se,
        p_t=float(2*student_t.sf(abs(b[-1]/se),len(groups)-1)),p_score=pv,
        vif=float(np.var(x[:,-1])/np.var(res)),score_patterns=patterns,positive_score_blocks=npos)
def compare(sp,definition,n,c,pairs,fn,fi,rows,gate):
    original_compare(sp,definition,n,c,pairs,fn,fi,rows,gate)
    old=gate[(sp,definition)]
    left=np.concatenate([l for l,r in pairs]);right=np.concatenate([r for l,r in pairs])
    g=old["blocks"]
    v,ix,_=w.joint_records(fi,c,w.COLS,False)
    k=w.NAMES.index("chroma");count=np.bincount(ix,minlength=len(c))
    mean=np.divide(np.bincount(ix,weights=v[:,k],minlength=len(c)),count,out=np.full(len(c),np.nan),where=count>0)
    ys={"mean_chroma":mean[right]-mean[left],"existing_low20_pp":100*(old["tail_right"][:,1]-old["tail_left"][:,1])}
    scale=old["native_climate"].std(0);assert np.all(scale>0)
    z=(old["right"]-old["left"])/scale
    cv,_=dry.cell_values(fi,c)
    for j,axis in enumerate(dry.FIELDS,2):
        dd=cv[right,j]-cv[left,j]
        assert np.isfinite(dd).all()
        x=np.column_stack((np.ones(len(g)),z,dd/10))
        for outcome,y in ys.items():
            res=estimate(x,y,g)
            RESULTS.append(dict(species=sp,definition=definition,axis=axis,outcome=outcome,pairs=len(g),regions=len(np.unique(g)),rain_step=10,**res))
def main():
    dry.OUT=OUT/"profiles"
    dry.attach_precipitation=attach_verified
    dry.compare=compare
    dry.main()
    frame=pd.DataFrame(RESULTS)
    assert len(frame)==16 and not frame.duplicated(["species","definition","axis","outcome"]).any()
    for p in ("p_score","p_t"):
        frame["holm16_"+p]=multipletests(frame[p],method="holm")[1]
    frame.to_csv(OUT/"dry_chroma_tests.csv",index=False)
    (OUT/"design.json").write_text(json.dumps(dict(tests=16,outcomes=["mean C* difference","existing native lowest quintile percentage-point difference"],predictors="original five climate differences + one dry-season axis (per 10 original CHELSA units), separate models",inference="approximate regional score-sign test Holm16; pointwise cluster t CI",status="exploratory",no_rematch=True,no_causal_inference=True),indent=2)+"\n")
    print("DRY_CHROMA_BEGIN\n"+frame.to_csv(index=False,float_format="%.9g")+"DRY_CHROMA_END",flush=True)
if __name__=="__main__":main()
