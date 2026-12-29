"""R2 paired old/new 1-degree regional projection; refit inherited covariance."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from final_bridge import read_final,pair_final,S1
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v143_v18_regional_covariance as M
def main(source,receipt,new,out):
    d,_=M.load_source(source,receipt,M.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,usecols=["obs_id","accepted_key","taxon_name"],dtype={"obs_id":str},low_memory=False)
    if "obs_id" not in d:
        np.testing.assert_array_equal(d.accepted_key.to_numpy(),raw.loc[d.index,"accepted_key"].to_numpy())
        d=d.assign(obs_id=raw.loc[d.index,"obs_id"].to_numpy())
    old,shape,final,coverage=pair_final(d,read_final(new),S1,["accepted_key"])
    mp0=pd.read_csv(M.S.MAP);mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    out.mkdir(parents=True,exist_ok=False)
    (out/"coverage.json").write_text(json.dumps(coverage,indent=2))
    rows=[];diagrows=[]
    for label,f in [("original_full",d),("original_matched",old),("outline_only_matched",shape),("final_matched",final)]:
        c,_=M.geo_aggregate(f,1,M.EXTRA)
        z,_=M.standardise_cells(c,M.EXTRA)
        taxa=M.h.eligible_taxa(z);keys=[]
        for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
            assert t["taxon"]==str(k);keys.append(k)
            t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
            t["geo"]=g[["latitude","longitude"]].to_numpy()
        if label=="original_full":assert (len(taxa),len(z),int(c.n_photos.sum()))==M.EXPECTED[1]
        beta,L,sup=M.projection(taxa);lab=M.resolve(raw,keys,mp)
        if label=="original_full":
            ref=pd.read_csv(M.REF);ref=ref[(ref["sample"]=="all_cells")&(ref["scale"]=="within_pair")&(ref.degrees==1)]
            for j,axis in enumerate(M.B.AXES):
                for k,trait in enumerate(M.TRAITS):
                    q=ref[(ref.axis==axis)&(ref.trait==trait)]
                    np.testing.assert_allclose(beta[j,k],float(q.beta.iloc[0]),atol=1e-10,rtol=1e-9)
        for k,trait in enumerate(M.TRAITS):
            seed=20261208+10000*k
            T=M.H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa],lab,seed,M.H.M)
            theta,det,diag,variances,scale=M.H.estimate(T,True)
            good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
            se=np.full(5,np.nan)
            if good:
                cv,_=M.projection_cov(T,L,theta,det["nugget"],seed)
                se=np.sqrt(np.maximum(np.diag(cv),0))
            for j,axis in enumerate(M.B.AXES):
                rows.append(dict(cohort=label,trait=trait,axis=axis,beta=beta[j,k],lo=beta[j,k]-norm.ppf(.975)*se[j],hi=beta[j,k]+norm.ppf(.975)*se[j],se=se[j],p_two_sided=2*norm.sf(abs(beta[j,k]/se[j])) if se[j]>0 else np.nan,converged=good,taxa=len(taxa),cells=len(z),records=int(c.n_photos.sum())))
            diagrows.append(dict(cohort=label,trait=trait,converged=good,scale=scale,**{k:v for k,v in diag.items() if k!="converged"}))
            table=pd.DataFrame(rows)
            table["holm15_p"]=np.nan
            for _,g in table.groupby("cohort"):
                if len(g)==15 and g.p_two_sided.notna().all():
                    table.loc[g.index,"holm15_p"]=multipletests(g.p_two_sided,method="holm")[1]
            table.to_csv(out/"r2_paired.csv",index=False)
            pd.DataFrame(diagrows).to_csv(out/"diagnostics.csv",index=False)
            print("R2",label,trait,"converged",good,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.new,a.out)
