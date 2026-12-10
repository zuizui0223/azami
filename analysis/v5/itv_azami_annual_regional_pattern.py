"""Annual-only record-weight regional pattern, without directional assumptions.
Retrospective descriptive reanalysis of verified A and PR243 aggregates.
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

KEY=["species","comparison","scale","region","continent"]
SHA={"A":"ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f",
     "T":"a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"}
BINS=np.linspace(0,1,6)
LABELS=["0-.2",".2-.4",".4-.6",".6-.8",".8-1"]
TOL=1e-9

def load(path,kind,names):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA[kind]
    with ZipFile(path) as z:
        assert z.testzip() is None and json.loads(z.read("receipt.json"))["status"]=="COMPLETE"
        return [pd.read_csv(z.open(n),dtype={"region":str,"continent":str}) for n in names]

def main(root,out):
    a,s=load(root/"A.zip","A",["comparison.csv","support.csv"])
    t,=load(root/"T.zip","T",["effects.csv"])
    assert len(a)==2013 and len(s)==297 and len(t)==61920
    # Exact full-record annual vs trait pairs, no requirement for depth16.
    d=a.loc[a.weight.eq("record")&a.scale.eq("TDWG3")&a.space.isin(["annual3","trait3"])&a.status.eq("descriptive")]
    assert not d.duplicated(KEY+["space"]).any()
    q=d.pivot(index=KEY,columns="space",values="overlap").dropna().reset_index()
    assert len(q)==211
    q=q.merge(s[KEY+["target_records","reference_records"]],on=KEY,validate="one_to_one")
    q["climate_TV"]=1-q.annual3
    q["trait_TV"]=1-q.trait3
    q["bin"]=pd.cut(q.climate_TV,BINS,labels=LABELS,include_lowest=True,right=False).astype(str)
    q.loc[q.climate_TV.eq(1),"bin"]=LABELS[-1]
    assert set(q["bin"])<=set(LABELS)
    by=["species","comparison"]
    # Signed rank association. No p value; references reused and spatial dependence.
    rows=[]
    for k,g in q.groupby(by,sort=True):
        rows.append(dict(zip(by,k),n=len(g),rho=float(spearmanr(g.climate_TV,g.trait_TV).statistic),
                         climate_TV_mean=float(g.climate_TV.mean()),trait_TV_mean=float(g.trait_TV.mean()),
                         climate_TV_min=float(g.climate_TV.min()),climate_TV_max=float(g.climate_TV.max()),
                         trait_TV_min=float(g.trait_TV.min()),trait_TV_max=float(g.trait_TV.max()),
                         records_min=int(g.target_records.min()),records_max=int(g.target_records.max())))
    # All fixed bins, including empty bins, no outcome-based bin selection.
    bins=[]
    for k,g in q.groupby(by,sort=True):
        for b in LABELS:
            h=g.loc[g.bin.eq(b)]
            bins.append(dict(zip(by,k),bin=b,n=len(h),mean_climate_TV=float(h.climate_TV.mean()) if len(h) else None,
                             mean_trait_TV=float(h.trait_TV.mean()) if len(h) else None,
                             median_trait_TV=float(h.trait_TV.median()) if len(h) else None,
                             min_trait_TV=float(h.trait_TV.min()) if len(h) else None,
                             max_trait_TV=float(h.trait_TV.max()) if len(h) else None))
    # Within shared climate-displacement bins, compare mean shape distribution
    # differences in both directions; not exact climate/record-depth matching.
    b=pd.DataFrame(bins)
    bn=b.loc[b.comparison.eq("native_leave_region_out")]
    bi=b.loc[b.comparison.eq("introduced_vs_native")]
    pair=bi.merge(bn,on=["species","bin"],suffixes=("_intro","_native"),validate="one_to_one")
    pair["trait_TV_diff"]=pair.mean_trait_TV_intro-pair.mean_trait_TV_native
    pair["climate_TV_diff"]=pair.mean_climate_TV_intro-pair.mean_climate_TV_native
    # All six pre-existing tail events from prior transport roster: record weighted,
    # annual, no conditional transport fit. The raw frequencies do not depend on
    # annual support; source roster still inherits prior depth eligibility.
    tt=t.loc[t.weight.eq("record")&t.domain.eq("annual3")&t.floor.eq("represented")&t.functional.eq("full")&t.scale.eq("TDWG3")].copy()
    assert len(tt)==201*6 and not tt.duplicated(KEY+["endpoint"]).any()
    tt["signed_frequency_delta"]=tt.target_full-tt.reference_full
    tt=tt.merge(q[KEY+["climate_TV","trait_TV","bin"]],on=KEY,validate="many_to_one")
    assert len(tt)==201*6
    ts=[]
    for k,g in tt.groupby(by+["endpoint"],sort=True):
        z=g.signed_frequency_delta
        # Both signs preserved; association not forced toward convergence.
        ts.append(dict(zip(by+["endpoint"],k),n=len(g),negative=int((z<0).sum()),positive=int((z>0).sum()),
                       mean_delta=float(z.mean()),rho_signed=float(spearmanr(g.climate_TV,z).statistic),
                       rho_abs=float(spearmanr(g.climate_TV,z.abs()).statistic)))
    res={"regional_groups":q,"association":pd.DataFrame(rows),"bins":b,"paired_bins":pair,"tail_associations":pd.DataFrame(ts)}
    out.mkdir(parents=True,exist_ok=False)
    for name,v in res.items():
        assert not set(v)&{"obs_id","user_id","latitude","longitude"}
        v.to_csv(out/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE",source_sha256=SHA,annual_only=True,record_only=True,
        source_cohort=161089,regional_pairs=len(q),tail_regional_pairs=len(tt)//6,
        observer_free_source_eligibility=False,no_new_fit=True,aggregate_only=True,
        no_pvalues=True,bin_width=.2)
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PATTERN_RECEIPT",json.dumps(receipt),flush=True)
    for name in ("association","paired_bins","tail_associations"):
        for _,v in res[name].iterrows():print("PATTERN_"+name.upper(),v.to_json(),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.root,a.out)
