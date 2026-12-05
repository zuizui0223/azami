"""Aggregate-only consistency audit for fixed dry-season bridge.
No source records, model fitting, or change to the frozen result families.
Usage: python -m analysis.v5.v143_dryseason_bridge_audit PART1.zip PART2.zip
       --part1-sha256 SHA --part2-sha256 SHA --output receipt.json
"""
import argparse,csv,hashlib,io,json,math
from pathlib import Path
from zipfile import ZipFile

SPECIES={"Cirsium arvense":(30,9,813,167,.184361,.113461,14.9667),
         "Cirsium vulgare":(146,14,2188,2071,.202579,.108681,-9.1233)}
PART1_OLD={1:(.204881,.239127,.066378),5:(.228456,.248984,.043814)}
PREC_SHA="1090f578f6402672a2b6438e252156f6cf867a25002a8ad6ffcbfa19e516ddc6"

def require(ok,msg):
    if not ok:raise ValueError(msg)

def close(a,b,tol=1e-8):
    require(math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol),f"Aggregate mismatch: {a} vs {b}")

def load(path,sha,names):
    require(len(sha)==64 and hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha.lower(),"Archive SHA mismatch")
    with ZipFile(path) as z:
        require(z.testzip() is None,"ZIP CRC failure")
        files=[n for n in z.namelist() if not n.endswith("/")]
        require(len(files)==len(names) and {Path(n).name for n in files}==set(names),"Unexpected archive inventory")
        return {Path(n).name:z.read(n) for n in files}

def rows(data,name):
    return list(csv.DictReader(io.StringIO(data[name].decode("utf-8-sig"))))

def index(table,keys):
    d={tuple(r[k] for k in keys):r for r in table}
    require(len(d)==len(table),"Duplicate aggregate keys: "+str(keys))
    return d

def valid_interval(row,lo,hi):
    a,b=row.get(lo,""),row.get(hi,"")
    if not a and not b:return False
    require(bool(a) and bool(b) and math.isfinite(float(a)) and math.isfinite(float(b)) and float(a)<=float(b),"Malformed interval")
    return True

def audit(p1,p2):
    r1=json.loads(p1["part1_receipt.json"])
    r2=json.loads(p2["receipt.json"])
    require(r1["status"]=="full_annual_replay_and_monthly_common_support_fit","Part I replay not complete")
    require(r1["original_records"]==157822 and r1["common_records"]==157821 and r1["original_taxa"]==r1["common_taxa"]==242,"Part I cohort changed")
    require(r2["status"]=="ORIGINAL_PAIR_DRYSEASON_BRIDGE_COMPLETE" and r2["original_low_tail_replay"] is True,"Part II gate missing")
    require(r1["worldclim_precip_sha256"]==r2["worldclim_precip_sha256"]==PREC_SHA,"Climate archive changed")
    c1=rows(p1,"part1_precip_coefficients.csv")
    require(len(c1)==258,"Part I coefficient count changed")
    c1=index(c1,("grain","sample","specification","axis","trait"))
    fc=rows(p1,"part1_precip_paired_fit_contrasts.csv")
    require(len(fc)==54,"Part I paired contrast count changed")
    index(fc,("grain","reference","candidate","trait","metric"))
    frozen=list(csv.DictReader(Path("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv").open()))
    old=[r for r in frozen if r["sample"]=="all_cells" and r["scale"]=="within_pair"]
    require(len(old)==30,"Frozen coefficient reference count changed")
    for r in old:
        q=c1[(r["degrees"],"full_original","chelsa_annual",r["axis"],r["trait"])]
        for k in ("beta","lo","hi"):close(q[k],r[k],1e-7)
    part1=[]
    for grain,values in PART1_OLD.items():
        def get(spec,axis):return c1[(str(grain),"monthly_common",spec,axis,"chroma")]
        base=get("wc_annual","precipitation_seasonality")
        dry=get("wc_annual_plus_dryquarter","precipitation_seasonality")
        direct=get("wc_annual_plus_dryquarter","wc_dryquarter")
        for q,v in zip((base,dry,direct),values):close(q["beta"],v,2e-6)
        for var in ("wc_dryquarter","wc_drymonth"):
            spec="wc_annual_plus_"+var.removeprefix("wc_")
            q=get(spec,var);s=get(spec,"precipitation_seasonality")
            for row in (q,s):require(valid_interval(row,"lo","hi"),"Part I missing interval")
            part1.append(dict(grain=grain,variable=var,direct_beta=float(q["beta"]),
                direct_interval=[float(q["lo"]),float(q["hi"])],
                bio15_base=float(base["beta"]),bio15_adjusted=float(s["beta"]),
                bio15_adjusted_interval=[float(s["lo"]),float(s["hi"])]))
    gates=rows(p2,"original_tail_replay.csv");require(len(gates)==2,"Missing species gate")
    gates=index(gates,("species",))
    profiles=rows(p2,"climate_profiles.csv");require(len(profiles)==50,"Profile inventory changed")
    index(profiles,("species","group","variable"))
    pairs=rows(p2,"paired_precipitation.csv");require(len(pairs)==10,"Pair profile inventory changed")
    pairs=index(pairs,("species","variable"))
    for q in pairs.values():
        close(float(q["novel_mean"])-float(q["analogous_mean"]),q["difference_mean"])
        require(0<=float(q["fraction_increased"])<=1,"Invalid climate fraction")
        valid_interval(q,"pointwise_lo","pointwise_hi")
    co=rows(p2,"dryseason_coefficients.csv");co=index(co,("species","model","axis"))
    sk=rows(p2,"heldout_region_skill.csv");sk=index(sk,("species","model"))
    part2=[]
    for sp,v in SPECIES.items():
        n,g,na,nb,a,b,d=v
        q=gates[(sp,)]
        require(tuple(int(q[k]) for k in ("pairs","regions","analogous_records","novel_records"))==(n,g,na,nb),"Original R4 cohort changed")
        close(q["low_chroma_analogous"],a,2e-6);close(q["low_chroma_novel"],b,2e-6)
        close(float(q["low_chroma_novel"])-float(q["low_chroma_analogous"]),q["low_chroma_difference"])
        close(pairs[(sp,"wc_dryquarter")]["difference_mean"],d,1e-4)
        for name,var in (("dryquarter","wc_dryquarter"),("drymonth","wc_drymonth")):
            s=sk.get((sp,name));require(s is not None,"Missing planned skill row")
            q=co.get((sp,name,var))
            result=dict(species=sp,model=name,cv_status=s["status"],pairs=int(s["pairs"]),regions=int(s["regions"]))
            require(result["pairs"]<=n and result["regions"]<=g,"Unplanned sample increase")
            if q:
                require(q["family_member"].lower()=="true","Focal family flag incorrect")
                k=int(q["valid_bootstrap"]);require(0<=k<=3999 and int(q["attempted_bootstrap"])==3999,"Bootstrap count invalid")
                point=valid_interval(q,"pointwise_lo","pointwise_hi")
                simultaneous=valid_interval(q,"bonferroni4_lo","bonferroni4_hi")
                require(point==simultaneous==(k>=3800),"Bootstrap interval gate inconsistent")
                result.update(beta_pp=float(q["beta_pp"]),scale=float(q["scale"]),valid_bootstrap=k)
                if point:
                    lo,hi=float(q["pointwise_lo"]),float(q["pointwise_hi"])
                    blo,bhi=float(q["bonferroni4_lo"]),float(q["bonferroni4_hi"])
                    require(blo<=lo<=hi<=bhi,"Intervals not nested")
                    result.update(pointwise=[lo,hi],bonferroni4=[blo,bhi])
            if s["status"]=="complete":
                require(int(s["predicted_pairs"])==result["pairs"] and int(s["predicted_regions"])==result["regions"],"Incomplete CV marked complete")
                base=sk.get((sp,"annual_only"));inter=sk.get((sp,"intercept"))
                for w in ("pair_equal","region_equal"):
                    mse=float(s["mse_"+w]);require(mse>=0 and math.isfinite(mse),"Invalid MSE")
                    if base and base["status"]=="complete":
                        delta=float(base["mse_"+w])-mse
                        close(delta,s["delta_mse_vs_annual_"+w])
                        result["delta_mse_"+w]=delta
                    if inter and inter["status"]=="complete" and float(inter["mse_"+w])>0:
                        skill=1-mse/float(inter["mse_"+w])
                        close(skill,s["skill_vs_intercept_"+w])
                        result["skill_"+w]=skill
            result["direction_and_prediction_supported"]=bool(
                result.get("bonferroni4",[-1,1])[0]>0 and
                result.get("delta_mse_pair_equal",0)>0 and result.get("delta_mse_region_equal",0)>0 and
                result.get("skill_pair_equal",0)>0 and result.get("skill_region_equal",0)>0)
            part2.append(result)
    return {"status":"AGGREGATE_CONSISTENCY_VERIFIED","scope":"No row-level refit; no causal or independent confirmation",
            "part1":part1,"part2":part2}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("part1");ap.add_argument("part2")
    ap.add_argument("--part1-sha256",required=True);ap.add_argument("--part2-sha256",required=True)
    ap.add_argument("--output",required=True)
    a=ap.parse_args()
    p1=load(a.part1,a.part1_sha256,["part1_receipt.json","part1_precip_coefficients.csv","part1_precip_paired_fit_contrasts.csv"])
    p2=load(a.part2,a.part2_sha256,["receipt.json","dryseason_coefficients.csv","heldout_region_skill.csv","climate_profiles.csv","paired_precipitation.csv","original_tail_replay.csv"])
    result=audit(p1,p2)
    result["source_zip_sha256"]=[a.part1_sha256,a.part2_sha256]
    Path(a.output).write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
