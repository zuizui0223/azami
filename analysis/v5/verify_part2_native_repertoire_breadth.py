"""Read-only check of the original run's aggregate ZIP; never restore private data.
Usage: python analysis/v5/verify_part2_native_repertoire_breadth.py FILE.zip SHA256
Use the Actions API digest (sha256: prefix allowed); preserve original archives.
"""
import csv, hashlib, io, json, math, sys, zipfile
from pathlib import Path

COUNTS={"Cirsium arvense":(45875,40577,30390,10182),
        "Cirsium vulgare":(30560,44077,30540,13536)}
SCOPES=(("introduced","all"),("introduced","core95_inside"),
        ("introduced","core95_exterior"),("native_pseudo","all"))
ANCHORS=("uniform","climate_nearest")
METRICS=("log_single","log_multi","log_gaussian","energy_single","energy_multi",
         "coverage_single","coverage_multi","mean_distance_single","mean_distance_multi",
         "gain_log_multi_single","gain_energy_multi_single","gain_log_multi_gaussian",
         "gain_coverage_multi_single")
RELATIONS={"gain_log_multi_single":("log_multi","log_single"),
           "gain_energy_multi_single":("energy_single","energy_multi"),
           "gain_log_multi_gaussian":("log_multi","log_gaussian"),
           "gain_coverage_multi_single":("coverage_multi","coverage_single")}
FORBIDDEN={"obs_id","user_id","latitude","longitude","block","observer"}

def num(x):
    return float(x) if x else math.nan

def index(rows,keys):
    out={tuple(r[k] for k in keys):r for r in rows}
    assert len(out)==len(rows)
    return out

def read_csv(z,name):
    a=list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8"))))
    assert a and not (set(a[0])&FORBIDDEN)
    return a

def verify(path,digest):
    sha=hashlib.sha256(Path(path).read_bytes()).hexdigest()
    assert sha==digest.removeprefix("sha256:"),"ARCHIVE_DIGEST_MISMATCH"
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None,"CRC_FAILURE"
        assert sorted(z.namelist())==["receipt.json","scores.csv","support.csv"],"UNEXPECTED_ARCHIVE_CONTENT"
        receipt=json.loads(z.read("receipt.json"))
        scores=read_csv(z,"scores.csv");support=read_csv(z,"support.csv")
    sp=receipt["species"];n,i,inside,exterior=COUNTS[sp]
    assert receipt["status"]=="COMPLETE" and receipt["aggregate_only"] is True
    assert (receipt["native"],receipt["introduced"])==(n,i)
    for k,v in dict(sample_budget=32,source_blocks_multi=4,draws=16,h=.5,mc=2048,bootstrap=399).items():
        assert receipt[k]==v
    assert all(r["species"]==sp for r in scores+support)
    s=index(support,("domain","scope"));a=index(scores,("domain","scope","anchor","metric"))
    assert set(s)==set(SCOPES)
    assert set(a)=={(*k,b,m) for k in SCOPES for b in ANCHORS for m in METRICS}
    summaries=[];maxerr=0.
    for k,total in zip(SCOPES,(i,inside,exterior,n)):
        r=s[k];nb=int(r["blocks_eligible"]);nr=int(r["records_eligible"]);no=int(r["observer_block_eligible"])
        assert int(r["records_total"])==total
        assert 0<=nb<=min(int(r["blocks_total"]),int(r["blocks_source_gate"]),int(r["blocks_target_gate"]))
        assert 20*nb<=no<=nr<=total
        assert no<=int(r["observer_block_total"])
        assert (nr==0)==(nb==0)
        status="conditional_pointwise" if nb>=8 else ("descriptive_only" if nb>=3 else "insufficient_support")
        for b in ANCHORS:
            q={m:a[(*k,b,m)] for m in METRICS}
            val={m:num(v["estimate"]) for m,v in q.items()}
            for m,v in q.items():
                assert (int(v["blocks"]),int(v["records"]),int(v["observer_block_count"]))==(nb,nr,no)
                assert v["status"]==status
                assert math.isfinite(val[m])==(nb>=3)
                lo,hi=num(v["lo"]),num(v["hi"])
                assert math.isfinite(lo)==math.isfinite(hi)==(nb>=8)
                if nb>=8:assert lo<=hi
                if nb>0:assert int(v["min_source_blocks"])>=4
            if nb>=3:
                for m,(x,y) in RELATIONS.items():
                    err=abs(val[m]-(val[x]-val[y]));maxerr=max(maxerr,err)
                    assert err<=1e-10
                for m in ("coverage_single","coverage_multi"):assert -1e-12<=val[m]<=1+1e-12
                for m in ("energy_single","energy_multi","mean_distance_single","mean_distance_multi"):
                    assert val[m]>=-1e-12
            def trip(m):
                return [num(q[m][x]) if q[m][x] else None for x in ("estimate","lo","hi")]
            summaries.append(dict(domain=k[0],scope=k[1],anchor=b,blocks=nb,records=nr,observers=no,
                log_gain=trip("gain_log_multi_single"),energy_gain=trip("gain_energy_multi_single"),
                gaussian_gain=trip("gain_log_multi_gaussian"),coverage_gain=trip("gain_coverage_multi_single"),
                span_single_km=num(q["log_multi"]["avg_source_span_single_km"]) if nb>=3 else None,
                span_multi_km=num(q["log_multi"]["avg_source_span_multi_km"]) if nb>=3 else None,status=status))
    return dict(species=sp,archive_sha256=sha,members=3,score_rows=len(scores),
                support_rows=len(support),max_paired_identity_error=maxerr,summary=summaries)

if __name__=="__main__":
    if len(sys.argv)!=3:raise SystemExit(__doc__)
    print(json.dumps(verify(sys.argv[1],sys.argv[2]),indent=2,allow_nan=False))
