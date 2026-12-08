import json
import pytest
from analysis.v5 import part1_grid_free_taxonomic_holdout_pool as P

def fixture(root,monkeypatch,failed=None):
    monkeypatch.setattr(P,"EXPECTED",{"angle":dict(taxa=15,records=150,pairs=15,mapped=10)})
    for f,n in enumerate(range(1,6)):
        d=root/str(f);d.mkdir()
        r=dict(status="grid_free_taxonomic_holdout_fold",fold=f,folds=5,source={"hash":"test"},map_sha256="test",**{k:True for k in P.FLAGS})
        (d/"receipt.json").write_text(json.dumps(r))
        mapped=[1,1,2,3,3][f]
        c=dict(trait="angle",fold=f,train_taxa=15-n,test_taxa=n,train_records=150-n*10,
               test_records=n*10,test_pair_taxa=n,train_known_sections=10-mapped,
               test_known_sections=mapped,test_mapped_taxa=mapped)
        P.write(d/"coverage.csv",[c])
        q=[];s=[]
        for spec in P.SPECS:
            ok=(f,spec)!=failed
            q.append(dict(trait="angle",fold=f,spec=spec,status="estimated" if ok else "nonconverged",converged=ok))
            if not ok:continue
            for model in P.MODELS:
                for metric in P.METRICS:
                    den=n*10 if metric=="record_prediction" else n
                    mse=1.+f if model=="null" else 1.
                    s.append(dict(trait="angle",fold=f,spec=spec,model=model,metric=metric,sum_loss=mse*den,denominator=den,mse=mse))
        P.write(d/"scores.csv",s);P.write(d/"diagnostics.csv",q)
    return root

def test_pool_weights_and_coverage(tmp_path,monkeypatch):
    out=P.audit(fixture(tmp_path,monkeypatch))
    q=[r for r in out["pooled_comparisons"] if r["spec"]=="vecchia15" and r["model"]=="among_only"][0]
    assert q["status"]=="complete"
    assert q["denominator"]==15 and q["positive_folds"]==4
    assert q["reference_mse"]==pytest.approx(55/15)
    assert q["model_mse"]==1
    assert q["relative_improvement"]==pytest.approx(40/55)

def test_missing_fit_cannot_yield_complete_cv(tmp_path,monkeypatch):
    out=P.audit(fixture(tmp_path,monkeypatch,failed=(4,"vecchia15")))
    q=[r for r in out["pooled_comparisons"] if r["spec"]=="vecchia15"]
    assert all(r["status"]=="incomplete" and r["relative_improvement"] is None and r["folds"]==4 for r in q)

def test_mismatch_receipt_fails(tmp_path,monkeypatch):
    fixture(tmp_path,monkeypatch)
    p=tmp_path/"2"/"receipt.json";r=json.loads(p.read_text());r["map_sha256"]="different";p.write_text(json.dumps(r))
    with pytest.raises(ValueError,match="source/map mismatch"):P.audit(tmp_path)
