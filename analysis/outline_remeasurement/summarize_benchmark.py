import json,sys,math
from pathlib import Path
import numpy as np,pandas as pd
def main(path,out,receipt):
 p=pd.read_csv(path);n=p.sample_index.nunique();assert n==98 and len(p)==98*6
 assert p.groupby('sample_index').method.nunique().eq(6).all()
 out.mkdir(parents=True,exist_ok=True)
 summary=[]
 for m,g in p.groupby('method'):
  x=g.absolute_log_ratio_error
  summary.append(dict(method=m,n=len(g),n_ratio=int(x.notna().sum()),mean_iou=g.iou.mean(),median_iou=g.iou.median(),mean_precision=g.precision.mean(),mean_recall=g.recall.mean(),median_absolute_log_ratio_error=x.median(),mean_absolute_log_ratio_error=x.mean(),median_multiplicative_ratio_error=math.expm1(x.median()),ratio_correlation=g.ratio.corr(g.reference_ratio,method='spearman')))
 s=pd.DataFrame(summary).set_index('method');s.to_csv(out/'benchmark_summary.csv')
 rng=np.random.default_rng(20261225);rows=[]
 for a,b in [('grabcut','legacy_geometry_fixed'),('sam2','legacy_geometry_fixed'),('sam2','grabcut'),('legacy_geometry_fixed','legacy_original'),('grabcut_jitter','grabcut'),('sam2_jitter','sam2')]:
  gg=p.pivot(index='sample_index',columns='method',values=['iou','absolute_log_ratio_error'])
  for metric in ['iou','absolute_log_ratio_error']:
   vals=(gg[metric][a]-gg[metric][b]).dropna().to_numpy(); ix=rng.integers(0,len(vals),size=(10000,len(vals)));bs=vals[ix].mean(axis=1)
   rows.append(dict(candidate=a,reference=b,metric=metric,n=len(vals),mean_paired_difference=vals.mean(),ci_low=np.quantile(bs,.025),ci_high=np.quantile(bs,.975)))
 pd.DataFrame(rows).to_csv(out/'paired_differences.csv',index=False)
 base=s.loc['legacy_geometry_fixed']
 def eligible(m):
  r=s.loc[m]
  return r.n_ratio>=.95*n and r.mean_iou>=base.mean_iou+.05 and r.median_absolute_log_ratio_error<=base.median_absolute_log_ratio_error*.90
 candidates=[m for m in ['grabcut','sam2'] if eligible(m)]
 if not candidates: chosen=None
 elif len(candidates)==1: chosen=candidates[0]
 else:chosen='grabcut' if s.loc['sam2','mean_iou']-s.loc['grabcut','mean_iou']<=.03 and s.loc['grabcut','median_absolute_log_ratio_error']<=s.loc['sam2','median_absolute_log_ratio_error']+.02 else 'sam2'
 rr=json.loads(receipt.read_text())
 gate=dict(status='passed' if chosen else 'not_passed',method=chosen,n_screened=100,n_matched=n,model_revision='de431c4043854a71d8101e17995dfe596bf101a5',reference_sha256=rr['reference_sha256'],rule='At least +0.05 mean IoU and 10% lower median absolute log-ratio error vs geometry-fixed legacy. Prefer GrabCut if within 0.03 IoU and 0.02 median log-ratio error of SAM2. At least 95% finite ratios. Practical pilot gate, not a test of anatomical accuracy.',qualification='Single visual coarse polygon envelope per selected head; projected 2D shape only; not representative detection audit. Original detector boxes matched after reference was locked. Full data canary and source authentication still required.')
 (out/'benchmark_gate.json').write_text(json.dumps(gate,indent=2)+'\n');print(s.round(4).to_string());print(json.dumps(gate,indent=2))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]))
