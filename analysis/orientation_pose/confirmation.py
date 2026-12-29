"""Prospective photo confirmation of the post-hoc three-landmark rule.
Freeze trained weights and rule before annotating new confirmation images:
junction->crown axis; quality gate when base->crown and junction->crown agree
within 30 degrees and predicted view class is not frontal_or_uncertain.
No retraining or threshold selection.
"""
import json,hashlib
from pathlib import Path
import torch
from summarize import summarize
from ablation import process
from train_eval import load_samples,eval_set,PoseNet
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
torch.set_num_threads(5);torch.set_num_interop_threads(1)
samples=load_samples(D/'confirmation_manifest.json',ROOT/'pose_confirm/images','confirmation')
ids={s['r']['obs_id'] for s in samples}
for p in [D/'manifest.json',ROOT/'analysis/orientation_validation/fresh_manifest.json',ROOT/'analysis/outline_ecology/anatomy_v2_independent/manifest.json']:
 assert not ids&{r['obs_id'] for r in json.loads(p.read_text())}
model=PoseNet(pretrained=False)
weights=D/'pose_model.pt';model.load_state_dict(torch.load(weights,map_location='cpu',weights_only=True))
r=eval_set(model,samples,'confirmation',D)
(D/'confirmation_summary.json').write_text(json.dumps(summarize(r),indent=2,allow_nan=False))
(D/'confirmation_rule.json').write_text(json.dumps(process(r),indent=2,allow_nan=False))
(D/'confirmation_receipt.json').write_text(json.dumps(dict(model_sha256=hashlib.sha256(weights.read_bytes()).hexdigest(),n_localized=len(samples),n_reference=sum(x['phi']==0 and x['reference_angle'] is not None for x in r),coherence_limit_deg=30,view_gate='argmax not frontal_or_uncertain'),indent=2))
