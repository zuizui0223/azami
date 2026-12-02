"""Preserve original block input for future confidence-interval replay."""
from pathlib import Path
import json,hashlib,shutil
import pandas as pd
from analysis.v5 import part2_r_hypervolume_prepare_blocks as b
p=Path("work/submission/private/r_hypervolume_inputs.csv")
out=Path("work/v143_hv_block_input");out.mkdir(parents=True,exist_ok=True)
original=p.read_bytes()
a=pd.read_csv(p)
b.main()
c=pd.read_csv(p)
assert set(c.columns)==set(a.columns)|{"block"}
pd.testing.assert_frame_equal(a,c[a.columns],check_dtype=False,rtol=0,atol=0)
assert c.block.notna().all() and (c.block==c.block.astype(int)).all()
shutil.copyfile(p,out/p.name)
p.write_bytes(original)
(out/"block_alignment_receipt.json").write_text(json.dumps({
 "status":"BLOCK_INPUT_MATCHES_ORIGINAL_STANDARDIZED_VALUES_AND_ORDER",
 "rows":len(c),"primary_input_sha256":hashlib.sha256(original).hexdigest(),
 "block_input_sha256":hashlib.sha256((out/p.name).read_bytes()).hexdigest(),
 "scope":"Original 20-degree blocks retained encrypted, not approved for release. Full bootstrap not rerun."},indent=2)+"\n")
print("Block input matched to original; original primary input bytes restored.")
