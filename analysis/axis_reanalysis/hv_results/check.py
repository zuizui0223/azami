"""Audit aggregate metrics against the frozen manuscript values and each other."""
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
r=pd.read_csv(root/'r1_comparison.csv')
assert len(r)==10 and r.pairs.eq(28920).all()
primary=r.query('mass==0.95')
assert primary.gate.all() and primary.valid.eq(primary.deletions).all()
np.testing.assert_allclose(primary.query('metric=="kde"')[['mean','beta']],[[.3897985171194586,.03779810420022913]],atol=1e-7)
v=pd.read_csv(root/'volume_summary.csv')
b=pd.read_csv(root/'benchmarks.csv')
assert len(v)==36 and v.groupby(['species','space','rep']).q.nunique().eq(3).all()
for a in [v,b]:
    for c in ['kde','jaccard','introduced_in_native','native_in_introduced']:
        assert a[c].between(0,1).all()
    x,y,z=a.native_volume,a.introduced_volume,a.intersection
    np.testing.assert_allclose(z/(x+y-z),a.jaccard)
    np.testing.assert_allclose(z/y,a.introduced_in_native)
    np.testing.assert_allclose(z/x,a.native_in_introduced)
    np.testing.assert_allclose(y/x,a.volume_ratio)
assert v.sort_values('q').groupby(['species','space','rep'])[['native_volume','introduced_volume','intersection']].diff().fillna(0).ge(-1e-9).all().all()
m=v.query('q==.95').groupby(['species','space']).mean(numeric_only=True)
np.testing.assert_allclose(m.kde.unstack()[['floral3','climate3','climate5']],[[.956195706,.247621738,.084783017],[.938343511,.380153939,.110411568]],atol=1e-7)
np.testing.assert_equal(b.groupby(['species','kind']).size().tolist(),[18,24,24,11,24,24])
print('PASS: original overlaps, model refits, benchmarks, region nesting and volume identities')
print(m[['kde','jaccard','introduced_in_native','native_in_introduced','volume_ratio']].round(4).to_string())
