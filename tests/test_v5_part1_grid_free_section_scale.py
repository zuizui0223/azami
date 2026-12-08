import numpy as np
from analysis.v5 import part1_grid_free_section_scale as S
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B

def test_known_slope_preserved_across_continuous_weights(monkeypatch):
    monkeypatch.setattr(G,"BOOT",19)
    r=np.random.default_rng(23)
    taxa=[]
    for n in (1,11,12,15,18,19,21):
        x=r.normal(size=(n,5));y=2*x[:,:1]
        geo=r.uniform(-20,20,(n,2));z=np.column_stack([x,y])
        taxa.append(dict(z=z,geo=geo,n=n,v=np.column_stack([z,B.xyz(geo)])))
    lab=np.array(["a","a","a","a","b","b","b"])
    slope,dist,sup,delta,check=S.profile(taxa,("angle",),lab,"angle",19)
    # 1000 km is informative; extremely narrow bandwidths can be rank deficient.
    near=[q for q in slope if q["scope"]=="mapped_equal_taxon" and q["kernel"]=="smooth_near"
           and q["bandwidth_km"]==1000 and q["axis"]==B.AXES[0]]
    assert len(near)==1 and near[0]["taxa"]==6
    np.testing.assert_allclose(near[0]["estimate"],2.,atol=1e-9)
    far=[q for q in delta if q["scope"]=="mapped_equal_taxon" and q["bandwidth_km"]==1000 and q["axis"]==B.AXES[0]]
    np.testing.assert_allclose(far[0]["estimate"],0.,atol=1e-9)
    assert max(q["relative_moment_error"] for q in check)<1e-10
