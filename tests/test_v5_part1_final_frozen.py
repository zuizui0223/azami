import numpy as np
import pandas as pd
from analysis.v5.part1_final_frozen import batch_cov,fit_family,adjust,PRIMARY
from analysis.v5.part1_section_integration import matrices

def test_covariance_identity():
    rng=np.random.default_rng(17)
    mu=rng.normal(size=(7,8));V=np.repeat(np.eye(8)[None],7,axis=0)
    lab=np.array(["a"]*3+["b"]*4);w=np.array([[1,1,1,1,1,1,1],[2,0,1,0,3,1,0]],float)
    a=batch_cov(mu,V,lab,w,True)
    for i in range(len(w)):
        b=matrices(mu,V,lab,weights=w[i])
        for k in b:np.testing.assert_allclose(a[k][i],b[k],atol=1e-10)
def test_families():
    cases=[("geographic_polynomial","binary","joint","within_taxon","B_binary_joint"),
           ("geographic_polynomial","continuous","joint","within_taxon","B_aux_continuous_joint"),
           ("distance","analogue_minus_control","joint","within_taxon","C_distance_joint"),
           ("axis_context","axis:annual_rain","angle","within_taxon","C_axis_context_components"),
           ("signed","annual_rain","angle","all_cells:within_pair","R2_all_cells_within_pair")]
    for m,t,e,l,f in cases:
        assert fit_family(pd.Series(dict(module=m,term=t,endpoint=e,level=l)))==f
