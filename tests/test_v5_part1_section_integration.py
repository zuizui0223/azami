import numpy as np
import pandas as pd
from analysis.v5.part1_section_integration import matrices,cov,resolve,residual_cov

def test_partition():
    rng=np.random.default_rng(1)
    A=[rng.normal(size=(8+i,8))+i for i in range(6)]
    M=np.stack([x.mean(0) for x in A])
    V=np.stack([cov(x,np.full(len(x),1/len(x))) for x in A])
    group=np.array(["A"]*3+["B"]*3)
    m=matrices(M,V,group)
    Z=np.concatenate(A);w=np.concatenate([np.full(len(x),1/(6*len(x))) for x in A])
    np.testing.assert_allclose(m["total"],cov(Z,w),atol=1e-10)
    np.testing.assert_allclose(m["total"],m["within_taxon"]+m["between_taxa_within_section"]+m["between_sections"],atol=1e-10)
def test_fixed_section_and_missing():
    raw=pd.DataFrame({"accepted_key":[1,1,2,3],"taxon_name":["Cirsium arvense","Cirsium arvense","Cirsium unknown","Cirsium acaule"]})
    z=resolve(raw,[1,2,3],{"Cirsium arvense":"A","Cirsium acaule":"B"})
    assert z.tolist()==["A","unmapped","B"]
def test_climate_residual():
    rng=np.random.default_rng(23)
    x=rng.normal(size=(100,5));b=rng.normal(size=(5,3));y=x@b
    m=cov(np.column_stack([x,y]),np.full(100,.01))
    z,r=residual_cov(m)
    np.testing.assert_allclose(z,b,atol=1e-10)
    np.testing.assert_allclose(r,np.zeros((3,3)),atol=1e-10)
