import numpy as np
from analysis.v5 import part1_grid_free_taxonomic_holdout as C
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H

def test_fold_assignment_never_splits_known_sections():
    keys=[str(i) for i in range(43)]
    labels=np.array(["a"]*12+["b"]*8+["c"]*3+["unmapped"]*20)
    n=np.arange(1,44)
    a=C.assign(keys,labels,n);b=C.assign(keys[::-1],labels[::-1],n[::-1])
    assert a==b
    assert set(a.values())==set(range(5))
    for s in ("a","b","c"):assert len({a[k] for k,l in zip(keys,labels) if l==s})==1

def test_nested_gls_exact_linear_response():
    r=np.random.default_rng(9);X=r.normal(size=(200,H.P));b=r.normal(size=H.P);y=X@b
    A=np.column_stack([X,y]);G=A.T@A
    fit=C.nested_gls(G[None])
    np.testing.assert_allclose(fit["both"],b,atol=1e-10)
    for name,ix in C.MODELS.items():
        q=np.linalg.lstsq(X[:,ix],y,rcond=None)[0]
        np.testing.assert_allclose(fit[name][ix],q,atol=1e-10)

def test_losses_distinguish_mean_and_within_information():
    r=np.random.default_rng(21);taxa=[];labs=["a","unmapped","b"]
    beta=np.arange(12.)/20
    for n,s in zip([1,10,5],labs):
        z=r.normal(size=(n,6));t={"z":z,"n":n}
        X,_=C.fixed_design(t,s);z[:,5]=X@beta
        taxa.append(t)
    b={"both":beta.copy(),"among_only":beta.copy(),"within_only":beta.copy()}
    b["among_only"][6:11]=0.;b["within_only"][1:6]=0.
    q=C.losses(taxa,labs,b)
    assert q["both","taxon_mean"][1]==3
    assert q["both","within_taxon"][1]==2
    assert q["both","record_prediction"][1]==16
    np.testing.assert_allclose(q["both","record_prediction"][0],0,atol=1e-12)
    np.testing.assert_allclose(q["among_only","taxon_mean"][0],0,atol=1e-12)
    assert q["among_only","within_taxon"][0]>0
    np.testing.assert_allclose(q["within_only","within_taxon"][0],0,atol=1e-12)
