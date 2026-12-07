import numpy as np
import pandas as pd
from analysis.v5.part1_community_composition import composition,communities

def test_turnover_and_nestedness():
    np.testing.assert_allclose(composition({"a","b"},{"a","c"}),[.5,0,.5])
    np.testing.assert_allclose(composition({"a"},{"a","b","c"}),[0,.5,.5])
    np.testing.assert_allclose(composition({"a"},{"b","c"}),[1,0,1])
    np.testing.assert_allclose(composition({"a"},{"a"}),[0,0,0])
    np.testing.assert_allclose(composition({"a","b","c"},{"a","d"}),[.5,.1,.6])
    np.testing.assert_allclose(composition({"a","d"},{"a","b","c"}),[.5,.1,.6])
    assert np.isnan(composition(set(),{"a"})).all()

def test_focal_exclusion_and_duplicate_records():
    raw=pd.DataFrame(dict(accepted_key=["a","a","b","c","a","b"],
      latitude=[.1]*4+[1.1]*2,longitude=[.1]*6))
    q=pd.DataFrame(dict(accepted_key=["a","b","a"],_latcell=[90,90,91],_loncell=[180]*3,other_rich=[2,2,1]))
    assert communities(raw,q,1)==[frozenset({"b","c"}),frozenset({"a","c"}),frozenset({"b"})]
