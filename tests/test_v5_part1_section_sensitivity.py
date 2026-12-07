import pandas as pd
import numpy as np
from analysis.v5.part1_section_sensitivity import binomial,labels,scenarios
def test_binomial():
    assert binomial("Cirsium japonicum var. australe")=="Cirsium japonicum"
    assert binomial("Cirsium × hybridum") is None
    assert binomial("123") is None
def test_unknown_and_conflict():
    src=pd.DataFrame({"accepted_key":[1,1,2,3,3],"taxon_name":["Cirsium japonicum","Cirsium oligophyllum","Cirsium unlisted","Cirsium japonicum","Cirsium pendulum"]})
    a,_=labels(src,[1,2,3])
    assert a=={1:"Onotrophe",2:"unmapped",3:"unmapped"}
def test_no_unknown_section():
    x=np.array(["Onotrophe","unmapped","Pseudoeriolepis"])
    a=scenarios(x,["Onotrophe","Pseudoeriolepis","Spanioptilon"])
    assert "only:unmapped" not in a and "only:Spanioptilon" not in a
    assert a["omit:Onotrophe"].tolist()==[False,True,True]
