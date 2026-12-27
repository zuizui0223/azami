"""Offline deterministic smoke tests; no real photo or secret required."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cv2
import numpy as np
import pandas as pd
from PIL import Image
from measure import measure_crop, NUM
from aggregate import summaries,join,ANGLE,ANGLE_N,OLD_C,OLD_C_N,SHAPE

def test_crop():
    rgb=np.full((160,180,3),[202,202,199],dtype=np.uint8)
    cv2.ellipse(rgb,(90,88),(40,48),0,0,360,(41,111,50),-1)
    cv2.ellipse(rgb,(90,58),(47,27),0,0,360,(172,52,179),-1)
    z=measure_crop(Image.fromarray(rgb),[35,20,145,146])
    assert z['status']=='measured' and np.isfinite(z['shape_replay'])
    assert np.isfinite(z['chroma_primary'])
    assert z['anatomy_status'] in ('measured','ambiguous','unassessable')
    if z['anatomy_status']=='measured':
        assert 0<z['anatomical_crown_fraction']<1
    print('PASS deterministic colour crop')

def test_join():
    d=pd.DataFrame(dict(obs_id=['1','1','1','2'],photo_id=['a','a','b','c'],
        status=['measured','measured','measured','download_failed'],
        chroma_primary=[2.,4.,10.,np.nan],chroma_anatomical=[3.,np.nan,8.,np.nan],
        anatomical_crown_fraction=[.2,np.nan,.5,np.nan],shape_replay=[1.,2.,3.,np.nan]))
    agg=summaries(d)
    shape=pd.DataFrame(dict(obs_id=['2','1'],n_heads=[1,3],n_shape_measured=[0,3],**{SHAPE:[np.nan,2.]}))
    old=pd.DataFrame(dict(obs_id=['1','2'],**{ANGLE:[12.,130.],ANGLE_N:[2,1],OLD_C:[7.,8.],OLD_C_N:[3,1]}))
    q=join(agg,shape,old).set_index('obs_id')
    assert q.loc['1','chroma_final_median']==4.
    assert q.loc['1','chroma_primary_photo_equal_median']==6.5
    assert q.loc['2','orientation_final_median']==130.
    assert np.isnan(q.loc['2','chroma_final_median'])
    assert q.loc['2',OLD_C]==8.
    print('PASS keyed aggregation and no old colour fallback')
if __name__=='__main__':
    test_crop()
    test_join()
