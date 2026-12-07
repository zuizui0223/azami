import numpy as np
from analysis.v5.supervisor_photo_stress import photometric,rotate_photo_and_box,padded_box,crops

def test_photometric_identity_and_direction():
    x=np.full((40,40,3),120,np.uint8)
    np.testing.assert_array_equal(photometric(x,0,1,1),x)
    assert np.all(photometric(x,.5,1,1)>x)
    assert np.all(photometric(x,-.5,1,1)<x)
    y=photometric(x,0,1.1,.9)
    assert np.all(y[...,0]>x[...,0]) and np.all(y[...,2]<x[...,2])
    np.testing.assert_array_equal(y[...,1],x[...,1])

def test_roll_box_retained_and_valid_crops():
    x=np.zeros((120,160,3),np.uint8)
    x[40:80,60:100,2]=255
    box=(60,40,100,80)
    for a in (-20,0,20):
        y,b=rotate_photo_and_box(x,box,a)
        assert 0<=b[0]<b[2]<=y.shape[1] and 0<=b[1]<b[3]<=y.shape[0]
        h,c=crops(y,b)
        assert all(p>=20 for p in h.shape[:2])
        assert c.shape[0]>=h.shape[0] and c.shape[1]>=h.shape[1]

def test_padding_matches_historical_integer_crop():
    assert padded_box((20.2,20.2,60.9,60.9),100,100,.12)==(15,15,65,65)
