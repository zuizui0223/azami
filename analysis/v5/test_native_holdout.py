"""Synthetic calibration checks. Run with python -m analysis.v5.test_native_holdout."""
import numpy as np
from analysis.v5.part2_native_holdout import calibrate


def test_paired_controls():
    rng=np.random.default_rng(43)
    # Every block has an identical empirical trait distribution.
    x=np.tile(rng.normal(size=(50,3)),(20,1))
    i=np.arange(len(x))
    grid=np.tile(np.repeat(np.arange(20)*2,50),2)
    z=calibrate([[i,i+1000,i,i+1000]],[1],np.vstack([x,x*2]),grid,
                rng.normal(size=(2000,10)),0,2,'intersection')
    for q in z:
        np.testing.assert_allclose(q['volume_pct'],700.,atol=1e-7)
        assert q['gap_pp']>20 and q['valid']==398
    null=calibrate([[i,i+1000,i,i+1000]],[1],np.vstack([x,x]),grid,
                   rng.normal(size=(2000,10)),1,1,'intersection')
    for q in null:
        np.testing.assert_allclose([q['volume_pct'],q['gap_pp']],0,atol=1e-7)


if __name__=='__main__':
    test_paired_controls()
    print('PASS synthetic controls')
