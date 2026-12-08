"""Source-free tests for the frozen monthly post-run report."""
import math
import unittest
from analysis.v5 import part1_grid_free_chelsa_month_reporting as R

def scales():
    rows=[]
    for axis in R.AXES:
        factor,_=R.CONVERSIONS.get(axis,(1.,None))
        for spec in R.SPECS:
            k=factor if spec==R.ORIGINAL else 1.
            rows.append(dict(spec=spec,axis=axis,matched_joint=5,
                reference_mean=2*k,reference_sd=3*k,
                matched_mean_z=.5 if spec==R.ORIGINAL else .5,
                matched_sd_z=1.2 if spec!=R.MONTH else .7,
                corr_derived_annual=1. if spec!=R.MONTH else .8))
    return rows

def signed():
    rows=[]
    for trait in R.TRAITS:
        for axis in R.AXES:
            for level in R.LEVELS:
                for spec,b in zip(R.SPECS,[.9,.5,.25,.75]):
                    rows.append(dict(trait=trait,axis=axis,level=level,spec=spec,
                        estimate=b,lo=b-.1,hi=b+.1,p=.02,holm_p=.3))
    return rows

class TestMonthlyReporting(unittest.TestCase):
    def test_rmse_direct_weighted_moments(self):
        a=[1.,5.,9.];b=[3.,5.,2.];w=[.2,.3,.5]
        ma=sum(x*y for x,y in zip(a,w));mb=sum(x*y for x,y in zip(b,w))
        sa=math.sqrt(sum(z*(x-ma)**2 for x,z in zip(a,w)))
        sb=math.sqrt(sum(z*(y-mb)**2 for y,z in zip(b,w)))
        r=sum(z*(x-ma)*(y-mb) for x,y,z in zip(a,b,w))/(sa*sb)
        expected=math.sqrt(sum(z*(x-y)**2 for x,y,z in zip(a,b,w)))
        self.assertAlmostEqual(R.rmse(ma,sa,mb,sb,r),expected,places=12)
        self.assertEqual(R.rmse(2.,3.,2.,3.,1.),0.)
        with self.assertRaises(ValueError):R.rmse(2.,3.,2.,3.,1.01)
    def test_source_units_and_fixed_scales(self):
        q={x["axis"]:x for x in R.source_comparison(scales())}
        for axis,factor in (("annual_rain",12.),("mean_temperature",1.),("precipitation_seasonality",100.)):
            self.assertEqual(q[axis]["conversion_factor_derived"],factor)
            self.assertAlmostEqual(q[axis]["paired_rmse"],0.,places=10)
            self.assertAlmostEqual(q[axis]["observation_month_sd_over_annual"],.7/1.2)
        for axis in ("radiation","temperature_seasonality"):
            self.assertIsNone(q[axis]["paired_rmse"])
            self.assertIsNone(q[axis]["conversion_factor_derived"])
    def test_reject_mismatched_support_and_missing_rows(self):
        x=scales();x[0]["matched_joint"]=4
        with self.assertRaises(ValueError):R.source_comparison(x)
        with self.assertRaises(ValueError):R.source_comparison(scales()[:-1])
        with self.assertRaises(ValueError):R.source_comparison(scales()+[scales()[0]])
        with self.assertRaises(ValueError):R.effect_comparison(signed()[:-1])
    def test_effect_comparison_no_fabricated_failed_estimates(self):
        x=signed()
        failed=next(q for q in x if q["trait"]=="angle" and q["axis"]=="annual_rain"
                    and q["level"]=="within_taxon" and q["spec"]==R.MONTH)
        for key in ("estimate","lo","hi","p","holm_p"):failed[key]=""
        q=R.effect_comparison(x)
        self.assertEqual(len(q),45)
        first=q[0]
        self.assertIsNone(first["photo_month_estimate"])
        self.assertIsNone(first["photo_month_minus_derived_annual"])
        self.assertIsNone(first["window_minus_photo_month"])
        self.assertAlmostEqual(q[1]["photo_month_minus_derived_annual"],-.25)
        self.assertAlmostEqual(q[1]["window_minus_photo_month"],.5)

if __name__=="__main__":unittest.main()
