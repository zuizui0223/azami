"""Outcome-blind support audit of purpose-first all-242 native design.

Uses phenotype eligibility only, never trait values for a relationship fit,
distance cut point selection or taxon exclusion. Distinct exact-coordinate
locations are sampling units (not verified biological populations).
R1 within/cross groups have equal mass. All distinct within-location pairs
are eligible for integration; cross groups are all unordered taxon pairs.
Histograms are descriptive support diagnostics, not analysis bins.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import qmc
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v4.s1_climate_trait_hypervolume import load_source

COHORTS=("joint","angle","chroma","outline")
EXPECTED=(157822,170064,186436,176047)
CLIM=list(B.CLIMATE+B.EXTRA)
EARTH=6371.0088
# Diagnostic display only: no geographic scale cut or climate-pair screen.
GEO_EDGES=np.array([0,1,10,100,1000,10000,20040],float)
CLIM_EDGES=np.array([0,.25,.5,1,2,4,8,np.inf],float)
EXACT_LIMIT=256
# Each pair group is integrated exactly when small, otherwise two
# independent deterministic scrambled Sobol banks of 512 draws.
POWER=9
BASE=20261209

def locations(df):
    groups=[]
    for _,g in df.groupby("accepted_key",sort=True):
        a=g[["latitude","longitude",*CLIM]].to_numpy(float)
        # -180 and +180 are the same meridian; at the poles longitude
        # does not identify different geographic locations.
        a[a[:,1]==180,1]=-180
        a[np.abs(a[:,0])==90,1]=0
        xy,inv,count=np.unique(a[:,:2],axis=0,return_inverse=True,return_counts=True)
        x=np.column_stack([np.bincount(inv,weights=a[:,j])/count for j in range(2,7)])
        # A CHELSA pixel may be reported more than once at identical coords.
        # Record the climate inconsistency without silently asserting identity.
        max_dev=float(np.max(np.abs(a[:,2:]-x[inv])))
        geo=B.xyz(xy)
        groups.append(dict(x=x,geo=geo,n=len(xy),records=len(g),climate_dev=max_dev))
    return groups

def within_indices(n,u):
    # Uniform ordered distinct-location pair; orientation does not affect
    # symmetric distance moments. No O(n^2) enumerator for large groups.
    i=np.minimum((u[:,0]*n).astype(int),n-1)
    j=np.minimum((u[:,1]*(n-1)).astype(int),n-2)
    j+=j>=i
    return i,j

def indices(n,m,within,u):
    if within:
        total=n*(n-1)//2
        if total<=EXACT_LIMIT:
            return np.triu_indices(n,1)
        return within_indices(n,u)
    if n*m<=EXACT_LIMIT:
        return np.repeat(np.arange(n),m),np.tile(np.arange(m),n)
    return np.minimum((u[:,0]*n).astype(int),n-1),np.minimum((u[:,1]*m).astype(int),m-1)

def pair_dist(a,b,i,j):
    chord=np.linalg.norm(a["geo"][i]-b["geo"][j],axis=1)
    distance=2*EARTH*np.arcsin(np.clip(chord/2,0,1))
    dc=np.sqrt(np.mean((a["x"][i]-b["x"][j])**2,axis=1))
    return distance,dc

def support(groups,u):
    levels={}
    for level in ("within","among"):
        hist=np.zeros((len(GEO_EDGES)-1,len(CLIM_EDGES)-1))
        counts=np.zeros_like(hist,dtype=np.int64)
        group_count=0;exact_groups=0;nonzero_climate_groups=0;pair_total=0
        means=np.zeros(3)
        for i,a in enumerate(groups):
            for j in ([i] if level=="within" else range(i+1,len(groups))):
                b=groups[j];same=i==j
                if same and a["n"]<2:continue
                pairs=a["n"]*(a["n"]-1)//2 if same else a["n"]*b["n"]
                ii,jj=indices(a["n"],b["n"],same,u)
                if same:assert (ii!=jj).all()
                dg,dc=pair_dist(a,b,ii,jj)
                assert np.isfinite(dg).all() and np.isfinite(dc).all()
                assert (dg>=0).all() and (dg<=20040).all()
                h,_,_=np.histogram2d(dg,dc,bins=[GEO_EDGES,CLIM_EDGES])
                assert h.sum()==len(ii)
                h=h/len(ii);hist+=h;counts+=h>0
                group_count+=1;exact_groups+=pairs<=EXACT_LIMIT;pair_total+=pairs
                nonzero_climate_groups+=bool(np.any(dc>1e-12))
                means+=np.array([dg.mean(),np.log1p(dg).mean(),dc.mean()])
        assert group_count>0
        levels[level]=dict(hist=hist/group_count,groups=group_count,cell_groups=counts,
                          exact=exact_groups,nonzero_climate_groups=nonzero_climate_groups,
                          pair_total=pair_total,means=means/group_count)
    return levels

def summary(groups,cohort):
    n=np.array([g["n"] for g in groups])
    records=np.array([g["records"] for g in groups])
    varies=np.stack([np.ptp(g["x"],axis=0)>1e-12 for g in groups])
    finite_rank=np.array([np.linalg.matrix_rank(g["x"]-g["x"].mean(0)) for g in groups])
    return dict(cohort=cohort,candidate_taxa=len(groups),records=int(records.sum()),
        distinct_taxon_locations=int(n.sum()),taxa_one_location=int((n==1).sum()),
        taxa_two_locations=int((n==2).sum()),taxa_multiple_locations=int((n>=2).sum()),
        taxa_nonconstant_climate=int(varies.any(1).sum()),taxa_rank5_climate=int((finite_rank==5).sum()),
        repeated_coordinate_records=int((records-n).sum()),
        median_locations=float(np.median(n)),median_records=float(np.median(records)),
        p10_locations=float(np.quantile(n,.1)),p90_locations=float(np.quantile(n,.9)),
        max_same_coordinate_climate_deviation=max(g["climate_dev"] for g in groups),
        **{"vary_"+axis:int(varies[:,j].sum()) for j,axis in enumerate(B.AXES)})

def selftest():
    u=qmc.Sobol(2,scramble=True,seed=BASE).random_base2(POWER)
    a,b=within_indices(21,u)
    assert (a!=b).all() and (a>=0).all() and (b<21).all()
    ii,jj=indices(3,3,True,u)
    assert list(zip(ii,jj))==[(0,1),(0,2),(1,2)]
    ii,jj=indices(2,3,False,u);assert len(ii)==6
    df=pd.DataFrame({"accepted_key":["a","a","a","b"],"latitude":[0.,0.,0.,0.],"longitude":[0.,0.,1.,180.],
        **{c:[1.,3.,5.,7.] for c in CLIM}})
    gg=locations(df)
    assert gg[0]["n"]==2 and gg[0]["records"]==3
    np.testing.assert_allclose(gg[0]["x"][0],2.)
    np.testing.assert_allclose(pair_dist(gg[0],gg[0],np.array([0]),np.array([1]))[0],np.pi*EARTH/180)
    s=support(gg,u)
    assert s["within"]["groups"]==1 and s["among"]["groups"]==1
    assert s["within"]["pair_total"]==1 and s["among"]["pair_total"]==2
    for v in s.values():np.testing.assert_allclose(v["hist"].sum(),1)
    print("PASS exact location collapsing, distinct endpoint sampling and histogram accounting",flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.source is not None and a.receipt is not None and a.out is not None
    d,prov=load_source(a.source,a.receipt,B.EXTRA)
    assert len(d)==EXPECTED[0] and d.accepted_key.nunique()==242
    roster=set(d.accepted_key)
    # Same fixed joint photo-equal within-taxon z units as V18,
    # but no climate/phenotype relationship uses observed trait values.
    _,mean,sd=B.prepare(d,"photo_equal")
    endpoints,_=trait_cohorts(a.source)
    cohort={"joint":d,**{k:v[v.accepted_key.isin(roster)] for k,v in endpoints.items()}}
    rows=[];dis=[];diagnostics=[]
    u=[qmc.Sobol(2,scramble=True,seed=BASE+k).random_base2(POWER) for k in (0,1)]
    for k,(name,n) in enumerate(zip(COHORTS,EXPECTED,strict=True)):
        df=cohort[name]
        assert len(df)==n and set(df.accepted_key)==roster
        gg=locations(df)
        rows.append(summary(gg,name))
        for g in gg:g["x"]=(g["x"]-mean[:5])/sd[:5]
        s1,s2=[support(gg,b) for b in u]
        for lev in ("within","among"):
            q=s1[lev];v=s2[lev]
            assert q["groups"]==v["groups"] and q["pair_total"]==v["pair_total"]
            if lev=="among":assert q["groups"]==242*241//2
            hh=(q["hist"]+v["hist"])/2
            for i,j in np.ndindex(hh.shape):
                dis.append(dict(cohort=name,level=lev,geo_lo_km=GEO_EDGES[i],geo_hi_km=GEO_EDGES[i+1],
                    climate_lo=CLIM_EDGES[j],climate_hi=CLIM_EDGES[j+1],
                    equal_group_mass=float(hh[i,j]),bank1_mass=float(q["hist"][i,j]),bank2_mass=float(v["hist"][i,j]),
                    bank1_groups=int(q["cell_groups"][i,j]),bank2_groups=int(v["cell_groups"][i,j])))
            diagnostics.append(dict(cohort=name,level=lev,groups=q["groups"],exact_groups=q["exact"],
                theoretical_distinct_location_pairs=q["pair_total"],
                observed_nonzero_climate_groups_bank1=q["nonzero_climate_groups"],
                observed_nonzero_climate_groups_bank2=v["nonzero_climate_groups"],
                histogram_l1_between_banks=float(abs(q["hist"]-v["hist"]).sum()),
                mean_distance_km=float((q["means"][0]+v["means"][0])/2),
                mean_log1p_distance=float((q["means"][1]+v["means"][1])/2),
                mean_climate_rms=float((q["means"][2]+v["means"][2])/2)))
        w=(s1["within"]["hist"]+s2["within"]["hist"])/2
        m=(s1["among"]["hist"]+s2["among"]["hist"])/2
        shared=(w>0)&(m>0)
        rows[-1].update(histogram_intersection=float(np.minimum(w,m).sum()),
            within_mass_in_shared_display_cells=float(w[shared].sum()),
            among_mass_in_shared_display_cells=float(m[shared].sum()))
        print("PASS",name,"all 242 taxa, exact distinct-location inventory and two-bank distance support",flush=True)
    a.out.mkdir(parents=True,exist_ok=False)
    for key,df in (("location_support",pd.DataFrame(rows)),("distance_support",pd.DataFrame(dis)),("integration_diagnostics",pd.DataFrame(diagnostics))):
        df.to_csv(a.out/(key+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="SUPPORT_AUDIT_COMPLETE",source=prov,
        candidate_taxa=242,cohorts=dict(zip(COHORTS,EXPECTED)),all_among_taxon_pairs=29161,
        within_rule="all distinct sampled coordinates within each taxon; no minimum record cutoff",
        coordinate_rule="exact reported coordinates, normalize antimeridian/poles only",
        climate_rule="mean climate covariate at identical coordinates, fixed V18 joint z units",
        integration="exact groups <=256 location pairs; otherwise two independently scrambled fixed Sobol banks of 512, equal pair mass per group",
        no_trait_relationship_fit=True,no_new_covariance_fit=True,no_model_selection=True,
        diagnostics_only=True,no_raw_export=True,
        limitations="Binned support mass is diagnostic only, not exact common continuous support or an analysis threshold. Sobol bank discrepancy diagnoses quadrature, not sample uncertainty. Observation eligibility is inherited; coordinates are not confirmed populations. No trait outcomes analyzed."
        ),indent=2)+"\n")
    for tag,df in (("LOCATION_SUPPORT",pd.DataFrame(rows)),("INTEGRATION_DIAGNOSTICS",pd.DataFrame(diagnostics)),("DISTANCE_SUPPORT",pd.DataFrame(dis))):
        print(tag+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+tag+"_END",flush=True)

if __name__=="__main__":main()
