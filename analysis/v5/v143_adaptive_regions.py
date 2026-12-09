"""Outcome-blind nonoverlapping adaptive regional supports for R2.

Fixed top-down nested equal-area partition. The size of an observed region is
determined only by coordinates, record count and known observer replication.
No climate/trait values used to decide a split. No scale search.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import v143_equalarea_taxonomy as old
from analysis.v5 import v143_single_spatial_support as meta
from analysis.v4.s1_climate_trait_hypervolume import MIN_CELLS, MIN_PHOTOS, standardise_cells

ROOT_KM=128
MIN_KM=1
MIN_RECORDS=5
MIN_OBSERVERS=2
MAX_RADIUS_KM=100.
EARTH=6371.0088

def unit_xyz(lat,lon):
    p,l=np.deg2rad(lat),np.deg2rad(lon)
    return np.column_stack((np.cos(p)*np.cos(l),np.cos(p)*np.sin(l),np.sin(p)))

def representative(u):
    # Actual observed coordinate nearest the spherical mean; first sorted
    # record breaks exact ties. Avoid arithmetic longitude across the dateline.
    v=u.mean(axis=0)
    if np.linalg.norm(v)<1e-12:
        k=0
    else:
        k=int(np.argmax(u@v))
    r=float(np.max(2*EARTH*np.arcsin(np.clip(np.linalg.norm(u-u[k],axis=1)/2,0,1))))
    return k,r

def partitions(ix,iy,users,u):
    """Yield disjoint groups of row indices, projected side, representative and radius."""
    leaves=[]
    def enough(q):
        return len(q)>=MIN_RECORDS and len(np.unique(users[q][users[q]>=0]))>=MIN_OBSERVERS
    def split(q,side):
        if not enough(q):
            return
        local,r=representative(u[q]);k=int(q[local])
        if side>MIN_KM:
            half=side//2
            # Within a parent there are at most four occupied children.
            z=np.column_stack((ix[q]//half,iy[q]//half))
            _,inv=np.unique(z,axis=0,return_inverse=True)
            children=[q[inv==j] for j in range(int(inv.max())+1)]
            # Do not discard sparsely sampled children simply to get a finer
            # support, unless the geodesic radius safety cap forces a split.
            if r>MAX_RADIUS_KM or all(enough(ch) for ch in children):
                for ch in children:
                    split(ch,half)
                return
        if r<=MAX_RADIUS_KM:
            leaves.append((q,side,k,r))
    root=np.column_stack((ix//ROOT_KM,iy//ROOT_KM))
    _,inv=np.unique(root,axis=0,return_inverse=True)
    for j in range(int(inv.max())+1):
        split(np.flatnonzero(inv==j),ROOT_KM)
    if leaves:
        joined=np.concatenate([q for q,_,_,_ in leaves])
        assert len(joined)==len(np.unique(joined))
    return leaves

def evaluate(frame,names,output,private_table,bridge_output=None):
    selftest()
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    assert frame.obs_id.is_unique
    output=Path(output)
    output.mkdir(parents=True,exist_ok=False)
    # Stable ordering; all clustering below uses only these metadata.
    f=frame.sort_values(["accepted_key","obs_id"],kind="stable").reset_index(drop=True)
    m=meta.metadata(f)
    x,y=meta.project(m)
    ix,iy=meta.ids(x,y,1)
    u=unit_xyz(m.latitude.to_numpy(float),m.longitude.to_numpy(float))
    users=pd.factorize(m.user_id,sort=False)[0]
    assigned=np.full(len(f),-1,dtype=int)
    support=[]
    region_id=0
    for key,q in m.groupby("accepted_key",sort=True).indices.items():
        q=np.asarray(q,int)
        for leaf,side,center,radius in partitions(ix[q],iy[q],users[q],u[q]):
            j=q[leaf]
            assert (assigned[j]==-1).all()
            assigned[j]=region_id
            k=q[center]
            support.append(dict(region=region_id,accepted_key=key,n_photos=len(j),
                observers=len(np.unique(users[j][users[j]>=0])),side_km=side,
                radius_km=radius,latitude=float(m.latitude.iloc[k]),longitude=float(m.longitude.iloc[k])))
            region_id+=1
    assert support, "No adaptive regions satisfy fixed design"
    s=pd.DataFrame(support)
    assert int(s.n_photos.sum())==int((assigned>=0).sum())
    n=s.groupby("accepted_key").n_photos.agg(["size","sum"])
    q=n.index[(n["size"]>=MIN_CELLS)&(n["sum"]>=MIN_PHOTOS)]
    eligible=s.loc[s.accepted_key.isin(q)].copy()
    keep=eligible.region.to_numpy()
    use=np.isin(assigned,keep)
    assert int(use.sum())==int(eligible.n_photos.sum())
    def quant(a):
        return [float(v) for v in np.quantile(np.asarray(a,float),[0,.25,.5,.75,1])] if len(a) else []
    receipt=dict(status="ADAPTIVE_SUPPORT_COMPLETE" if len(eligible) else "ADAPTIVE_NO_SUPPORT",
        source_records=len(f),source_taxa=int(f.accepted_key.nunique()),
        records_with_known_observer=int(m.user_id.notna().sum()),regions_before_taxon_gate=len(s),
        records_before_taxon_gate=int(s.n_photos.sum()),taxa_before_taxon_gate=int(s.accepted_key.nunique()),
        eligible_regions=len(eligible),eligible_records=int(use.sum()),eligible_taxa=len(q),
        excluded_before_taxon_gate=int((assigned<0).sum()),
        excluded_by_taxon_gate=int((assigned>=0).sum()-use.sum()),
        side_km_quantiles=quant(eligible.side_km),radius_km_quantiles=quant(eligible.radius_km),
        records_per_region_quantiles=quant(eligible.n_photos),observers_per_region_quantiles=quant(eligible.observers),
        root_km=ROOT_KM,min_side_km=MIN_KM,max_geodesic_radius_km=MAX_RADIUS_KM,
        min_region_records=MIN_RECORDS,min_region_known_observers=MIN_OBSERVERS,
        min_taxon_regions=MIN_CELLS,min_taxon_records=MIN_PHOTOS,
        limitations="Observed sampled supports, not equal area or independent individuals. Sparse unsupported records excluded. No climate/phenotype values used in support. Region size and inclusion vary with observation density. Not a population census or a uniquely optimal scale.")
    (output/"support_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    rows=[]
    for side in [2**i for i in range(8)]:
        z=eligible.loc[eligible.side_km==side]
        rows.append(dict(side_km=side,regions=len(z),records=int(z.n_photos.sum())))
    pd.DataFrame(rows).to_csv(output/"adaptive_scale_summary.csv",index=False)
    print("ADAPTIVE_SUPPORT",json.dumps(receipt),flush=True)
    if not len(eligible):
        return
    # Only after support is frozen: same observations for both medians.
    w=f.loc[use,old.COLS].copy()
    w["region"]=assigned[use]
    c=w.groupby("region",sort=True)[old.COLS].median().reset_index()
    c=c.merge(eligible,on="region",validate="one_to_one").sort_values(["accepted_key","region"],kind="stable")
    assert len(c)==len(eligible)
    z,sc=standardise_cells(c,old.EXTRA)
    labels=old.section_labels(names,z.accepted_key.unique())
    z["section"]=z.accepted_key.map(labels)
    # Covariance runner consumes this only inside the private working directory.
    z[["accepted_key","latitude","longitude","section",*old.XC,*old.YC]].to_csv(private_table,index=False)
    (output/"standardization.json").write_text(json.dumps(sc,indent=2)+"\n")
    if bridge_output is not None:
        from analysis.v5.v143_kernel_bridge import evaluate_bridge
        evaluate_bridge(f,c,use,names,bridge_output,Path(private_table).parent)

def selftest():
    # Two replicated children within one root, each at a different fine cell.
    n=12
    ix=np.r_[np.zeros(6,int),np.full(6,2,int)];iy=np.zeros(n,int)
    u=unit_xyz(np.zeros(n),np.r_[np.zeros(6),np.full(6,.02)])
    users=np.tile([0,1],6)
    a=partitions(ix,iy,users,u)
    assert sorted((len(q),side) for q,side,_,_ in a)==[(6,1),(6,1)]
    # A sparse occupied child prevents an elective split, not an arbitrary drop.
    b=partitions(ix[:7],iy[:7],users[:7],u[:7])
    assert len(b)==1 and len(b[0][0])==7 and b[0][1]==4
    assert not partitions(ix,iy,np.full(n,-1),u)
    # Artificially remote points in one projected root force a split by radius;
    # no emitted region can violate the geodesic limit.
    u2=unit_xyz(np.zeros(n),np.r_[np.zeros(6),np.full(6,5.)])
    assert all(r<=MAX_RADIUS_KM for _,_,_,r in partitions(ix,iy,users,u2))
    # Longitude seam: nearby points are physically nearby.
    _,r=representative(unit_xyz(np.zeros(2),np.array([179.9,-179.9])))
    assert r<23
    print("PASS disjoint adaptive leaves, support thresholds, sparse child retention and geodesic cap",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args()
    selftest()
