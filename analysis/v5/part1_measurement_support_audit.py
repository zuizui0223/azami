"""Measurement-support audit on the authenticated S1 observation archive.

No new photos, biological measurements, phenotype model fits, or inference of
calibrated measurement error. The archive is one row per observation; counts,
MADs and identifiers are checked rather than assumed. A lightness sensitivity
is NOT illumination calibration. All exported outputs are aggregate only.
"""
import argparse,json,re,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import phenotype_probability_field as F
from analysis.v5.part1_grid_free_sections import MAP
from analysis.v5.part1_section_integration import resolve

TRAITS=tuple(B.PHENOTYPE)
CLIM=tuple(B.CLIMATE+B.EXTRA)
AXES=tuple(B.AXES)
LIGHT="corolla_lab_lightness"
SOURCE_N=313350
PAIRS=((0,1),(0,2),(1,2))
TN=("angle","chroma","outline")

def position(geo):
    u=F.unit(geo)
    return np.column_stack([u,abs(u[:,2]),u*u,u[:,0]*u[:,1],u[:,0]*u[:,2],u[:,1]*u[:,2]])

def centers(a,g,w):
    levels,iv=np.unique(g,return_inverse=True)
    mass=np.bincount(iv,weights=w)
    mu=np.column_stack([np.bincount(iv,weights=w*a[:,j])/mass for j in range(a.shape[1])])
    return mu,mass,iv,levels

def center(a,w):
    return a-np.average(a,axis=0,weights=w)

def cov(a,w):
    z=center(a,w)
    return (z*w[:,None]).T@z/w.sum()

def residual(y,x,w):
    a=center(x,w);b=center(y,w);sw=np.sqrt(w)
    coef,_,rank,_=np.linalg.lstsq(a*sw[:,None],b*sw[:,None],rcond=1e-9)
    return b-a@coef,coef,int(rank)

def var_rows(y,w,meta):
    c=cov(y,w);sd=np.sqrt(np.maximum(c.diagonal(),0))
    out=[]
    for i,name in enumerate(TN):
        out.append(dict(**meta,endpoint=name,metric="variance",value=float(c[i,i])))
    out.append(dict(**meta,endpoint="joint",metric="trace",value=float(np.trace(c))))
    for i,j in PAIRS:
        out.append(dict(**meta,endpoint=TN[i]+"_x_"+TN[j],metric="covariance",value=float(c[i,j])))
        out.append(dict(**meta,endpoint=TN[i]+"_x_"+TN[j],metric="correlation",
            value=float(c[i,j]/(sd[i]*sd[j])) if sd[i]*sd[j]>1e-15 else np.nan))
    return out

def weight(g,mode):
    n=np.bincount(g)
    return np.ones(len(g)) if mode=="record" else 1/n[g]

def rows_by_level(a,g,w,sections):
    # a contains responses and predictors on a fixed observation cohort.
    gm,mass,iv,lev=centers(a,g,w)
    yield "within_taxon",a-gm[iv],w
    yield "among_taxa",gm,mass
    if sections is not None:
        known=sections[lev]!="unmapped"
        if known.sum()>=15:
            gm2=gm[known];mw=mass[known]
            s,_,si,_=centers(gm2,sections[lev][known],mw)
            yield "among_taxa_within_section",gm2-s[si],mw

def availability(d,g,x,z,geo,sections):
    labels=(*TN,"joint")
    q=np.column_stack([d[t+"__eligible"].eq(True).to_numpy()&np.isfinite(d[t].to_numpy(float)) for t in TRAITS])
    q[:,0]&=d[TRAITS[0]].between(0,180).to_numpy()
    y=np.column_stack([q,q.all(1)]).astype(float)
    rows=[];summary=[]
    for mode in ("equal_taxon","record"):
        w=weight(g,mode)
        summary.extend(dict(weight=mode,endpoint=k,records=len(d),taxa=len(np.unique(g)),eligible=int(y[:,j].sum()),
            fraction=float(np.average(y[:,j],weights=w))) for j,k in enumerate(labels))
        a=np.column_stack([y,x,z])
        for level,b,ww in rows_by_level(a,g,w,sections):
            for spec,design in (("climate_only",b[:,4:9]),("climate_and_geography",b[:,4:])):
                _,coef,rank=residual(b[:,:4],design,ww)
                for i,axis in enumerate(AXES):
                    for j,k in enumerate(labels):
                        rows.append(dict(weight=mode,level=level,model=spec,axis=axis,endpoint=k,
                            probability_slope=float(coef[i,j]),rank=rank,support=len(b)))
    return summary,rows

def covariance_sensitivity(d,g,x,z,sections,scale):
    # The common sample retains all eligible traits. L* available on same
    # sample if source receipt is correct; compare identical complete records.
    y=d[list(TRAITS)].to_numpy(float)
    y=(y-scale[0])/scale[1]
    L=d[LIGHT].to_numpy(float)
    ok=np.isfinite(L)&d[LIGHT+"__eligible"].eq(True).to_numpy()
    rows=[];climate=[];coverage=[]
    for mode in ("equal_taxon","record"):
        for scope,sel in (("all_joint",np.ones(len(g),bool)),("joint_lightness",ok)):
            if not sel.any():continue
            gg=g[sel];w=weight(gg,mode);yy=y[sel]
            A=np.column_stack([yy,x[sel],z[sel],L[sel] if scope=="joint_lightness" else np.zeros(sel.sum())])
            coverage.append(dict(weight=mode,scope=scope,records=len(gg),taxa=len(np.unique(gg))))
            for lev,a,ww in rows_by_level(A,gg,w,sections):
                base=a[:,:3]
                p=a[:,3:8];geo=a[:,8:-1];l=a[:,-1:]
                specs=[("unadjusted",None),("climate_geography",np.column_stack([p,geo]))]
                if scope=="joint_lightness":
                    specs.extend([("lightness_only",l),("climate_geography_lightness",np.column_stack([p,geo,l]))])
                for spec,design in specs:
                    e=base if design is None else residual(base,design,ww)[0]
                    meta=dict(weight=mode,scope=scope,level=lev,adjustment=spec,support=len(a))
                    rows.extend(var_rows(e,ww,meta))
                    if design is not None and spec.startswith("climate_geography"):
                        _,coef,rank=residual(base,design,ww)
                        for i,axis in enumerate(AXES):
                            for j,t in enumerate(TN):
                                climate.append(dict(**meta,axis=axis,trait=t,beta=float(coef[i,j]),rank=rank))
    return rows,climate,coverage

def inventory(d):
    # Schema and counts only; no values of identifiers or dates.
    pat=re.compile(r"(photo|head|camera|exif|tilt|view|observer|user_id|quality|date|time|_mad|_sd|sharp|blur|exposure|white_balance|lightness|orientation|outline|chroma)",re.I)
    rows=[dict(column=str(c),present=True,nonmissing=int(d[c].notna().sum()),dtype=str(d[c].dtype))
          for c in d.columns if pat.search(c)]
    checks={k:bool(k in d) for k in ("photo_id","user_id","n_photos_observation","n_heads_observation",
        "orientation_angle_degrees_mad","corolla_lab_chroma_mad","shape_aspect_ratio_mad")}
    checks["observation_ids_unique"]=bool(d.obs_id.is_unique)
    checks["repeat_photo_measurements_available_in_this_table"]=False
    return rows,checks

def support_sensitivity(d,g,x,z,sections,scale):
    """Use only exactly named count fields, if present; never proxy them
    with unrelated counts. One vs multiple supports cannot measure error.
    """
    candidates=("n_photos_observation","n_heads_observation",
        "orientation_angle_degrees_n_usable_heads","corolla_lab_chroma_n_usable_heads",
        "shape_aspect_ratio_n_usable_heads")
    values=d[list(TRAITS)].to_numpy(float)
    values=(values-scale[0])/scale[1]
    counts=[];results=[]
    for key in candidates:
        if key not in d:
            counts.append(dict(column=key,status="ABSENT"));continue
        v=pd.to_numeric(d[key],errors="coerce").to_numpy(float)
        for label,sel in (("one",v==1),("multiple",v>=2),("missing_or_zero",~np.isfinite(v)|(v<1))):
            counts.append(dict(column=key,status=label,records=int(sel.sum()),taxa=len(np.unique(g[sel]))))
            if sel.sum()<100 or len(np.unique(g[sel]))<15:continue
            a=np.column_stack([values[sel],x[sel],z[sel]])
            for mode in ("record","equal_taxon"):
                w=weight(g[sel],mode)
                for lev,b,ww in rows_by_level(a,g[sel],w,sections):
                    for spec,y in (("unadjusted",b[:,:3]),("climate_geography",residual(b[:,:3],b[:,3:],ww)[0])):
                        results.extend(var_rows(y,ww,dict(column=key,category=label,weight=mode,level=lev,adjustment=spec,support=len(b))))
    return counts,results

def self_test():
    rng=np.random.default_rng(7)
    g=np.repeat(np.arange(24),30);n=len(g)
    sec=np.array(["a"]*8+["b"]*8+["unmapped"]*8)
    geo=rng.uniform([-65,-170],[65,170],(n,2));x=rng.normal(size=(n,5));z=position(geo)
    d=pd.DataFrame(rng.normal(size=(n,3)),columns=TRAITS)
    d[TRAITS[0]]=90+d[TRAITS[0]]
    for t in TRAITS:d[t+"__eligible"]=True
    d[LIGHT]=rng.normal(size=n);d[LIGHT+"__eligible"]=True
    d["obs_id"]=np.arange(n).astype(str)
    d["n_photos_observation"]=np.tile([1,2],n//2)
    c,a=availability(d,g,x,z,geo,sec);assert len(c)==8 and all(r["fraction"]==1 for r in c)
    assert max(abs(r["probability_slope"]) for r in a)<1e-10
    s=(d[list(TRAITS)].mean().to_numpy(),d[list(TRAITS)].std(ddof=0).to_numpy())
    r,b,c=covariance_sensitivity(d,g,x,z,sec,s);assert len(r)>0 and len(b)>0
    count,res=support_sensitivity(d,g,x,z,sec,s);assert len(res)>0
    print("PASS availability, fixed-cohort covariance sensitivity and explicit support-field contracts",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    legacy,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(legacy),legacy.accepted_key.nunique())==(157822,242)
    d=pd.read_csv(a.source,dtype={"obs_id":str},low_memory=False)
    assert len(d)==SOURCE_N and d.obs_id.notna().all() and d.obs_id.is_unique
    inv,checks=inventory(d)
    raw_names=d[['accepted_key','taxon_name']].copy()
    q=np.isfinite(d[list(CLIM)+["latitude","longitude"]].to_numpy(float)).all(1)
    d=d.loc[q].reset_index(drop=True)
    assert d.latitude.between(-90,90).all() and d.longitude.between(-180,180).all()
    mask=np.isfinite(d[list(TRAITS)].to_numpy(float)).all(1)&d[TRAITS[0]].between(0,180).to_numpy()
    for t in TRAITS:mask&=d[t+"__eligible"].eq(True).to_numpy()
    joint=d.loc[mask].copy()
    assert (len(joint),joint.accepted_key.nunique())==(157822,242)
    table=pd.read_csv(MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    g,keys=pd.factorize(d.accepted_key,sort=True);assert np.all(g>=0)
    section=resolve(raw_names,list(keys),mp)
    _,mean,sd=B.prepare(legacy,"photo_equal")
    x=(d[list(CLIM)].to_numpy(float)-mean[:5])/sd[:5]
    geo=d[["latitude","longitude"]].to_numpy(float);z=position(geo)
    av,slopes=availability(d,g,x,z,geo,section)
    cv,cs,co=covariance_sensitivity(joint,g[mask],x[mask],z[mask],section,(mean[5:],sd[5:]))
    cnt,cr=support_sensitivity(joint,g[mask],x[mask],z[mask],section,(mean[5:],sd[5:]))
    # No identifiers, coordinates, individual records, or taxon names exported.
    frames={"measurement_schema":inv,"availability_summary":av,"availability_climate_slopes":slopes,
        "covariance_sensitivity":cv,"conditional_climate_slopes":cs,"covariance_coverage":co,
        "support_inventory":cnt,"support_covariance":cr}
    a.out.mkdir(parents=True,exist_ok=True)
    for name,rows in frames.items():
        df=pd.DataFrame(rows)
        df.to_csv(a.out/(name+".csv"),index=False)
        if name in ("measurement_schema","availability_summary","support_inventory","covariance_coverage"):
            print(name+"\n"+df.to_string(index=False),flush=True)
        elif name in ("availability_climate_slopes","conditional_climate_slopes") and len(df):
            print(name+"\n"+df[df.weight.eq("equal_taxon")].to_string(index=False),flush=True)
        elif name=="covariance_sensitivity":
            print(name+"\n"+df[(df.weight=="equal_taxon")&(df.metric=="correlation")].to_string(index=False),flush=True)
    print("archive_grain",checks,flush=True)
    receipt=dict(status="COMPLETE",source=prov,all_source_records=SOURCE_N,climate_complete_records=len(d),
        joint_records=len(joint),joint_taxa=242,archive_grain=checks,aggregate_only=True,
        no_independent_measurement_validation=True,lightness_not_calibrated_illumination=True,
        observational_eligibility_not_detection_probability=True,descriptive_no_p_values=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
