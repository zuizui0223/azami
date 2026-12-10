"""Exact nested geography/phenotype climate moments from the original lattice.
No geographic selection, individual niche interpretation or new fitted model.
"""
import hashlib
import json
import sys
from pathlib import Path
from itertools import product
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from analysis.v5 import part2_fixed_phenotype_state_niches as H

V,A,C,G,D,S,T,R,F,N,U=H.V,H.A,H.C,H.G,H.D,H.S,H.T,H.R,H.F,H.N,H.U
Lattice,bounds=H.Lattice,H.bounds
BASE,SHA,KEY,REPLAY,TOL=H.BASE,H.SHA,H.KEY,H.REPLAY,H.TOL
TRAITS,SUBS,LEVEL=H.TRAITS,H.SUBS,H.LEVEL
OUT=A.ROOT/"part2_phenotype_geographic_niche_hierarchy"
PR251=A.ROOT/"private/pr251_reference.zip"
PR251_SHA="678661afa97d0eae362dcc216ca4bb5e3afe7644c999cf33e0eb31c79cf42e94"

def adjoint(L,value):
    # Same linear operator as original C.adjoint, but signed moments must NOT
    # be clipped to [0,1].
    z=gaussian_filter(value,sigma=G.H/G.STEP,mode="constant",truncate=4.).ravel()
    out=np.zeros(len(L.w))
    for k,factor in L.parts:out+=z[k]*factor
    return out

def moments(L,f,coords):
    z=float(np.sum(L.p*f));assert z>0
    p=L.p*f/z
    mu,B=V.moments(p,coords)
    mass=L.w*adjoint(L,f)/z
    assert mass.min()>=-TOL
    mass=np.maximum(mass,0.)
    # Center by full lattice mean for numerical stability.
    first=[];second=np.zeros(len(L.w))
    for j,x in enumerate(coords):
        shape=[1]*len(coords);shape[j]=len(x)
        v=(x-mu[j]).reshape(shape)
        first.append(L.w*adjoint(L,f*v)/z)
        second+=L.w*adjoint(L,f*v*v)/z
    first=np.column_stack(first)
    np.testing.assert_allclose([mass.sum(),second.sum()],[1.,B],atol=TOL,rtol=TOL)
    np.testing.assert_allclose(first.sum(0),0.,atol=TOL,rtol=0)
    assert np.max(np.abs(first[mass==0]),initial=0.)<TOL
    assert np.max(np.abs(second[mass==0]),initial=0.)<TOL
    return dict(mass=mass,first=first,second=second,breadth=B,z=z,mu=mu)

def sum_by(v,c,k):
    if v.ndim==1:return np.bincount(c,weights=v,minlength=k)
    return np.column_stack([sum_by(v[:,j],c,k) for j in range(v.shape[1])])

def centroid_norm(m,b):
    return np.divide(np.sum(b*b,axis=-1),m,out=np.zeros_like(m),where=m>0)

def partition(a,lab,k,geo):
    m,b,c=a["mass"],a["first"],a["second"]
    _,g=np.unique(geo,return_inverse=True);ng=int(g.max())+1
    code=lab*ng+g
    p=sum_by(m,lab,k)
    bt=sum_by(b,lab,k)
    cs=sum_by(c,lab,k)
    rec=sum_by(centroid_norm(m,b),lab,k)
    gm=sum_by(m,code,k*ng).reshape(k,ng)
    gb=sum_by(b,code,k*ng).reshape(k,ng,3)
    gt=centroid_norm(gm,gb)
    tc=centroid_norm(p,bt)
    gc=centroid_norm(gm.sum(0),gb.sum(0))
    raw=np.column_stack((cs-rec,rec-gt.sum(1),gt.sum(1)-tc))
    assert raw.min()>=-TOL
    raw=np.maximum(raw,0.)
    cond=np.divide(raw,p[:,None],out=np.full_like(raw,np.nan),where=p[:,None]>0)
    total=cs-tc
    np.testing.assert_allclose(raw.sum(1),total,atol=TOL,rtol=TOL)
    n1=tc.sum();n2=gc.sum()
    gf=gt.sum()-n2
    np.testing.assert_allclose(raw.sum()+n1,a["breadth"],atol=TOL,rtol=TOL)
    np.testing.assert_allclose(raw[:,:2].sum()+gf+n2,a["breadth"],atol=TOL,rtol=TOL)
    assert gf>=-TOL
    return dict(p=p,cond=cond,total=np.divide(total,p,out=np.full_like(p,np.nan),where=p>0),
        region_count=(gm>0).sum(1),components=raw.sum(0),between_phenotype=n1,
        geography_first_phenotype=max(0.,gf),geography_first_region=n2,regions=ng)

def compute(L0,L1,y0,y1,g0,g1,B0,B1,cut):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    _,_,f0,f1=D.analog(B0,B1)
    lab0,lab1=H.categories(y0,cut),H.categories(y1,cut)
    out=[];detail=[]
    for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        arms=[moments(L,f,coords) for L,f in zip((L0,L1),fs)]
        for gi,scale in enumerate(("TDWG1","TDWG3")):
            for sub in SUBS:
                name="+".join(TRAITS[j] for j in sub);k=3**len(sub)
                labs=[np.ravel_multi_index(v[:,list(sub)].T,(3,)*len(sub)) for v in (lab0,lab1)]
                a,b=[partition(a,l,k,geo[:,gi]) for a,l,geo in zip(arms,labs,(g0,g1))]
                m=np.minimum(a["p"],b["p"]);alpha=float(m.sum())
                common=m/alpha if alpha>0 else m
                both=m>0
                diff=b["cond"][both]-a["cond"][both]
                net=b["total"][both]-a["total"][both]
                weighted=common[both]@diff
                mean_net=float(common[both]@net)
                np.testing.assert_allclose(weighted.sum(),mean_net,atol=TOL,rtol=TOL)
                fields=dict(adjustment=adjustment,geography=scale,subset=name,states=k,trait_common_mass=alpha,
                    common_mean_conditional_breadth_delta=mean_net,
                    common_kernel_delta=float(weighted[0]),common_within_region_records_delta=float(weighted[1]),
                    common_among_region_centroids_delta=float(weighted[2]))
                for j,label in enumerate(("kernel","within_region_records","among_region_centroids")):
                    fields["common_positive_"+label+"_mass"]=float(common[both][diff[:,j]>0].sum())
                    fields["common_negative_"+label+"_mass"]=float(common[both][diff[:,j]<0].sum())
                for prefix,v,a0 in zip(("reference","target"),(a,b),arms):
                    fields.update({prefix+"_"+k:val for k,val in dict(
                        retained_mass=a0["z"],climate_breadth=a0["breadth"],regions=v["regions"],
                        kernel=float(v["components"][0]),within_region_records=float(v["components"][1]),
                        among_region_centroids_within_phenotype=float(v["components"][2]),
                        between_phenotype_centroids=float(v["between_phenotype"]),
                        geography_first_phenotype=float(v["geography_first_phenotype"]),
                        geography_first_region=float(v["geography_first_region"])).items()})
                out.append(fields)
                for i,state in enumerate(product(range(3),repeat=len(sub))):
                    row=dict(adjustment=adjustment,geography=scale,subset=name,state=":".join(LEVEL[j] for j in state),common_weight=float(common[i]))
                    for prefix,v in zip(("reference","target"),(a,b)):
                        row.update({prefix+"_"+k:val for k,val in dict(mass=float(v["p"][i]),region_count=int(v["region_count"][i]),
                            climate_breadth=float(v["total"][i]),kernel=float(v["cond"][i,0]),
                            within_region_records=float(v["cond"][i,1]),among_region_centroids=float(v["cond"][i,2])).items()})
                    detail.append(row)
    return out,detail

def self_test():
    rng=np.random.default_rng(92)
    e=rng.normal(size=(120,3));y=rng.normal(size=(120,3));w=rng.random(len(y));L=Lattice(e,w)
    cut=np.quantile(y,[.2,.8],axis=0);g=np.column_stack((np.arange(len(y))%2,np.arange(len(y))%4))
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L.lo,L.hi)]
    f=np.ones(L.shape);a=moments(L,f,coords);lab=H.categories(y,cut)[:,0];q=partition(a,lab,3,g[:,1])
    for j in range(3):
        direct=L.smooth(lab==j);mass=direct.sum();p=direct/mass
        np.testing.assert_allclose([mass,V.moments(p,coords)[1]],[q["p"][j],q["total"][j]],atol=TOL)
        # Direct lattice reconstruction of within-region conditional variance.
        v=0.
        for region in np.unique(g[:,1]):
            d=L.smooth((lab==j)&(g[:,1]==region));n=d.sum()
            if n>0:v+=n*V.moments(d/n,coords)[1]/mass
        np.testing.assert_allclose(v,q["cond"][j,:2].sum(),atol=TOL)
    o,s=compute(L,L,y,y,g,g,L.p,L.p,cut)
    assert len(o)==28 and len(s)==252
    for r in o:np.testing.assert_allclose([r["common_kernel_delta"],r["common_within_region_records_delta"],r["common_among_region_centroids_delta"]],0.,atol=TOL)
    print("PASS direct lattice moments, exact nested partition, two geography orders, identical reference",flush=True)

def compare(meta,n,i,e,y,user,bn,bi,wn,wi,reference,out,replays,states,cut,geo):
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        x=nbg[["pc0","pc1","pc2"]].to_numpy(float)
        z=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        extent=bounds(np.vstack((e[n],e[i],x,z)))
        B0=Lattice(x,nbg._area_weight.to_numpy(float),extent).p
        B1=Lattice(z,ibg._area_weight.to_numpy(float),extent).p
        for mode in U.MODES:
            row=dict(**meta,background=bg,weight=mode)
            key=tuple(row[k] for k in KEY)
            old=reference.loc[key]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent)
            L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY)
            assert err<TOL,"D1_REPLAY_MISMATCH"
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            result,details=compute(L0,L1,y[n],y[i],geo[n],geo[i],B0,B1,cut)
            out.extend(dict(**row,**a) for a in result)
            states.extend(dict(**row,**a) for a in details)
            del L0,L1
        del B0,B1

def species(sp,sn,si,x,t,env,wild,reference,out,replays,states):
    n=len(sn);m=len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));e,env=D.scale_annual(sn,si,env,x,t)
    cut=np.quantile(y[:n],[.2,.8],axis=0)
    frame=pd.concat((sn,si),ignore_index=True)
    assert frame[['tdwg1','tdwg_level3_code']].notna().all().all()
    geo=np.column_stack((frame.tdwg1.astype(int).astype(str),frame.tdwg_level3_code.astype(str)))
    assert frame.groupby('tdwg_level3_code').tdwg1.nunique().max()==1
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,y,user,bn,bi,wn,wi,reference,out,replays,states,cut,geo)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,y,user,bn,bn,wn,wn,reference,out,replays,states,cut,geo)
    print(sp,"phenotype-geographic hierarchy complete",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    assert hashlib.sha256(BASE.read_bytes()).hexdigest()==SHA
    with ZipFile(BASE) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"))
        old=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    assert r["cohort"]==161089 and len(old)==1188
    assert not old.duplicated(KEY).any()
    ref=old[old.scale.eq("all")].set_index(KEY)
    assert len(ref)==16 and ref.status.eq("descriptive").all()
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    total=0;out=[];replays=[];states=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays,states)
    assert total==161089


    d=pd.DataFrame(out);q=pd.DataFrame(replays);st=pd.DataFrame(states)
    assert len(d)==448 and len(st)==4032 and len(q)==16
    assert not d.duplicated(KEY+["subset","adjustment","geography"]).any()
    assert not st.duplicated(KEY+["subset","adjustment","geography","state"]).any()
    assert hashlib.sha256(PR251.read_bytes()).hexdigest()==PR251_SHA
    with ZipFile(PR251) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("metrics.csv"),dtype={"region":str,"continent":str})
        oldst=pd.read_csv(z.open("states.csv"),dtype={"region":str,"continent":str})
    k=KEY+["adjustment","subset"]
    j=d.merge(old,on=k,how="left",validate="many_to_one",suffixes=("","_old"),indicator=True)
    assert j._merge.eq("both").all()
    cols=("trait_common_mass","reference_retained_mass","target_retained_mass","reference_climate_breadth",
        "target_climate_breadth","common_mean_conditional_breadth_delta")
    err=max(float(np.max(np.abs(j[c]-j[c+"_old"]))) for c in cols)
    jj=st.merge(oldst,on=k+["state"],how="left",validate="many_to_one",suffixes=("","_old"),indicator=True)
    assert jj._merge.eq("both").all()
    cs2=("reference_mass","target_mass","common_weight","reference_climate_breadth","target_climate_breadth")
    serr=max(float(np.max(np.abs(jj[c]-jj[c+"_old"]))) for c in cs2)
    assert max(err,serr)<TOL,"PR251 moment replay"
    for name,v in (("metrics",d),("states",st),("D1_replay",q)):
        assert not set(v)&{"obs_id","user_id","latitude","longitude","coordinate","siteid","TDWG3_code","region_id"}
        v.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source=total,metric_rows=len(d),state_rows=len(st),D1_replay_rows=len(q),
        PR251_SHA256=PR251_SHA,PR251_metric_replay_max_error=err,PR251_state_replay_max_error=serr,
        max_D1_replay_error=float(q.max_abs_D1_replay_error.max()),aggregate_only=True,no_geographic_filter=True,
        kernel_component_is_computational=True,no_pvalues=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(d[(d.comparison=="introduced_vs_native")&(d.adjustment=="common_availability")&(d.subset=="chroma+angle+outline")][
        ["species","background","weight","geography","common_mean_conditional_breadth_delta","common_kernel_delta",
         "common_within_region_records_delta","common_among_region_centroids_delta"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
