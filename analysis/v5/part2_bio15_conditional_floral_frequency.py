"""Original BIO15 forward conditional frequency and common absolute climate tails.
Same source, weights and climate background as PR256; aggregate output only.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from analysis.v5 import part2_climate_direction_regional_contributions as P
J,H,A,C,G,D,S,T,R,F,N,U=P.J,P.H,P.A,P.C,P.G,P.D,P.S,P.T,P.R,P.F,P.N,P.U
V,Lattice,bounds=P.V,P.Lattice,P.bounds
BASE,SHA,KEY,REPLAY,TOL=P.BASE,P.SHA,P.KEY,P.REPLAY,P.TOL
OUT=A.ROOT/"part2_bio15_conditional_floral_frequency"
PREV=A.ROOT/"private/pr256_reference.zip"
PREV_SHA="58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9"
STEP,H_BIO=G.STEP,G.H
BIO=J.AXES.index("chelsa_bio15")
TRAITS=("chroma","angle","outline")
LEVELS=("low","middle","high")
CLIMATES=("low","middle","high")
FUN=("full","shared","excess","covariance")
EPS=1e-10

def dep(x,w,lo,n):
    a=x/STEP-lo;i=np.floor(a).astype(int);f=a-i
    assert i.min()>=0 and i.max()+1<n
    return np.bincount(i,weights=w*(1-f),minlength=n)+np.bincount(i+1,weights=w*f,minlength=n)

def smooth(x,w,lo,n):
    v=gaussian_filter1d(dep(x,w,lo,n),H_BIO/STEP,mode="constant",truncate=4.)
    np.testing.assert_allclose(v.sum(),w.sum(),atol=TOL,rtol=TOL)
    return v

def bounded(a,h,support):
    v=float(a[support]@h[support])
    b=a[~support]
    return v+np.minimum(b,0).sum(),v+np.maximum(b,0).sum()

def arm(L,f,x,y,cut,regions):
    z=float(np.sum(L.p*f));w=L.w*C.adjoint(L,f)/z
    np.testing.assert_allclose(w.sum(),1.,atol=TOL)
    return dict(x=x[:,BIO],y=y,w=w,labels=H.H.categories(y,cut),region=regions)

def retained(a):
    keep=a["region"]!="CAL"
    mass=float(a["w"][keep].sum())
    if mass<=TOL:return None,mass
    r={k:v[keep] for k,v in a.items()}
    r["w"]=r["w"]/mass
    return r,mass

def climate_labels(x,cut):
    return np.where(x<cut[0],0,np.where(x>cut[2],2,1))

def analyze(meta,a,b,out):
    x,z=a["x"],b["x"];w,v=a["w"],b["w"]
    cut=P.quantile(x,w)
    labs=[climate_labels(r["x"],cut) for r in (a,b)]
    lo=int(np.floor(min(x.min(),z.min())/STEP))-int(np.ceil(4*H_BIO/STEP))-2
    hi=int(np.floor(max(x.max(),z.max())/STEP))+int(np.ceil(4*H_BIO/STEP))+3
    n=hi-lo
    p,q=smooth(x,w,lo,n),smooth(z,v,lo,n);m=np.minimum(p,q);alpha=float(m.sum())
    fields={"full":q,"shared":m,"excess":q-m,"covariance":alpha*q-m}
    out["thresholds"].append(dict(**meta,q05=cut[0],q50=cut[1],q95=cut[2],alpha=alpha,
        reference_mass=1.,target_mass=1.,reference_low=float(w[labs[0]==0].sum()),
        reference_high=float(w[labs[0]==2].sum()),target_low=float(v[labs[1]==0].sum()),
        target_high=float(v[labs[1]==2].sum())))
    for j,t in enumerate(TRAITS):
        sr=dict(**meta,trait=t)
        for r,label in ((a,"reference"),(b,"target")):
            xx=r["x"];yy=r["y"][:,j];ww=r["w"]
            mx=ww@xx;my=ww@yy
            cov=ww@((xx-mx)*(yy-my));var=ww@((xx-mx)**2)
            sr.update({label+"_mean":float(my),label+"_bio15_mean":float(mx),label+"_covariance":float(cov),
                label+"_slope":float(cov/var) if var>TOL else np.nan})
        # Common-mass mean differences do not require prediction outside support.
        ny=smooth(x,w*a["y"][:,j],lo,n);iy=smooth(z,v*b["y"][:,j],lo,n)
        hn=np.divide(ny,p,out=np.zeros_like(p),where=p>0)
        ht=np.divide(iy,q,out=np.zeros_like(q),where=q>0)
        sr.update(common_reference_mean=float(m@hn/alpha) if alpha>TOL else np.nan,
            common_target_mean=float(m@ht/alpha) if alpha>TOL else np.nan,common_mass=alpha)
        out["slopes"].append(sr)
        for k,level in enumerate(LEVELS):
            e0=a["labels"][:,j]==k;e1=b["labels"][:,j]==k
            h0=smooth(x,w*e0,lo,n);h1=smooth(z,v*e1,lo,n)
            r0=np.divide(h0,p,out=np.zeros_like(p),where=p>0)
            r1=np.divide(h1,q,out=np.zeros_like(q),where=q>0)
            assert min(r0.min(),r1.min())>=-TOL and max(r0.max(),r1.max())<=1+TOL
            for c,climate in enumerate(CLIMATES):
                row=dict(**meta,trait=t,level=level,climate=climate)
                for r,flag,l,label in ((a,e0,labs[0],"reference"),(b,e1,labs[1],"target")):
                    hit=l==c;ww=r["w"];mass=float(ww[hit].sum());joint=float(ww[hit&flag].sum())
                    row.update({label+"_climate_mass":mass,label+"_joint_mass":joint,
                        label+"_conditional_frequency":joint/mass if mass>0 else np.nan})
                out["strata"].append(row)
            for floor in ("represented","positive"):
                ok=(p>0)&(p>=1e-4*p.max()) if floor=="represented" else p>0
                for fn,aa in fields.items():
                    lb,ub=bounded(aa,r0,ok);actual=float(aa@r1)
                    out["transport"].append(dict(**meta,trait=t,level=level,floor=floor,functional=fn,
                        actual=actual,predicted_lower=lb,predicted_upper=ub,
                        residual_lower=actual-ub,residual_upper=actual-lb,
                        supported_full_mass=float(q[ok].sum()),supported_shared_mass=float(m[ok].sum()),
                        supported_excess_mass=float((q-m)[ok].sum()),alpha=alpha))
            np.testing.assert_allclose([q@r1,p@r0],[v@e1,w@e0],atol=TOL,rtol=TOL)

def compute(L0,L1,x0,x1,e0,e1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out):
    _,_,f0,f1=D.analog(B0,B1)
    for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        a,b=[arm(L,f,x,y,cut,rr) for L,f,x,y,rr in zip((L0,L1),fs,(x0,x1),(y0,y1),(r30,r31))]
        analyze(dict(**meta,adjustment=adjustment,scenario="full",retained_target_mass=1.),a,b,out)
        if meta["comparison"]=="introduced_vs_native":
            r,mass=retained(b);assert r is not None
            analyze(dict(**meta,adjustment=adjustment,scenario="omit_CAL",retained_target_mass=mass),a,r,out)

def self_test():
    rng=np.random.default_rng(29);x=rng.normal(size=500);y=rng.normal(size=(500,3));w=rng.random(len(x));w/=w.sum()
    cut=np.quantile(y,[.2,.8],axis=0)
    a=dict(x=x,y=y,w=w,labels=H.H.categories(y,cut),region=np.where(np.arange(len(x))%10==0,"CAL","other"))
    out={k:[] for k in ("strata","transport","slopes","thresholds")}
    analyze({},a,a,out);d=pd.DataFrame(out["transport"])
    z=d[d.floor=="positive"];np.testing.assert_allclose(z[["residual_lower","residual_upper"]],0,atol=TOL)
    assert len(out["strata"])==27 and len(d)==72
    r,m=retained(a);np.testing.assert_allclose(r["w"].sum(),1,atol=TOL);assert 0<m<1
    lo,hi=bounded(np.array([.2,-.3,.4]),np.array([.2,.1,.9]),np.array([True,False,False]))
    np.testing.assert_allclose([lo,hi],[-.26,.44],atol=TOL)
    print("PASS identical joint, bounded signed coefficients, mass conservation and fixed-weight omission",flush=True)

def compare(meta,n,i,e,x,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3):
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float)
        q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        extent=bounds(np.vstack((e[n],e[i],p,q)))
        B0=Lattice(p,nbg._area_weight.to_numpy(float),extent).p
        B1=Lattice(q,ibg._area_weight.to_numpy(float),extent).p
        for mode in U.MODES:
            row=dict(**meta,background=bg,weight=mode)
            old=reference.loc[tuple(row[k] for k in KEY)]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent)
            L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY);assert err<TOL
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            compute(L0,L1,x[n],x[i],e[n],e[i],y[n],y[i],user[n],user[i],r1[n],r1[i],r3[n],r3[i],B0,B1,cut,row,out)
            del L0,L1
        del B0,B1


def species(sp,sn,si,x,t,env,wild,reference,out,replays):
    n,m=len(sn),len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));cut=np.quantile(y[:n],[.2,.8],axis=0)
    e,env=D.scale_annual(sn,si,env,x,t)
    v,sd,eigen,frac,b=J.pca(x)
    xx=np.vstack((x,t))
    raw=sn[list(J.AXES)].to_numpy(float);mu=raw.mean(0);scale=raw.std(0)
    np.testing.assert_allclose(xx,(pd.concat((sn,si))[list(J.AXES)].to_numpy(float)-mu)/scale,atol=TOL,rtol=0)
    np.testing.assert_allclose(xx@b[:3].T,e,atol=TOL,rtol=0)
    for k,name in enumerate(J.AXES):
        out["native_scale"].append(dict(species=sp,variable=name,native_mean=float(mu[k]),native_sd=float(scale[k])))
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    assert frame[["tdwg1","tdwg_level3_code"]].notna().all().all()
    r1=frame.tdwg1.astype(int).astype(str).to_numpy();r3=frame.tdwg_level3_code.astype(str).to_numpy()
    H.geocodes(r1,r3)
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,xx,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,xx,y,user,bn,bn,wn,wn,reference,out,replays,cut,r1,r3)
    print(sp,"directional climate regional attribution complete",flush=True)



def verify(out):
    assert hashlib.sha256(PREV.read_bytes()).hexdigest()==PREV_SHA
    with ZipFile(PREV) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open("direction.csv"),dtype={"region":str,"continent":str})
        m=pd.read_csv(z.open("masses.csv"),dtype={"region":str,"continent":str})
        old_d1=pd.read_csv(z.open("D1_replay.csv"),dtype={"region":str,"continent":str})
    k=KEY+["adjustment"]
    d=d[(d.variable=="chelsa_bio15")&(d.kind=="summary")&(d.label=="unconditional")]
    q=out["thresholds"];q=q[q.scenario=="full"].merge(d,on=k,validate="one_to_one")
    assert len(q)==32
    errors={}
    for c,v in (("q05","reference_record_q05"),("q50","reference_record_q50"),("q95","reference_record_q95"),
                ("reference_low","reference_record_low_tail"),("reference_high","reference_record_high_tail"),
                ("target_low","target_record_low_tail"),("target_high","target_record_high_tail")):
        errors[c]=float(np.max(abs(q[c]-q[v])))
    # State masses from the original fixed native q20/q80 joint categories.
    m=m[(m.kind=="state")&(m.label!="all")].copy()
    for j,trait in enumerate(TRAITS):
        m[trait]=m.label.str.split(":").str[j]
    s=out["strata"];s=s[s.scenario=="full"]
    for t in TRAITS:
        expected=m.groupby(k+[t],sort=True)[["reference_mass","target_mass"]].sum().reset_index().rename(columns={t:"level"})
        got=s[s.trait==t].groupby(k+["level"],sort=True)[["reference_joint_mass","target_joint_mass"]].sum().reset_index()
        q=got.merge(expected,on=k+["level"],validate="one_to_one");assert len(q)==96
        for a in ("reference","target"):errors[t+"_"+a]=float(np.max(abs(q[a+"_joint_mass"]-q[a+"_mass"])))
    j=out["D1_replay"].merge(old_d1,on=KEY,suffixes=("","_old"),validate="one_to_one");assert len(j)==16
    for c in REPLAY:errors["D1_"+c]=float(np.max(abs(j[c]-j[c+"_old"])))
    assert max(errors.values())<TOL,errors
    return errors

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
    total=0;out={k:[] for k in ('strata','transport','slopes','native_scale','thresholds')};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays)
    assert total==161089





    out={k:pd.DataFrame(v) for k,v in out.items()}
    out["D1_replay"]=pd.DataFrame(replays)
    sizes={k:len(v) for k,v in out.items()}
    assert sizes==dict(strata=1296,transport=3456,slopes=144,native_scale=10,thresholds=48,D1_replay=16),sizes
    errors=verify(out)
    for name,tab in out.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","region3_code","region1_code"}
        tab.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows=sizes,PR256_SHA256=PREV_SHA,
        PR256_replay_errors=errors,aggregate_only=True,no_causal_inference=True,trait_categories_fixed=True,
        support_floor=1e-4,climate_bandwidth=H_BIO,climate_step=STEP,omission_keeps_original_weights=True),indent=2,allow_nan=False)+"\n")
    print(out["transport"][(out["transport"].trait=="chroma")&(out["transport"].functional=="full")&
        (out["transport"].floor=="represented")&(out["transport"].adjustment=="common_availability")&
        (out["transport"].comparison=="introduced_vs_native")].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
