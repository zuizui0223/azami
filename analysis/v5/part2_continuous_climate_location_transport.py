"""Continuous recorded climate location and conditional phenotype transport.
Aggregate only, inside the existing original-data source restoration.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from analysis.v5 import part2_original_climate_geographic_attribution as P
from analysis.v5 import part2_continuous_original_climate_alignment as Q

A,D,N,T,F,R=P.A,P.D,P.N,P.T,P.F,P.R
OUT=A.ROOT/"continuous_climate_location_transport"
STEP,H,TOL=Q.STEP,Q.H,Q.TOL
SKEY=["species","background","adjustment","projection"]
AXES=P.AXES
PROJ=Q.PROJ

def close(a,b):np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def readzip(filename,sha,members):
    p=A.ROOT/"private"/filename
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with ZipFile(p) as z:
        assert z.testzip() is None
        rec=json.loads(z.read("receipt.json"))
        assert rec["status"]=="COMPLETE" and rec["source"]==161089
        return [pd.read_csv(z.open(n+".csv")) for n in members]

def joint(x,t,w,gx,gt):
    a=x/STEP-gx[0];b=t/STEP-gt[0]
    ix=np.floor(a).astype(int);it=np.floor(b).astype(int)
    fx=a-ix;ft=b-it
    assert min(ix.min(),it.min())>=0 and ix.max()+1<len(gx) and it.max()+1<len(gt)
    z=np.zeros((len(gx),len(gt)))
    for u in (0,1):
        for v in (0,1):
            k=(ix+u)*len(gt)+it+v
            z+=np.bincount(k,weights=w*(fx if u else 1-fx)*(ft if v else 1-ft),minlength=z.size).reshape(z.shape)
    z=gaussian_filter(z,H/STEP,mode="constant",truncate=4.)
    close(z.sum(),1.)
    assert z.min()>=0
    return z

def cond(a,den):
    return np.divide(a,den,out=np.zeros_like(a),where=den>0)

def tv(a,b):return float(.5*np.abs(a-b).sum())

def support(K):
    p=K.sum(0);ss=np.sum(K*K,axis=0)
    return p,cond(p*p,ss)

def meanvar(K,x,p):
    a=cond(K.T@x,p);v=cond(K.T@(x*x),p)-a*a
    assert np.min(v)>=-1e-7
    return a,v

def scalar(x):return float(x) if np.isfinite(x) else None

def one(meta,x,z,t,y,w,v,oldsum,oldcur,origsum,origcur,bio,out):
    gx,gt=Q.grid_for(x,z),Q.grid_for(t,y)
    xx,tt=gx*STEP,gt*STEP
    kt=Q.kernel(t,gt)*w[:,None];ku=Q.kernel(y,gt)*v[:,None]
    f,gess=support(kt);g,hess=support(ku)
    kx=Q.kernel(x,gx)*w[:,None];kz=Q.kernel(z,gx)*v[:,None]
    p,essx=support(kx);q,essz=support(kz)
    a=joint(x,t,w,gx,gt);b=joint(z,y,v,gx,gt)
    close(a.sum(0),f);close(b.sum(0),g);close(a.sum(1),p);close(b.sum(1),q)
    hn=cond(a,p[:,None]);hi=cond(b,q[:,None])
    close(hn[p>0].sum(1),1.);close(hi[q>0].sum(1),1.)
    close(p@hn,f);close(q@hi,g)
    # Conditional climate mean/variance at original recorded X, not latent lattice variance.
    mu0,va0=meanvar(kt,x,f);mu1,va1=meanvar(ku,z,g)
    close(xx@a,f*mu0);close(xx@b,g*mu1)
    close(tt@f,w@t);close(tt@g,v@y)
    m=np.minimum(f,g);alpha=float(m.sum());assert alpha>0
    wt=m/alpha
    tc=(gess>=20)&(hess>=20)&(m>0)
    key=tuple(meta[k] for k in SKEY)
    os=oldsum.loc[key];oc=oldcur.loc[key].sort_values("trait_native_SD")
    close(alpha,os.common_mass);close(m[tc].sum()/alpha,os.curve_display_common_mass)
    close(tt[tc],oc.trait_native_SD);close(f[tc]/STEP,oc.native_density);close(g[tc]/STEP,oc.introduced_density)
    close(gess[tc],oc.native_record_ESS);close(hess[tc],oc.introduced_record_ESS)
    axis=meta["climate_axis"]
    vs=origsum.loc[key+(axis,"total")]
    vc=origcur.loc[key+(axis,"total")].sort_values("trait_native_SD")
    close([wt@va0,wt@va1],[vs.mean_native,vs.mean_introduced])
    close(va0[tc],vc.reference);close(va1[tc],vc.target)
    # Continuous trait signed gain/loss regions; no morph class.
    dd=g-f;gain=dd>TOL*m;loss=dd<-TOL*m
    close([wt[gain].sum(),wt[loss].sum()],[os.common_density_gain_mass,os.common_density_loss_mass])
    delta=mu1-mu0;dw=m[tc]/m[tc].sum();rel=dd[tc]/(f[tc]+g[tc])
    def group(mask):
        return float(wt[mask]@delta[mask]/wt[mask].sum()) if wt[mask].sum()>0 else None
    # Forward trait conditionals under same climate mass and range-specific excess.
    cm=np.minimum(p,q);beta=float(cm.sum());assert beta>0
    ncommon=cm@hn/beta;icommon=cm@hi/beta
    shared=beta*(icommon-ncommon);excess=(q-cm)@hi-(p-cm)@hn
    close(shared+excess,dd)
    close(shared.sum(),0);close(excess.sum(),0)
    fulltv=tv(f,g)
    # Include positive differences outside the common trait support in TV identity.
    event=dd>0
    close(dd[event].sum(),fulltv)
    close(shared[event].sum()+excess[event].sum(),fulltv)
    common_shift=float(tt@(icommon-ncommon))
    climate_c=(essx>=20)&(essz>=20)&(cm>0)
    if axis=="chelsa_bio15":
        row=bio.loc[key]
        close([beta,tt@ncommon,tt@icommon,w@t,v@y,w@x,v@z],
              [row.common_mass,row.common_reference_mean,row.common_target_mean,row.reference_mean,row.target_mean,row.reference_bio15_mean,row.target_bio15_mean])
    out["summary"].append(dict(**meta,trait_common_mass=alpha,climate_common_mass=beta,
        display_trait_mass=float(wt[tc].sum()),display_climate_mass=float(cm[climate_c].sum()/beta),
        raw_native_climate_mean=float(w@x),raw_introduced_climate_mean=float(v@z),
        mean_climate_shift=float(v@z-w@x),common_trait_climate_mean_shift=float(wt@delta),
        climate_mean_shift_gain=group(gain),climate_mean_shift_loss=group(loss),
        density_climate_location_r=scalar(Q.wcorr(dw,rel,delta[tc])),
        native_trait_mean=float(tt@f),introduced_trait_mean=float(tt@g),
        common_climate_native_trait_mean=float(tt@ncommon),common_climate_intro_trait_mean=float(tt@icommon),
        common_climate_trait_mean_shift=common_shift,trait_TV=fulltv,
        common_climate_trait_TV=tv(ncommon,icommon),
        common_mean_conditional_trait_TV=float(cm@(.5*np.abs(hi-hn).sum(1))/beta),
        shared_gain_signed=float(shared[event].sum()),excess_gain_signed=float(excess[event].sum()),
        shared_trait_mean_contribution=float(tt@shared),excess_trait_mean_contribution=float(tt@excess)))
    for name,ok in (("positive",p>0),("represented",(p>0)&(p>=1e-4*p.max()))):
        pred=q[ok]@hn[ok];actual=q[ok]@hi[ok]
        known=float(q[ok].sum());missing=max(0.,1-known)
        close(pred.sum(),known);close(actual.sum(),known)
        lower=float(np.maximum(pred-g,0).sum())
        upper=min(1.,lower+missing)
        assert 0<=lower<=upper+TOL
        out["transport"].append(dict(**meta,floor=name,supported_mass=known,missing_mass=missing,
            residual_TV_lower=lower,residual_TV_upper=upper,
            supported_only_TV=tv(pred/known,actual/known) if known>0 else None,
            supported_prediction_mean=float(tt@pred/known) if known>0 else None,
            supported_actual_mean=float(tt@actual/known) if known>0 else None,
            actual_gain_mass=float(g[event].sum()),
            predicted_gain_lower=float(pred[event].sum()),predicted_gain_upper=float(min(1.,pred[event].sum()+missing)),
            gain_residual_lower=float(g[event].sum()-pred[event].sum()-missing),
            gain_residual_upper=float(g[event].sum()-pred[event].sum())))
    for k in np.flatnonzero(tc):
        out["trait_curves"].append(dict(**meta,trait_native_SD=float(tt[k]),native_density=float(f[k]/STEP),
            introduced_density=float(g[k]/STEP),native_record_ESS=float(gess[k]),introduced_record_ESS=float(hess[k]),
            native_climate_mean=float(mu0[k]),introduced_climate_mean=float(mu1[k]),mean_delta=float(delta[k])))
    t0=hn@tt;t1=hi@tt
    for k in np.flatnonzero(climate_c):
        out["climate_curves"].append(dict(**meta,climate_native_SD=float(xx[k]),native_climate_density=float(p[k]/STEP),
            introduced_climate_density=float(q[k]/STEP),native_record_ESS=float(essx[k]),introduced_record_ESS=float(essz[k]),
            native_trait_mean=float(t0[k]),introduced_trait_mean=float(t1[k]),mean_delta=float(t1[k]-t0[k])))

def species(sp,sn,si,x,t,env,wild,oldsum,oldcur,origsum,origcur,bio,out):
    n,m=len(sn),len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    e,env=D.scale_annual(sn,si,env,x,t)
    def run(bg,adj,w,v):
        meta=dict(species=sp,background=bg,adjustment=adj,weight="record")
        for j,tr in enumerate(PROJ):
            for k,axis in enumerate(AXES):
                one(dict(**meta,projection=tr,climate_axis=axis),x[:,k],t[:,k],y[:,j],z[:,j],w,v,oldsum,oldcur,origsum,origcur,bio,out)
        print(sp,bg,adj,"continuous forward/inverse complete",flush=True)
    run("none","raw_coordinates",np.ones(n)/n,np.ones(m)/m)
    bn=env.loc[env._range.eq("native")];bi=env.loc[env._range.eq("introduced")]
    wn=wild.loc[wild.range_state.eq("native")];wi=wild.loc[wild.range_state.eq("introduced")]
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float);q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        ext=P.bounds(np.vstack((e,p,q)))
        L0=P.Lattice(e[:n],np.ones(n)/n,ext);L1=P.Lattice(e[n:],np.ones(m)/m,ext)
        B0=P.Lattice(p,nbg._area_weight.to_numpy(float),ext).p
        B1=P.Lattice(q,ibg._area_weight.to_numpy(float),ext).p
        _,_,f0,f1=D.analog(B0,B1)
        coords=[np.arange(lo,hi)*P.G.STEP for lo,hi in zip(L0.lo,L0.hi)]
        os=oldsum.loc[(sp,bg,"common_availability","chroma")]
        close([(L0.p*f0).sum(),(L1.p*f1).sum()],[os.reference_retained_mass,os.target_retained_mass])
        w=P.H.record_moments(L0,f0,coords)[0];v=P.H.record_moments(L1,f1,coords)[0]
        run(bg,"common_availability",w,v)

def selftest():
    rng=np.random.default_rng(39);n=95
    x=rng.normal(size=n);t=rng.normal(size=n);w=rng.random(n);w/=w.sum()
    gx=Q.grid_for(x,x);gt=Q.grid_for(t,t)
    a=joint(x,t,w,gx,gt);K=Q.kernel(t,gt)*w[:,None]
    p=Q.kernel(x,gx).T@w
    close(a,Q.kernel(x,gx).T@K)
    close(a.sum(0),K.sum(0));close(a.sum(1),p)
    close((gx*STEP)@a,K.T@x)
    h=cond(a,p[:,None]);close(p@h,a.sum(0))
    # Conservative total-variation bounds for missing mass, arbitrary allocations.
    for _ in range(100):
        actual=rng.dirichlet(np.ones(9));known=rng.dirichlet(np.ones(9))*.7
        lo=np.maximum(known-actual,0).sum()
        pred=known+.3*rng.dirichlet(np.ones(9))
        assert lo-TOL<=tv(pred,actual)<=min(1.,lo+.3)+TOL
    print("PASS exact two-dimensional KDE marginal and mean identities, missing-mass TV bounds",flush=True)

def main():
    oldsum,oldcur=readzip("continuous_geographic_reference.zip","b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e",["summary","scalar_curves"])
    origsum,origcur=readzip("continuous_original_reference.zip","871c87a6601f1ec02fabc24f4f1d7cb788c1b663a20c3515b13f3d7d8c492375",["summary","curves"])
    bio,=readzip("bio15_frequency_reference.zip","4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9",["slopes"])
    assert (len(oldsum),len(oldcur),len(origsum),len(origcur),len(bio))==(40,1189,648,25452,144)
    oldsum=oldsum.set_index(SKEY);oldcur=oldcur.set_index(SKEY)
    origsum=origsum.set_index(SKEY+["axis","component"]);origcur=origcur.set_index(SKEY+["axis","component"])
    bio=bio.query('weight=="record" and comparison=="introduced_vs_native" and scenario=="full" and (adjustment=="common_availability" or background=="buffer200km")').copy()
    bio.loc[bio.adjustment.eq("raw"),"background"]="none"
    bio.loc[bio.adjustment.eq("raw"),"adjustment"]="raw_coordinates"
    bio=bio.rename(columns={"trait":"projection"}).set_index(SKEY);assert len(bio)==18 and bio.index.is_unique
    # Original source assembly exactly as the successful preceding empirical analysis.
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    total=0;out={k:[] for k in ("summary","transport","trait_curves","climate_curves")}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,oldsum,oldcur,origsum,origcur,bio,out)
    assert total==161089 and len(out["summary"])==90 and len(out["transport"])==180
    assert len(out["trait_curves"])==707*5
    OUT.mkdir(parents=True,exist_ok=False)
    counts={}
    for name,rows in out.items():
        d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","tdwg1","tdwg_level3_code"}
        d.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows=counts,
        annual_only=True,record_only=True,hard_phenotype_classes=False,aggregate_only=True,display_ess=20,
        single_axis_climate_standardization=True,no_pvalues=True,no_causal_inference=True),indent=2)+"\n")
    print("CONTINUOUS_LOCATION_RECEIPT",json.dumps(counts),flush=True)
    s=pd.DataFrame(out["summary"])
    for _,r in s.iterrows():print("CONTINUOUS_LOCATION",r.to_json(),flush=True)
    for _,r in pd.DataFrame(out["transport"]).iterrows():print("CONTINUOUS_TRANSPORT",r.to_json(),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
