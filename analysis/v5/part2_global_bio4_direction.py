"""Original BIO4 forward conditional frequency and common absolute climate tails.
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
OUT=A.ROOT/"part2_global_bio4_direction"
PREV=A.ROOT/"private/pr256_reference.zip"
PREV_SHA="58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9"
COV=A.ROOT/"private/pr255_reference.zip"
COV_SHA="4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c"
STEP,H_BIO=G.STEP,G.H
BIO=J.AXES.index("chelsa_bio04")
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

def analyze(meta,a,b,out,cut=None):
    x,z=a["x"],b["x"];w,v=a["w"],b["w"]
    if cut is None:cut=P.quantile(x,w)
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
            sr.update({label+"_mean":float(my),label+"_bio4_mean":float(mx),label+"_covariance":float(cov),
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

def reweight(a,continent):
    r=dict(a);w=a["w"].copy()
    _,codes=np.unique(continent,return_inverse=True)
    mass=np.bincount(codes,weights=w)
    positive=mass>0
    factor=np.divide(1.,mass,out=np.zeros_like(mass),where=positive)
    w*=factor[codes]/positive.sum()
    np.testing.assert_allclose(w.sum(),1.,atol=TOL)
    np.testing.assert_allclose(np.bincount(codes,weights=w)[positive],1./positive.sum(),atol=TOL)
    r["w"]=w
    return r

def full_arm(L,f,x,y,cut,r1,r3):
    a=arm(L,f,x,y,cut,r3)
    a["all_x"]=x
    a["continent"]=r1
    a["state"]=np.ravel_multi_index(a["labels"].T,(3,3,3))
    return a

def state_profile(a,threshold):
    result=[]
    for j,name in enumerate(J.STATES):
        sel=np.ones(len(a["w"]),bool) if j==0 else a["state"]==j-1
        sel&=a["w"]>0
        mass=float(a["w"][sel].sum());assert mass>0
        w=a["w"][sel]/mass;x=a["x"][sel]
        mean=float(w@x);variance=float(w@((x-mean)**2))
        q=P.quantile(x,w)
        result.append(dict(label=name,mass=mass,mean=mean,variance=variance,
            q05=q[0],q50=q[1],q95=q[2],
            low_tail=float(w[x<threshold[0]].sum()),high_tail=float(w[x>threshold[2]].sum())))
    assert len(result)==28
    return pd.DataFrame(result).set_index("label")

def endpoints(a):
    for j,t in enumerate(TRAITS):
        yield (t,"mean",a["y"][:,j])
        for k,l in enumerate(LEVELS):
            yield (t,l,(a["labels"][:,j]==k).astype(float))

def four(p,q,m0,m1,v0=None,v1=None):
    def calc(w,m,v):
        if v is None:return float(w@m)
        u=w@m
        return float(w@(v+(m-u)**2))
    vals=[calc(w,m,v) for w,m,v in ((p,m0,v0),(q,m0,v0),(p,m1,v1),(q,m1,v1))]
    nn,inn,ni,ii=vals
    comp=.5*((inn-nn)+(ii-ni))
    cond=.5*((ni-nn)+(ii-inn))
    np.testing.assert_allclose(comp+cond,ii-nn,atol=TOL)
    return dict(NN=nn,IN=inn,NI=ni,II=ii,composition=comp,conditional=cond,net=ii-nn)

def additions(meta,a,b,threshold,out):
    pa,pb=[state_profile(r,threshold) for r in (a,b)]
    key=dict(**meta)
    for j,name in enumerate(pa.index):
        row=dict(**key,label=name)
        for k,d in (("reference",pa),("target",pb)):
            row.update({k+"_"+v:float(d.loc[name,v]) for v in d})
        out["state_width"].append(row)
    p=pa.mass.to_numpy()[1:];q=pb.mass.to_numpy()[1:]
    u=pa["mean"].to_numpy()[1:];v=pb["mean"].to_numpy()[1:]
    vv=pa.variance.to_numpy()[1:];zz=pb.variance.to_numpy()[1:]
    cm=np.minimum(p,q);alpha=cm.sum();cm/=alpha
    f=four(p,q,u,v,vv,zz)
    np.testing.assert_allclose([f["NN"],f["II"]],[pa.loc["all","variance"],pb.loc["all","variance"]],atol=TOL)
    out["climate_mixture"].append(dict(**key,endpoint="variance",**f,trait_common_mass=alpha,
        reference_common=float(cm@vv),target_common=float(cm@zz)))
    for ep in ("mean","low_tail","high_tail"):
        f=four(p,q,pa[ep].to_numpy()[1:],pb[ep].to_numpy()[1:])
        np.testing.assert_allclose([f["NN"],f["II"]],[pa.loc["all",ep],pb.loc["all",ep]],atol=TOL)
        out["climate_mixture"].append(dict(**key,endpoint=ep,**f,trait_common_mass=alpha,
            reference_common=float(cm@pa[ep].to_numpy()[1:]),target_common=float(cm@pb[ep].to_numpy()[1:])))
    # Same-band standardization in smoothed absolute BIO4 coordinates.
    x,z=a["x"],b["x"];w,v=a["w"],b["w"]
    lo=int(np.floor(min(x.min(),z.min())/STEP))-int(np.ceil(4*H_BIO/STEP))-2
    hi=int(np.floor(max(x.max(),z.max())/STEP))+int(np.ceil(4*H_BIO/STEP))+3
    n=hi-lo;grid=np.arange(lo,hi)*STEP
    p,q=smooth(x,w,lo,n),smooth(z,v,lo,n);m=np.minimum(p,q)
    lab=climate_labels(grid,threshold)
    rawlab=[climate_labels(r["x"],threshold) for r in (a,b)]
    pp=np.bincount(rawlab[0],weights=w,minlength=3);qq=np.bincount(rawlab[1],weights=v,minlength=3)
    for (t,l,y0),(t1,l1,y1) in zip(endpoints(a),endpoints(b)):
        assert (t,l)==(t1,l1)
        y=smooth(x,w*y0,lo,n);zv=smooth(z,v*y1,lo,n)
        h=np.divide(y,p,out=np.zeros_like(p),where=p>0)
        g=np.divide(zv,q,out=np.zeros_like(q),where=q>0)
        rr=[];raw_cond=[]
        for k,band in enumerate(CLIMATES):
            sel=lab==k;mass=float(m[sel].sum())
            aa=float(m[sel]@h[sel]/mass) if mass>TOL else np.nan
            bb=float(m[sel]@g[sel]/mass) if mass>TOL else np.nan
            rr.append(bb-aa)
            out["shared_band"].append(dict(**key,trait=t,level=l,climate=band,
                reference_climate_mass=float(p[sel].sum()),target_climate_mass=float(q[sel].sum()),
                common_mass=mass,reference_mean=aa,target_mean=bb,delta=bb-aa))
        out["band_contrast"].append(dict(**key,trait=t,level=l,low_delta=rr[0],middle_delta=rr[1],
            high_delta=rr[2],high_minus_low=rr[2]-rr[0]))
        if np.all(pp>0) and np.all(qq>0):
            hn=np.bincount(rawlab[0],weights=w*y0,minlength=3)/pp
            ht=np.bincount(rawlab[1],weights=v*y1,minlength=3)/qq
            f=four(pp,qq,hn,ht)
            np.testing.assert_allclose([f["NN"],f["II"]],[w@y0,v@y1],atol=TOL)
            out["trait_mixture"].append(dict(**key,trait=t,level=l,status="complete",**f))
        else:
            out["trait_mixture"].append(dict(**key,trait=t,level=l,status="empty_band"))
    for armname,r in (("reference",a),("target",b)):
        w=r["w"];xx=r["all_x"];root=np.sqrt(w)
        X=np.column_stack((np.ones(len(w)),xx))
        Y=np.column_stack([y for _,_,y in endpoints(r)])
        bfit,_,rank,sv=np.linalg.lstsq(X*root[:,None],Y*root[:,None],rcond=None)
        cond=float(sv[0]/sv[-1]) if sv[-1]>0 else np.inf
        var=float(w@((r["x"]-w@r["x"])**2))
        for j,(t,l,y) in enumerate(endpoints(r)):
            slope=float(w@((r["x"]-w@r["x"])*(y-w@y))/var) if var>TOL else np.nan
            out["partial"].append(dict(**key,arm=armname,trait=t,level=l,marginal_bio4=slope,
                rank=int(rank),condition=cond,**{name:float(bfit[k,j]) if rank==6 and cond<1e6 else np.nan
                    for k,name in enumerate(("intercept",)+J.AXES)}))
        _,g=np.unique(r["continent"],return_inverse=True)
        mass=np.bincount(g,weights=w)
        sizes=np.bincount(g,weights=(w>0).astype(float))
        out["geo_support"].append(dict(**key,arm=armname,records=len(w),positive_records=int((w>0).sum()),
            positive_continents=int((mass>0).sum()),min_continent_records=int(sizes[mass>0].min()),
            min_continent_mass=float(mass[mass>0].min()),max_continent_mass=float(mass.max()),ess=float(1/(w@w))))

def compute(L0,L1,x0,x1,e0,e1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out):
    _,_,f0,f1=D.analog(B0,B1)
    for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        a,b=[full_arm(L,f,x,y,cut,ct,rr) for L,f,x,y,ct,rr in zip((L0,L1),fs,(x0,x1),(y0,y1),(r10,r11),(r30,r31))]
        threshold=P.quantile(a["x"],a["w"])
        for scenario,aa,bb in (("full",a,b),("continent_equal",reweight(a,r10),reweight(b,r11))):
            k=dict(**meta,adjustment=adjustment,scenario=scenario,retained_target_mass=1.)
            analyze(k,aa,bb,out,cut=threshold)
            additions(k,aa,bb,threshold,out)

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
    np.testing.assert_allclose(four(np.array([.5,.5]),np.array([.25,.75]),np.array([0.,2.]),np.array([1.,3.]))["net"],1.5,atol=TOL)
    ca=np.array(["a"]*250+["b"]*250)
    b=reweight(a,ca);np.testing.assert_allclose([b["w"][:250].sum(),b["w"][250:].sum()],[.5,.5],atol=TOL)
    a["all_x"]=rng.normal(size=(len(x),5));a["all_x"][:,BIO]=x
    a["state"]=np.ravel_multi_index(a["labels"].T,(3,3,3));a["continent"]=ca
    b={**a,"w":a["w"].copy()}
    extra={k:[] for k in ("state_width","climate_mixture","shared_band","band_contrast","trait_mixture","partial","geo_support")}
    additions({},a,b,P.quantile(x,w),extra)
    assert len(extra["state_width"])==28 and len(extra["partial"])==24
    np.testing.assert_allclose(pd.DataFrame(extra["climate_mixture"]).net,0,atol=TOL)
    np.testing.assert_allclose(pd.DataFrame(extra["shared_band"]).delta,0,atol=TOL)
    print("PASS BIO4 identical distributions, exact mixture, weighted state moments and continent balance",flush=True)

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
    assert hashlib.sha256(COV.read_bytes()).hexdigest()==COV_SHA
    with ZipFile(PREV) as z:
        assert z.testzip() is None
        m=pd.read_csv(z.open("masses.csv"),dtype={"region":str,"continent":str})
        old_d1=pd.read_csv(z.open("D1_replay.csv"),dtype={"region":str,"continent":str})
    with ZipFile(COV) as z:
        assert z.testzip() is None
        cov=pd.read_csv(z.open("covariance.csv"),dtype={"region":str,"continent":str})
    k=KEY+["adjustment"];errors={}
    m=m[m.kind=="state"]
    a=out["state_width"];a=a[a.scenario=="full"]
    assert len(a)==896
    q=a.merge(m[k+["label","reference_mass","target_mass"]],on=k+["label"],suffixes=("","_old"),validate="one_to_one")
    assert len(q)==896
    for arm in ("reference","target"):errors[arm+"_state_mass"]=float(np.max(abs(q[arm+"_mass"]-q[arm+"_mass_old"])))
    old=cov[(cov.kind=="state")&(cov.component=="total")&(cov.variable1=="chelsa_bio04")&(cov.variable2=="chelsa_bio04")]
    q=a.merge(old[k+["label","reference","target"]],on=k+["label"],validate="one_to_one");assert len(q)==896
    for arm in ("reference","target"):errors[arm+"_variance"]=float(np.max(abs(q[arm+"_variance"]-q[arm])))
    old=cov[(cov.kind=="summary")&(cov.label=="common_phenotype")&(cov.component=="total")&(cov.variable1=="chelsa_bio04")&(cov.variable2=="chelsa_bio04")]
    a=out["climate_mixture"];a=a[(a.scenario=="full")&(a.endpoint=="variance")]
    q=a.merge(old[k+["reference","target"]],on=k,validate="one_to_one");assert len(q)==32
    for arm in ("reference","target"):errors[arm+"_common_variance"]=float(np.max(abs(q[arm+"_common"]-q[arm])))
    j=out["D1_replay"].merge(old_d1,on=KEY,suffixes=("","_old"),validate="one_to_one");assert len(j)==16
    for col in REPLAY:errors["D1_"+col]=float(np.max(abs(j[col]-j[col+"_old"])))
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
    total=0;out={k:[] for k in ('strata','transport','slopes','native_scale','thresholds','state_width','climate_mixture','shared_band','band_contrast','trait_mixture','partial','geo_support')};replays=[]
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
    assert sizes==dict(strata=1728,transport=4608,slopes=192,native_scale=10,thresholds=64,state_width=1792,climate_mixture=256,shared_band=2304,band_contrast=768,trait_mixture=768,partial=1536,geo_support=128,D1_replay=16),sizes
    errors=verify(out)
    for name,tab in out.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","region3_code","region1_code"}
        tab.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows=sizes,PR256_SHA256=PREV_SHA,
        PR255_SHA256=COV_SHA,PR255_PR256_replay_errors=errors,aggregate_only=True,no_causal_inference=True,trait_categories_fixed=True,
        support_floor=1e-4,climate_bandwidth=H_BIO,climate_step=STEP,continent_equal_is_fixed_mass_sensitivity=True,no_regional_eligibility_filter=True),indent=2,allow_nan=False)+"\n")
    print(out["transport"][(out["transport"].trait=="chroma")&(out["transport"].functional=="full")&
        (out["transport"].floor=="represented")&(out["transport"].adjustment=="common_availability")&
        (out["transport"].comparison=="introduced_vs_native")].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
