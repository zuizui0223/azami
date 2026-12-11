"""Continuous original-variable climate breadth under the frozen PR253 trait measure.
Uses only the existing authorized source assembly. Aggregate outputs only.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
from itertools import combinations_with_replacement
import numpy as np
import pandas as pd
from analysis.v5 import part2_original_climate_geographic_attribution as P

A,D,N,T,F,R=P.A,P.D,P.N,P.T,P.F,P.R
OUT=A.ROOT/"continuous_original_climate_alignment"
OLD=A.ROOT/"private/continuous_geographic_reference.zip"
SHA="b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e"
PROJ=("chroma","angle","outline")
STEP=.25
H=.5
TOL=1e-8
MIN_ESS=20
COMP=P.COMP
AXES=P.AXES
PAIRS=tuple(combinations_with_replacement(range(5),2))
SKEY=["species","background","adjustment","projection"]

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def grid_for(y0,y1):
    base=np.floor(np.r_[y0,y1]/STEP).astype(int)
    pad=int(np.ceil(4*H/STEP))+1
    return np.arange(base.min()-pad,base.max()+pad+2)

def kernel(y,grid):
    pos=y/STEP;base=np.floor(pos).astype(int);frac=pos-base
    rad=int(4*H/STEP+.5);off=np.arange(-rad,rad+1)
    g=np.exp(-.5*(off/(H/STEP))**2);g/=g.sum()
    def lookup(k):
        return np.where(abs(k)<=rad,g[np.clip(k+rad,0,len(g)-1)],0.)
    d=grid[None,:]-base[:,None]
    K=(1-frac[:,None])*lookup(d)+frac[:,None]*lookup(d-1)
    close(K.sum(1),1.)
    return K

def energy(p,a):
    return np.einsum("ki,kj->kij",a,np.divide(a,p[:,None],out=np.zeros_like(a),where=p[:,None]>0))

def field(x,y,w,r1,r3,grid):
    # Centering improves cancellation control in the conditional covariance.
    close(w.sum(),1.)
    assert (w>=0).all()
    z=x-w@x
    K=kernel(y,grid)*w[:,None]
    p=K.sum(0);sq=np.sum(K*K,axis=0)
    ess=np.divide(p*p,sq,out=np.zeros_like(p),where=sq>0)
    close(p.sum(),1.)
    first=K.T@z
    second=np.einsum("nk,ni,nj->kij",K,z,z,optimize=True)
    e0=energy(p,first)
    def group_energy(lab):
        ans=np.zeros_like(second);chk=np.zeros_like(p)
        for g in np.unique(lab):
            hit=lab==g
            m=K[hit].sum(0)
            ans+=energy(m,K[hit].T@z[hit])
            chk+=m
        close(chk,p)
        return ans
    e3=group_energy(r3);e1=group_energy(r1)
    numer=np.stack((second-e3,e3-e1,e1-e0,second-e0),axis=1)
    close(numer[:,:3].sum(1),numer[:,3])
    close(numer[:,3].sum(0)+e0.sum(0),(z*w[:,None]).T@z)
    cov=np.divide(numer,p[:,None,None,None],out=np.zeros_like(numer),where=p[:,None,None,None]>0)
    assert np.isfinite(cov).all()
    assert np.linalg.eigvalsh(cov[p>0]).min()>=-1e-7
    return p,ess,cov

def wcov(w,a,b):
    return float(w@((a-w@a)*(b-w@b)))

def wcorr(w,a,b):
    den=wcov(w,a,a)*wcov(w,b,b)
    return wcov(w,a,b)/np.sqrt(den) if den>1e-24 else np.nan

def scalar(x):
    return float(x) if np.isfinite(x) else None

def one(meta,x0,x1,e0,e1,y0,y1,w0,w1,r10,r11,r30,r31,b,oldsum,oldcur,out):
    grid=grid_for(y0,y1)
    # Independent covariance calculation on augmented coordinates includes
    # directly recorded PC scores as well as the five original variables.
    p,ess0,c=field(np.column_stack((x0,e0)),y0,w0,r10,r30,grid)
    q,ess1,d=field(np.column_stack((x1,e1)),y1,w1,r11,r31,grid)
    for v in (c,d):
        close(np.einsum("ai,tcij,bj->tcab",b,v[:,:,:5,:5],b),v[:,:,5:,5:])
    cpc,dpc=c[:,:,5:,5:],d[:,:,5:,5:]
    c,d=c[:,:,:5,:5],d[:,:,:5,:5]
    common=np.minimum(p,q);alpha=float(common.sum());assert alpha>0
    w=common/alpha
    keep=(ess0>=MIN_ESS)&(ess1>=MIN_ESS)&(common>0)
    key=tuple(meta[k] for k in SKEY);s=oldsum.loc[key];o=oldcur.loc[key].sort_values("trait_native_SD")
    close(alpha,float(s.common_mass));close(common[keep].sum()/alpha,float(s.curve_display_common_mass))
    close(grid[keep]*STEP,o.trait_native_SD.to_numpy())
    close(p[keep]/STEP,o.native_density);close(q[keep]/STEP,o.introduced_density)
    close(ess0[keep],o.native_record_ESS);close(ess1[keep],o.introduced_record_ESS)
    assert len(o)==int(s.curve_display_points)
    dd=q-p
    gain=dd>TOL*common;loss=dd<-TOL*common
    close([w[gain].sum(),w[loss].sum()],[s.common_density_gain_mass,s.common_density_loss_mass])
    dw=common[keep]/common[keep].sum()
    rel=(q[keep]-p[keep])/(q[keep]+p[keep]);absolute=(q[keep]-p[keep])/STEP
    oldnames=("within_TDWG3_record_means","between_TDWG3_within_TDWG1","between_TDWG1","total")
    latent=[]
    for j,name in enumerate(oldnames):
        a=o["native_"+name].to_numpy();z=o["introduced_"+name].to_numpy()
        if j==0:a=a+o.native_climate_kernel.to_numpy();z=z+o.introduced_climate_kernel.to_numpy()
        latent.append(z-a)
        if meta["adjustment"]=="raw_coordinates":
            close(np.trace(cpc[keep,j],axis1=-2,axis2=-1),a)
            close(np.trace(dpc[keep,j],axis1=-2,axis2=-1),z)
    latent=np.column_stack(latent)
    close(latent[:,:3].sum(1),latent[:,3])
    def emit(component,axis,a,z):
        delta=z-a;ds=delta[keep]
        def group(mask):
            return float(w[mask]@delta[mask]/w[mask].sum()) if w[mask].sum()>0 else None
        out["summary"].append(dict(**meta,component=component,axis=axis,common_mass=alpha,
            display_common_mass=float(w[keep].sum()),mean_native=float(w@a),mean_introduced=float(w@z),
            mean_delta=float(w@delta),gain_mean_delta=group(gain),loss_mean_delta=group(loss),
            covariance_relative=wcov(dw,rel,ds),correlation_relative=scalar(wcorr(dw,rel,ds)),
            covariance_absolute=wcov(dw,absolute,ds),correlation_absolute=scalar(wcorr(dw,absolute,ds))))
        for h,t,aa,zz in zip(np.flatnonzero(keep),grid[keep]*STEP,a[keep],z[keep]):
            out["curves"].append(dict(**meta,component=component,axis=axis,trait_native_SD=float(t),
                native_density=float(p[h]/STEP),introduced_density=float(q[h]/STEP),
                native_record_ESS=float(ess0[h]),introduced_record_ESS=float(ess1[h]),
                reference=float(aa),target=float(zz),delta=float(zz-aa)))
    for j,component in enumerate(COMP):
        for k,axis in enumerate(AXES):emit(component,axis,c[:,j,k,k],d[:,j,k,k])
        for k,axis in enumerate(P.PCS):emit(component,axis,cpc[:,j,k,k],dpc[:,j,k,k])
        emit(component,"PC3_trace",np.trace(cpc[:,j],axis1=-2,axis2=-1),np.trace(dpc[:,j],axis1=-2,axis2=-1))
        recorded=np.trace(dpc[:,j]-cpc[:,j],axis1=-2,axis2=-1)
        for axis,coef in [(a,np.outer(b[k],b[k])) for k,a in enumerate(P.PCS)]+[("PC3_trace",b.T@b)]:
            terms=[]
            for u,v in PAIRS:
                term=(d[:,j,u,v]-c[:,j,u,v])*coef[u,v]*(1 if u==v else 2)
                terms.append(term)
                out["attribution"].append(dict(**meta,component=component,axis=axis,variable1=AXES[u],variable2=AXES[v],
                    term="diagonal" if u==v else "cross",mean_delta=float(w@term),
                    covariance_relative=wcov(dw,rel,term[keep]),covariance_absolute=wcov(dw,absolute,term[keep])))
            summed=np.sum(terms,axis=0)
            exp=recorded if axis=="PC3_trace" else (dpc-cpc)[:,j,P.PCS.index(axis),P.PCS.index(axis)]
            close(summed,exp)
            if axis=="PC3_trace":
                residual=latent[:,j]-summed[keep]
                out["attribution"].append(dict(**meta,component=component,axis=axis,variable1="latent_minus_recorded",variable2="latent_minus_recorded",
                    term="measure_residual",mean_delta=None,covariance_relative=wcov(dw,rel,residual),covariance_absolute=wcov(dw,absolute,residual)))
                for name,z in (("relative",rel),("absolute",absolute)):
                    close(sum(wcov(dw,z,a[keep]) for a in terms)+wcov(dw,z,residual),wcov(dw,z,latent[:,j]))
                out["latent_replay"].append(dict(**meta,component=component,display_common_mass=float(w[keep].sum()),
                    latent_covariance_relative=wcov(dw,rel,latent[:,j]),latent_correlation_relative=scalar(wcorr(dw,rel,latent[:,j])),
                    latent_covariance_absolute=wcov(dw,absolute,latent[:,j]),latent_correlation_absolute=scalar(wcorr(dw,absolute,latent[:,j]))))

def unconditional_check(meta,x0,x1,w0,w1,r10,r11,r30,r31,ref):
    a=ref[(ref.species==meta["species"])&(ref.background==("buffer200km" if meta["background"]=="none" else meta["background"]))&
          (ref.adjustment==("raw" if meta["adjustment"]=="raw_coordinates" else meta["adjustment"]))]
    assert len(a)==60
    for name,x,w,r1,r3 in (("reference",x0,w0,r10,r30),("target",x1,w1,r11,r31)):
        _,c=P.cov_partition(x,w,np.zeros(len(x),int),r1,r3,1)
        for j,component in enumerate(COMP):
            for u,v in PAIRS:
                z=a[(a.component==component)&(a.variable1==AXES[u])&(a.variable2==AXES[v])]
                assert len(z)==1
                close(c[0,j,u,v],z.iloc[0][name])

def species(sp,sn,si,x,t,env,wild,oldsum,oldcur,ref,out):
    n,m=len(sn),len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    e,env=D.scale_annual(sn,si,env,x,t)
    b=P.pca(x)[-1][:3];close(np.vstack((x,t))@b.T,e)
    e0,e1=e[:n],e[n:]
    r10=sn.tdwg1.astype(int).astype(str).to_numpy();r11=si.tdwg1.astype(int).astype(str).to_numpy()
    r30=sn.tdwg_level3_code.astype(str).to_numpy();r31=si.tdwg_level3_code.astype(str).to_numpy()
    P.H.geocodes(np.r_[r10,r11],np.r_[r30,r31])
    def run(bg,adj,w0,w1):
        meta=dict(species=sp,background=bg,adjustment=adj,weight="record")
        unconditional_check(meta,x,t,w0,w1,r10,r11,r30,r31,ref)
        for j,name in enumerate(PROJ):
            one(dict(**meta,projection=name),x,t,e0,e1,y[:,j],z[:,j],w0,w1,r10,r11,r30,r31,b,oldsum,oldcur,out)
        print(sp,bg,adj,"COMPLETE",flush=True)
    run("none","raw_coordinates",np.ones(n)/n,np.ones(m)/m)
    bn=env.loc[env._range.eq("native")];bi=env.loc[env._range.eq("introduced")]
    wn=wild.loc[wild.range_state.eq("native")];wi=wild.loc[wild.range_state.eq("introduced")]
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float);q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        ext=P.bounds(np.vstack((e,p,q)))
        L0=P.Lattice(e0,np.ones(n)/n,ext);L1=P.Lattice(e1,np.ones(m)/m,ext)
        B0=P.Lattice(p,nbg._area_weight.to_numpy(float),ext).p
        B1=P.Lattice(q,ibg._area_weight.to_numpy(float),ext).p
        _,_,f0,f1=D.analog(B0,B1)
        coords=[np.arange(lo,hi)*P.G.STEP for lo,hi in zip(L0.lo,L0.hi)]
        old=oldsum.loc[(sp,bg,"common_availability","chroma")]
        close([(L0.p*f0).sum(),(L1.p*f1).sum()],[old.reference_retained_mass,old.target_retained_mass])
        w0=P.H.record_moments(L0,f0,coords)[0];w1=P.H.record_moments(L1,f1,coords)[0]
        run(bg,"common_availability",w0,w1)

def selftest():
    rng=np.random.default_rng(49)
    n=180;y=rng.normal(size=n);x=rng.normal(size=(n,5));w=rng.uniform(.1,2,n);w/=w.sum()
    r3=np.arange(n)%12;r1=r3//3;grid=grid_for(y,y)
    p,ess,c=field(x,y,w,r1,r3,grid)
    K=kernel(y,grid)
    for j in np.flatnonzero(p>0):
        mass,v=P.cov_partition(x,w*K[:,j]/p[j],np.zeros(n,int),r1,r3,1)
        close(mass,[1.]);close(c[j],v[0])
    b=rng.normal(size=(3,5))
    _,_,d=field(x@b.T,y,w,r1,r3,grid)
    close(d,np.einsum("ai,tcij,bj->tcab",b,c,b))
    for j in range(4):
        terms=[c[:,j,u,v]*(b.T@b)[u,v]*(1 if u==v else 2) for u,v in PAIRS]
        close(np.sum(terms,axis=0),np.trace(d[:,j],axis1=-2,axis2=-1))
        assert ess.max()<=n+TOL
    print("PASS continuous exact KDE, conditional covariance, geographic partition and signed PC projection",flush=True)

def main():
    assert hashlib.sha256(OLD.read_bytes()).hexdigest()==SHA
    with ZipFile(OLD) as z:
        assert z.testzip() is None and json.loads(z.read("receipt.json"))["status"]=="COMPLETE"
        oldsum=pd.read_csv(z.open("summary.csv"));oldcur=pd.read_csv(z.open("scalar_curves.csv"))
    assert len(oldsum)==40 and len(oldcur)==1189
    oldsum=oldsum.set_index(SKEY);oldcur=oldcur.set_index(SKEY)
    ref=pd.read_csv(P.OUT/"covariance.csv")
    assert len(ref)==59520 and json.loads((P.OUT/"receipt.json").read_text())["status"]=="COMPLETE"
    ref=ref.query('comparison=="introduced_vs_native" and weight=="record" and kind=="summary" and label=="unconditional"')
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
    total=0;out={k:[] for k in ("summary","curves","attribution","latent_replay")}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si);species(sp,sn,si,x,t,env,g,oldsum,oldcur,ref,out)
    assert total==161089
    assert len(out["summary"])==18*4*9 and len(out["attribution"])==18*4*(15*4+1) and len(out["latent_replay"])==18*4
    OUT.mkdir(parents=True,exist_ok=False)
    counts={}
    for name,rows in out.items():
        tab=pd.DataFrame(rows)
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","tdwg1","tdwg_level3_code"}
        tab.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(tab)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows=counts,aggregate_only=True,
        prior_continuous_sha256=SHA,hard_phenotype_classes=False,record_only=True,display_ess=MIN_ESS,
        annual_only=True,no_causal_inference=True,no_pvalues=True),indent=2)+"\n")
    print("CONTINUOUS_ORIGINAL_CLIMATE_RECEIPT",json.dumps(counts),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
