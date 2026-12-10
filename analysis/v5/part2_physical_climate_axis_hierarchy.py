"""Physical-axis interpretation of the original PR253 geographic hierarchy.
Aggregate-only exact covariance and record-center sensitivity, no new model.
"""
import hashlib
import json
import sys
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_geographic_conditional_breadth as GEO
A,D,G,V,H=GEO.A,GEO.D,GEO.G,GEO.V,GEO.H
U,Lattice,bounds=GEO.U,GEO.Lattice,GEO.bounds
KEY,REPLAY,TOL,COMP,STATES=GEO.KEY,GEO.REPLAY,GEO.TOL,GEO.COMP,GEO.STATES
OUT=A.ROOT/"part2_physical_climate_axis_hierarchy"
PR253=A.ROOT/"private/pr253_reference.zip"
SHA="ee63265deb1fde4f6800965f58bc6884eb9d4532de7b1097a197b6ecca567423"
PHYSICAL=tuple(A.AXES)
PCS=("PC1","PC2","PC3")
BASE_SPECIES=GEO.species
CURRENT={}
EXTRA={"basis":[],"state_covariance":[],"summary_covariance":[],"pc2_terms":[]}
MAXERR={"state_latent":0.,"summary_latent":0.,"record_center_projection":0.,"nesting":0.,"pc2_terms":0.}

def check(a,b,name):
    a,b=np.asarray(a,float),np.asarray(b,float)
    np.testing.assert_allclose(a,b,atol=TOL,rtol=0)
    err=float(np.max(np.abs(a-b),initial=0.))
    MAXERR[name]=max(MAXERR.get(name,0.),err)

def outer(x):
    return x[..., :, None]*x[..., None, :]

def group(v,lab,k):
    flat=v.reshape(len(lab),-1)
    out=np.column_stack([np.bincount(lab,weights=flat[:,j],minlength=k) for j in range(flat.shape[1])])
    return out.reshape((k,)+v.shape[1:])

def grouped(m,a,b,lab,k):
    return (np.bincount(lab,weights=m,minlength=k),group(a,lab,k),group(b,lab,k))

def mean(m,a):
    return np.divide(a,m[...,None],out=np.zeros_like(a),where=m[...,None]>0)

def nested(m,a,b,lab,r1,r3,k):
    p,g,parent,n1,n3=GEO.geocodes(r1,r3);d=a.shape[1]
    mt,at,bt=grouped(m,a,b,lab,k)
    m3,a3,b3=grouped(m,a,b,lab*n3+g,k*n3)
    m1,a1,_=grouped(m,a,b,lab*n1+p,k*n1)
    m3=m3.reshape(k,n3);a3=a3.reshape(k,n3,d);b3=b3.reshape(k,n3,d,d)
    m1=m1.reshape(k,n1);a1=a1.reshape(k,n1,d)
    u=mean(mt,at);u3=mean(m3,a3);u1=mean(m1,a1)
    within=np.sum(b3-m3[...,None,None]*outer(u3),axis=1)
    intermediate=np.sum(m3[...,None,None]*outer(u3-u1[:,parent]),axis=1)
    broad=np.sum(m1[...,None,None]*outer(u1-u[:,None]),axis=1)
    total=bt-mt[:,None,None]*outer(u)
    check(within+intermediate+broad,total,"nesting")
    cov=np.stack((within,intermediate,broad,total),axis=1)
    assert np.max(np.abs(cov-cov.swapaxes(-1,-2)),initial=0.)<TOL
    # Genuine nonnegative variances / PSD; retain signed covariance entries.
    assert np.min(np.linalg.eigvalsh(cov))>=-TOL
    val=np.divide(cov,mt[:,None,None,None],out=np.full_like(cov,np.nan),where=mt[:,None,None,None]>0)
    return mt,val

def latent_moments(L,f,coords):
    m,a,b=GEO.record_moments(L,f,coords)
    z=float(np.sum(L.p*f));mu,_=V.moments(L.p*f/z,coords)
    second=np.zeros((len(m),3,3))
    fields=[]
    for j,x in enumerate(coords):
        sh=[1,1,1];sh[j]=len(x)
        fields.append((x-mu[j]).reshape(sh))
        second[:,j,j]=b[:,j]
    for i in range(3):
        for j in range(i+1,3):
            term=L.w/z*GEO.transpose_field(L,f*fields[i]*fields[j])
            second[:,i,j]=term;second[:,j,i]=term
    for i in range(3):
        for j in range(i,3):
            direct=float(np.sum(L.p*f*fields[i]*fields[j])/z)
            check(second[:,i,j].sum(),direct,"latent_cross_moment")
    return m,a,second

def point_moments(m,x):
    xc=x-m@x
    return m,xc*m[:,None],outer(xc)*m[:,None,None]

def all_states(m,a,b,lab,r1,r3):
    p,v=nested(m,a,b,lab,r1,r3,27)
    p0,v0=nested(m,a,b,np.zeros(len(m),int),r1,r3,1)
    np.testing.assert_allclose(p.sum(),1.,atol=TOL,rtol=0)
    return np.r_[p0,p],np.concatenate((v0,v))

def transform(cov,L):
    return np.einsum("ij,...jk,lk->...il",L,cov,L,optimize=True)

def arm(L,f,coords,x,e,y,cut,r1,r3,basis,score_sd):
    m,a,b=latent_moments(L,f,coords)
    lab=np.ravel_multi_index(H.categories(y,cut).T,(3,3,3))
    p,l=all_states(m,a,b,lab,r1,r3)
    q,o=all_states(*point_moments(m,x),lab,r1,r3)
    q2,c=all_states(*point_moments(m,e),lab,r1,r3)
    check(p,q,"state_mass");check(p,q2,"state_mass")
    assert np.isfinite(l).all() and np.isfinite(o).all() and np.isfinite(c).all()
    # e = x @ basis[:3].T / score_sd[:3], exact original standardization.
    M=basis[:3]/score_sd[:3,None]
    Lback=basis[:3].T*score_sd[:3]
    check(transform(o,M),c,"record_center_projection")
    # Rotation before score standardization preserves the full five-dimensional trace.
    check(np.trace(transform(o,basis),axis1=-2,axis2=-1),np.trace(o,axis1=-2,axis2=-1),"rotation_trace")
    return p,{"latent_pc3":l,"projected_original5":transform(l,Lback),
              "original5_center":o,"pc3_center":c}

def summarize_cov(p,q,l,r,estimand):
    if estimand=="unconditional":return l[0],r[0]
    w=np.minimum(p[1:],q[1:]) if estimand=="common_phenotype" else .5*(p[1:]+q[1:])
    w=w/w.sum()
    return np.einsum("i,ijkl->jkl",w,l[1:]),np.einsum("i,ijkl->jkl",w,r[1:])

def cov_rows(meta,rep,left,right,**labels):
    names=PCS if rep in ("latent_pc3","pc3_center") else PHYSICAL
    for a in range(len(names)):
        for b in range(a,len(names)):
            row=dict(**meta,representation=rep,axis_left=names[a],axis_right=names[b],**labels)
            for k,c in enumerate(COMP):
                x=float(left[k,a,b]);y=float(right[k,a,b])
                row.update({"reference_"+c:x,"target_"+c:y,"delta_"+c:y-x})
            yield row

def signed_terms(meta,left,right,pc2,expected,scope,**labels):
    delta=right-left
    vals=np.zeros(len(COMP))
    for j in range(len(PHYSICAL)):
        for k in range(j,len(PHYSICAL)):
            term=delta[:,j,k]*pc2[j]*pc2[k]*(1 if j==k else 2)
            vals+=term
            EXTRA["pc2_terms"].append(dict(**meta,scope=scope,axis_left=PHYSICAL[j],axis_right=PHYSICAL[k],
                term_type="variance" if j==k else "covariance",**labels,
                **{c:float(v) for c,v in zip(COMP,term)}))
    check(vals,expected,"pc2_terms")

def replay_latent(p,q,c,d,oldstates,oldsumm):
    assert len(oldstates)==112 and len(oldsumm)==12
    pos={name:i for i,name in enumerate(STATES)}
    for row in oldstates:
        j=pos[row["state"]];axis=row["axis"]
        check([p[j],q[j]],[row["reference_mass"],row["target_mass"]],"state_mass")
        for prefix,v in (("reference",c),("target",d)):
            vals=np.trace(v[j],axis1=-2,axis2=-1) if axis=="trace" else v[j,:,PCS.index(axis),PCS.index(axis)]
            check(vals,[row[prefix+"_"+name] for name in COMP],"state_latent")
    for row in oldsumm:
        a,b=summarize_cov(p,q,c,d,row["estimand"])
        axis=row["axis"]
        for prefix,v in (("reference",a),("target",b)):
            vals=np.trace(v,axis1=-2,axis2=-1) if axis=="trace" else v[:,PCS.index(axis),PCS.index(axis)]
            check(vals,[row[prefix+"_"+name] for name in COMP],"summary_latent")

def axis_compute(row,L0,L1,y0,y1,r10,r11,r30,r31,B0,B1,cut,n,i,e,oldsumm,oldstates):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    basis=CURRENT["basis"];sd=CURRENT["score_sd"];x=CURRENT["x"]
    pc2=basis[1]/sd[1]
    _,_,f0,f1=D.analog(B0,B1)
    for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        p,l=arm(L0,fs[0],coords,x[n],e[n],y0,cut,r10,r30,basis,sd)
        q,r=arm(L1,fs[1],coords,x[i],e[i],y1,cut,r11,r31,basis,sd)
        meta=dict(**row,adjustment=adjustment)
        replay_latent(p,q,l["latent_pc3"],r["latent_pc3"],
                      [v for v in oldstates if v["adjustment"]==adjustment],
                      [v for v in oldsumm if v["adjustment"]==adjustment])
        for j,state in enumerate(STATES):
            labels=dict(state=state,reference_mass=float(p[j]),target_mass=float(q[j]))
            for rep in l:EXTRA["state_covariance"].extend(cov_rows(meta,rep,l[rep][j],r[rep][j],**labels))
            signed_terms(meta,l["original5_center"][j],r["original5_center"][j],pc2,
                r["pc3_center"][j,:,1,1]-l["pc3_center"][j,:,1,1],"state",state=state,estimand="")
        for est in ("unconditional","common_phenotype","symmetric_within_phenotype"):
            s0={};s1={}
            for rep in l:
                a,b=summarize_cov(p,q,l[rep],r[rep],est);s0[rep]=a;s1[rep]=b
                EXTRA["summary_covariance"].extend(cov_rows(meta,rep,a,b,estimand=est))
            signed_terms(meta,s0["original5_center"],s1["original5_center"],pc2,
                s1["pc3_center"][:,1,1]-s0["pc3_center"][:,1,1],"summary",state="",estimand=est)

def compare(meta,n,i,e,y,user,bn,bi,wn,wi,reference,out,replays,states,cut,r1,r3):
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
            key=tuple(row[k] for k in KEY);old=reference.loc[key]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent)
            L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY)
            assert err<TOL
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            result,details=GEO.compute(L0,L1,y[n],y[i],user[n],user[i],r1[n],r1[i],r3[n],r3[i],B0,B1,cut)
            axis_compute(row,L0,L1,y[n],y[i],r1[n],r1[i],r3[n],r3[i],B0,B1,cut,n,i,e,result,details)
            out.extend(dict(**row,**a) for a in result);states.extend(dict(**row,**a) for a in details)
            del L0,L1
        del B0,B1


def species(sp,sn,si,x,t,env,wild,reference,out,replays,states):
    raw0=sn[list(PHYSICAL)].to_numpy(float);raw1=si[list(PHYSICAL)].to_numpy(float)
    mu=raw0.mean(0);sd=raw0.std(0);assert (sd>0).all()
    np.testing.assert_allclose((raw0-mu)/sd,x,atol=TOL,rtol=0)
    np.testing.assert_allclose((raw1-mu)/sd,t,atol=TOL,rtol=0)
    _,_,basis=np.linalg.svd(x,full_matrices=False)
    scores=x@basis.T;ss=scores.std(0);assert (ss>0).all()
    p,q,_=U.pca3(x,t)
    np.testing.assert_allclose(p,scores[:,:3]/ss[:3],atol=TOL,rtol=0)
    np.testing.assert_allclose(q,(t@basis[:3].T)/ss[:3],atol=TOL,rtol=0)
    correlations=np.corrcoef(x.T,scores.T)[:5,5:]
    np.testing.assert_allclose(correlations,basis.T*ss,atol=TOL,rtol=0)
    explained=ss**2/np.sum(x.var(0))
    for j,name in enumerate(PHYSICAL):
        for k in range(5):
            EXTRA["basis"].append(dict(species=sp,variable=name,PC="PC"+str(k+1),native_mean=float(mu[j]),
                native_SD=float(sd[j]),eigenvector=float(basis[k,j]),score_SD=float(ss[k]),
                loading_correlation=float(correlations[j,k]),explained_variance_fraction=float(explained[k]),
                retained=bool(k<3)))
    CURRENT.update(x=np.vstack((x,t)),basis=basis,score_sd=ss)
    BASE_SPECIES(sp,sn,si,x,t,env,wild,reference,out,replays,states)
    CURRENT.clear()

def self_test():
    GEO.self_test()
    rng=np.random.default_rng(661)
    x=rng.normal(size=(540,5));x[:,2]+=.7*x[:,1];x[:,4]-=.4*x[:,0]
    x=(x-x.mean(0))/x.std(0)
    _,_,v=np.linalg.svd(x,full_matrices=False);sd=(x@v.T).std(0)
    e=x@v[:3].T/sd[:3];y=rng.normal(size=(len(x),3))
    cut=np.quantile(y,[.2,.8],axis=0)
    L=Lattice(e,rng.uniform(.1,2,len(x)))
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L.lo,L.hi)]
    f=rng.uniform(.2,1.,L.shape);r1=np.arange(len(x))%3;r3=np.arange(len(x))%12
    p,a=arm(L,f,coords,x,e,y,cut,r1,r3,v,sd)
    m,first,second=latent_moments(L,f,coords)
    g=GEO.split(m,first,np.diagonal(second,axis1=1,axis2=2),
        np.zeros(len(x),int),np.arange(len(x)),r1,r3,1)
    check(np.diagonal(a["latent_pc3"][0],axis1=-1,axis2=-2),g[1][0,:,:3],"synthetic_diag")
    # Verify cross-term decomposition with genuinely mixed-sign covariance.
    delta=a["original5_center"][0]-np.eye(5)[None]*.11
    score=transform(delta,v[:3]/sd[:3,None])
    signed_terms({},np.zeros_like(delta),delta,v[1]/sd[1],score[:,1,1],"synthetic",state="",estimand="")
    EXTRA["pc2_terms"].clear()
    print("PASS original geographic tests, full signed covariance, physical projection and PC2 covariance terms",flush=True)

def main():
    assert len(PHYSICAL)==5 and hashlib.sha256(PR253.read_bytes()).hexdigest()==SHA
    with ZipFile(PR253) as z:
        assert z.testzip() is None
        old={k:pd.read_csv(z.open(k+".csv"),dtype={"region":str,"continent":str}) for k in ("metrics","states","D1_replay")}
    GEO.OUT=OUT;GEO.compare=compare;GEO.species=species
    GEO.main()
    replay={}
    for k,keys in (("metrics",KEY+["adjustment","estimand","axis"]),
                   ("states",KEY+["adjustment","state","axis"]),("D1_replay",KEY)):
        got=pd.read_csv(OUT/(k+".csv"),dtype={"region":str,"continent":str})
        src=old[k]
        assert len(got)==len(src) and not got.duplicated(keys).any()
        j=got.merge(src,on=keys,suffixes=("","_old"),validate="one_to_one",how="outer",indicator=True)
        assert j._merge.eq("both").all()
        errs=[]
        for c in src:
            if c in keys:continue
            if pd.api.types.is_numeric_dtype(src[c]):
                check(j[c],j[c+"_old"],"PR253_"+k)
                errs.append(float(np.max(np.abs(j[c]-j[c+"_old"]),initial=0.)))
            else:assert j[c].eq(j[c+"_old"]).all()
        replay[k]=max(errs,default=0.)
    sizes={}
    for name,rows in EXTRA.items():
        d=pd.DataFrame(rows)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","coordinate","siteid","region3_code","region1_code"}
        assert np.isfinite(d.select_dtypes(include=np.number)).all().all()
        d.to_csv(OUT/(name+".csv"),index=False);sizes[name]=len(d)
    assert sizes=={"basis":50,"state_covariance":37632,"summary_covariance":4032,"pc2_terms":14880},sizes
    p=OUT/"receipt.json";r=json.loads(p.read_text())
    r.update(PR253_SHA256=SHA,PR253_numeric_replay=replay,new_tables=sizes,max_validation_errors=MAXERR,
        original_physical_variables=list(PHYSICAL),same_availability_weight_measure=True,
        projected_axes_not_full_original_climate=True,record_center_no_kernel=True)
    p.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    basis=pd.DataFrame(EXTRA["basis"]);print(basis[basis.PC=="PC2"].to_string(index=False),flush=True)
    print(json.dumps(r),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
