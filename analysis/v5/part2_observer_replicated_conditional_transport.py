"""Observer-disjoint reproducibility on fixed full-data climate design.
No new fitted model, no biological independence or selection test.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_native_conditional_transport as X
P,U,C,Lattice=X.P,X.U,X.C,X.Lattice
S,R,F,A,N,T=X.S,X.R,X.F,X.A,X.N,X.T
KEY,DOMAINS,TRAITS,COUNTS=X.KEY,X.DOMAINS,X.TRAITS,X.COUNTS
ENDPOINTS,FLOORS,FUNCTIONALS=X.ENDPOINTS,X.FLOORS,X.FUNCTIONALS
TOL=X.TOL
check,archive,group_support=X.check,X.archive,X.group_support
OUT=A.ROOT/"part2_observer_replicated_conditional_transport"
PREV_ARCH=A.ROOT/"private/part2_transport_16386221015.zip"
PREV_SHA="a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"
SPLITS=("full","half0","half1")
KEY2=KEY+["weight","domain","endpoint","floor","functional"]
CAP=96*1024*1024

class Profile:
    def __init__(self,cl,y,w,half,cut,cached=False):
        self.L=Lattice(cl,w)
        self.p=self.L.p
        self.events=X.events(y,cut)
        self.masks=[np.ones(len(w)),(half==0).astype(float),(half==1).astype(float)]
        self.mass=[float(self.L.w@v) for v in self.masks]
        check(min(self.mass)>0,"empty observer half")
        self.density=[self.p]+[self.L.smooth(v)/a for v,a in zip(self.masks[1:],self.mass[1:])]
        np.testing.assert_allclose(self.mass[1]*self.density[1]+self.mass[2]*self.density[2],self.p,atol=TOL,rtol=0)
        self.peaks=[float(v.max()) for v in self.density]
        self.memo={};self.cached=cached;self.bytes=0
    def conditional(self,j,k):
        key=(j,k)
        if key in self.memo:return self.memo[key]
        d=self.density[k]
        z=self.L.smooth(self.events[:,j]*self.masks[k])/self.mass[k]
        check(z.min()>=-TOL and np.max(z-d)<TOL,"event numerator")
        h=np.clip(np.divide(z,d,out=np.zeros_like(d),where=d>0),0,1)
        if self.cached and self.bytes+h.nbytes<=CAP:
            self.memo[key]=h;self.bytes+=h.nbytes
        return h

def aligned(a,b,value,ix):
    out=np.zeros(b.L.shape)
    if ix is not None:out[ix[1]]=value[ix[0]]
    return out

def fit_pair(meta,spaces,n,i,mode,fold,cut,out,cache=None):
    ni,ii=n["ix"],i["ix"]
    for h in (0,1):
        # Observers may appear in both range arms, but never in opposite halves.
        check(not np.intersect1d(n["uid"][fold[ni]==h],i["uid"][fold[ii]!=h]).size,"cross-arm cross-half observer overlap")
    for domain in DOMAINS:
        ck=(mode,domain)
        if cache is not None and ck in cache:
            a=cache[ck]
        else:
            a=Profile(spaces[domain][ni],spaces["trait3"][ni],n["weights"][mode],fold[ni],cut,cache is not None)
            if cache is not None:cache[ck]=a
        b=Profile(spaces[domain][ii],spaces["trait3"][ii],i["weights"][mode],fold[ii],cut)
        ix=C.slices(a.L,b.L)
        p=aligned(a,b,a.p,ix);q=b.p
        m=np.minimum(p,q);x=q-m;alpha=float(m.sum())
        check(abs(q.sum()-1)<TOL and abs(x.sum()-(1-alpha))<TOL,"fixed climate partition")
        coefs={"full":q,"shared_mass":m,"excess_mass":x,"covariance":alpha*x-(1-alpha)*m}
        for k,label in enumerate(SPLITS):
            pn=aligned(a,b,a.density[k],ix);pt=b.density[k]
            for name,floor in FLOORS.items():
                okn=(pn>0)&(pn>=floor*a.peaks[k])
                okt=(q>0) if k==0 else (pt>0)&(pt>=floor*b.peaks[k])
                both=okn&okt
                mass={}
                for arm,ok in (("reference",okn),("target",okt),("both",both)):
                    for field,v in (("full",q),("shared",m),("excess",x)):
                        mass[arm+"_"+field+"_supported_mass"]=float(v[ok].sum())
                for j,endpoint in enumerate(ENDPOINTS):
                    hn=aligned(a,b,a.conditional(j,k),ix);ht=b.conditional(j,k)
                    for functional,v in coefs.items():
                        nl,nu=X.bounded(v,hn,okn);tl,tu=X.bounded(v,ht,okt)
                        check(nl<=nu+TOL and tl<=tu+TOL,"interval ordering")
                        out["draws"].append(dict(**meta,weight=mode,domain=domain,split=label,
                            endpoint=endpoint,floor=name,functional=functional,alpha=alpha,
                            reference_lower=nl,reference_upper=nu,target_lower=tl,target_upper=tu,
                            residual_lower=tl-nu,residual_upper=tu-nl,
                            reference_width=nu-nl,target_width=tu-tl,
                            reference_half_observers=len(n["users"]) if k==0 else len(n["uf"][k-1]),
                            target_half_observers=len(i["users"]) if k==0 else len(i["uf"][k-1]),**mass))
        # profiles contain no exported observation-level data.
        del b
def compare(meta,n,i,spaces,user,fold,cut,selected,out,cache=None):
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=U.HALF
    draws=U.depth_draws(meta["species"],meta,n,i) if split else None
    out["support"].append(group_support(meta,n,i,draws))
    if tuple(meta[k] for k in KEY) not in selected:return
    check(draws is not None and len(draws)==U.REPS,"selected A depth roster failed")
    for mode in U.MODES:fit_pair(meta,spaces,n,i,mode,fold,cut,out,cache)

def species(sp,sn,si,x,t,selected,out):
    n,m=len(sn),len(si)
    check((n,m)==COUNTS[sp] and TRAITS==("chroma","angle","outline"),"species/trait source contract")
    frame=pd.concat([sn,si],ignore_index=True)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0)
    a,b,expl=U.pca3(x,t)
    exp,_=S.B.exposure(frame);check(np.isfinite(exp).all(),"monthly source incomplete")
    s,u=F.zscale(exp[:n],exp[n:])
    spaces=dict(annual3=np.vstack((a,b)),flowering3=np.vstack((s,u)),trait3=np.vstack((y,z)))
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    native=np.arange(n);intro=np.arange(n,n+m)
    ng=U.group(native,user,fold);cache={}
    for scale,region,continent,mask in S.groups(si):
        meta=dict(species=sp,comparison="introduced_vs_native",scale=scale,region=region,continent=continent)
        compare(meta,ng,U.group(intro[mask],user,fold),spaces,user,fold,cut,selected,out,cache)
    del cache
    for scale,region,continent,mask in S.groups(sn):
        if scale!="TDWG3":continue
        meta=dict(species=sp,comparison="native_leave_region_out",scale=scale,region=region,continent=continent)
        compare(meta,U.group(native[~mask],user,fold),U.group(native[mask],user,fold),spaces,user,fold,cut,selected,out)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,U.group(native[fold[:n]==0],user,fold),U.group(native[fold[:n]==1],user,fold),spaces,user,fold,cut,selected,out)
    print(sp,"observer-replicated conditional transport complete",flush=True)



def summarize(d):
    keys=["species","comparison","scale","weight","domain","endpoint","floor","functional","split"]
    cols=["alpha","reference_lower","reference_upper","target_lower","target_upper","residual_lower","residual_upper",
          "reference_width","target_width"]+[c for c in d if c.endswith("_supported_mass")]
    rows=[]
    for k,g in d.groupby(keys,sort=True):
        row=dict(zip(keys,k),groups=len(g),
            negative=int((g.residual_upper<-TOL).sum()),positive=int((g.residual_lower>TOL).sum()),
            contains_zero=int(((g.residual_lower<=TOL)&(g.residual_upper>=-TOL)).sum()))
        row.update({c:float(g[c].mean()) for c in cols})
        rows.append(row)
    s=pd.DataFrame(rows)
    calkeys=["species","weight","domain","endpoint","floor","functional","split"]
    n=s[(s.scale=="TDWG3")&(s.comparison=="native_leave_region_out")]
    i=s[(s.scale=="TDWG3")&(s.comparison=="introduced_vs_native")]
    c=i.merge(n,on=calkeys,suffixes=("_introduced","_native"),validate="one_to_one")
    c["calibrated_lower"]=c.residual_lower_introduced-c.residual_upper_native
    c["calibrated_upper"]=c.residual_upper_introduced-c.residual_lower_native
    a=d[d.split=="half0"].merge(d[d.split=="half1"],on=KEY2,suffixes=("_0","_1"),validate="one_to_one")
    a["both_negative"]=(a.residual_upper_0<-TOL)&(a.residual_upper_1<-TOL)
    a["both_positive"]=(a.residual_lower_0>TOL)&(a.residual_lower_1>TOL)
    a["opposite_sign"]=(a.residual_upper_0<-TOL)&(a.residual_lower_1>TOL)|(a.residual_upper_1<-TOL)&(a.residual_lower_0>TOL)
    a["intervals_overlap"]=np.maximum(a.residual_lower_0,a.residual_lower_1)<=np.minimum(a.residual_upper_0,a.residual_upper_1)+TOL
    aa=a.groupby(keys[:-1],sort=True).agg(groups=("region","size"),both_negative=("both_negative","sum"),
        both_positive=("both_positive","sum"),opposite_sign=("opposite_sign","sum"),intervals_overlap=("intervals_overlap","sum")).reset_index()
    om=[]
    for k,g in d[d.scale=="TDWG3"].groupby(calkeys,sort=True):
        n=g[g.comparison=="native_leave_region_out"];i=g[g.comparison=="introduced_vs_native"]
        for arm,v,o in (("native",n,i),("introduced",i,n)):
            for cont in sorted(v.continent.unique()):
                r=v[v.continent!=cont]
                if r.empty:continue
                lo,hi=(o.residual_lower.mean()-r.residual_upper.mean(),o.residual_upper.mean()-r.residual_lower.mean()) if arm=="native" else (r.residual_lower.mean()-o.residual_upper.mean(),r.residual_upper.mean()-o.residual_lower.mean())
                om.append(dict(zip(calkeys,k),omitted_range=arm,omitted_continent=cont,retained_regions=len(r),calibrated_lower=lo,calibrated_upper=hi))
    return s,c,aa,pd.DataFrame(om)

def self_test():
    x=np.array([[0.,1.,2.],[2.,1.,4.],[1.,2.,1.],[4.,1.,2.]])
    y=x.copy();w=np.array([.1,.2,.3,.4]);half=np.array([0,1,0,1]);cut=np.quantile(y,[.2,.8],axis=0)
    p=Profile(x,y,w,half,cut,True)
    for j in range(6):
        full=p.conditional(j,0)
        a=p.conditional(j,1);b=p.conditional(j,2)
        np.testing.assert_allclose(full*p.p,p.mass[1]*a*p.density[1]+p.mass[2]*b*p.density[2],atol=TOL,rtol=0)
    v=np.array([.2,-.3,.1]);h=np.array([.5,.7,.2]);ok=np.array([True,False,False])
    lo,hi=X.bounded(v,h,ok)
    np.testing.assert_allclose([lo,hi],[-.2,.2],atol=TOL)
    # Independent unsupported maps in the two arms give sharp difference bounds.
    for i in (0.,1.):
        for j in (0.,1.):
            a=v@np.array([.5,i,j])
            for k in (0.,1.):
                for l in (0.,1.):
                    b=v@np.array([.5,k,l])
                    check(lo-hi-TOL<=a-b<=hi-lo+TOL,"two-arm interval")
    print("PASS fixed design, observer-half density and event mixture, signed two-arm bounds",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with archive(P.A_ARCH,P.A_SHA) as z:
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
        old_s=pd.read_csv(z.open("support.csv"),dtype={"region":str,"continent":str})
    with archive(PREV_ARCH,PREV_SHA) as z:
        prev=pd.read_csv(z.open("effects.csv"),dtype={"region":str,"continent":str})
    prev=prev[prev.weight.isin(U.MODES)].copy()
    check(len(prev)==41280,"PR243 full roster")
    old=old[old.complete_weights==3].copy()
    selected=set(map(tuple,old[KEY].drop_duplicates().to_numpy()))
    check(len(selected)==215 and len(old)==645,"A roster")
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    check(len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all(),"source roster")
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    check(len(ref_ids)==144178,"reference roster")
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={"support":[],"draws":[]};total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si);species(sp,sn,si,x,t,selected,out)
    check(total==161089,"joint cohort")
    support=pd.DataFrame(out["support"])[old_s.columns]
    pd.testing.assert_frame_equal(support.sort_values(KEY).reset_index(drop=True),old_s.sort_values(KEY).reset_index(drop=True),check_dtype=False)

    d=pd.DataFrame(out["draws"])
    check(len(d)==123840 and not d.duplicated(KEY2+["split"]).any(),"full split roster")
    check(np.isfinite(d.select_dtypes(include=np.number)).all().all(),"nonfinite output")
    full=d[d.split=="full"]
    j=full.merge(prev,on=KEY2,how="left",validate="one_to_one",indicator=True,suffixes=("","_old"))
    check(len(j)==41280 and j._merge.eq("both").all(),"PR243 replay keys")
    errors={}
    for a,b in (("alpha","alpha_old"),("target_lower","actual"),("target_upper","actual"),
                ("reference_lower","predicted_lower"),("reference_upper","predicted_upper"),
                ("residual_lower","residual_lower_old"),("residual_upper","residual_upper_old"),
                ("reference_full_supported_mass","supported_full_mass"),
                ("reference_shared_supported_mass","supported_shared_mass"),
                ("reference_excess_supported_mass","supported_excess_mass")):
        errors[a]=float(np.max(np.abs(j[a]-j[b])))
    check(max(errors.values())<TOL,"PR243 full-weight replay")
    s,c,a,o=summarize(d)
    check(len(s)==5760 and len(c)==1152 and len(a)==1920,"summary roster")
    for name,v in (("support",support),("effects",d),("summary",s),("native_calibration",c),("agreement",a),("omissions",o)):
        check(not set(v)&{"obs_id","user_id","latitude","longitude","siteid"},"private field")
        v.to_csv(OUT/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE",source=total,groups=len(selected),effect_rows=len(d),full_replay_rows=len(j),
        summary_rows=len(s),calibration_rows=len(c),agreement_rows=len(a),omission_rows=len(o),
        PR243_max_errors=errors,PR243_SHA256=PREV_SHA,A_SHA256=P.A_SHA,aggregate_only=True,
        no_pvalues=True,conditional_on_full_climate_design=True,no_biological_independence_claim=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(c[(c.endpoint=="low_chroma")&(c.functional=="covariance")&(c.domain=="flowering3")&(c.floor=="represented")][["species","weight","split","calibrated_lower","calibrated_upper"]].to_string(index=False),flush=True)
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
