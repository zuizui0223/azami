"""R4 diagnostic: exact partition of observed variance and tail second moments.
No new matching, regression, threshold or significance search.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import r4_native_introduced_direction as M
A,F,R,N,C,P,G=M.A,M.F,M.R,M.N,M.C,M.P,M.G
OUT=A.ROOT/"r4_dispersion_decomposition"
SEED=20261209
B=399
TRAITS=("chroma","angle","outline")
# Independent aggregate archive points; order mu, SD, low, high x 3 traits.
LOCAL={
("Cirsium arvense",False):[.08773079,.06055533,-.00916554,-.03190541,-.0958974,-.085502,-.00576195,-.03102996,.06756876,.00145103,-.00569276,.00764523],
("Cirsium arvense",True):[.06300961,.03641783,-.05772739,-.05345961,-.12640915,-.12452317,-.00638301,-.04075426,.07317214,-.01084522,-.01662547,-.01343562],
("Cirsium vulgare",False):[-.00471109,-.1001691,.08986109,-.06005947,.02094838,.05200008,-.05184744,.01151789,.00055524,-.00393568,-.00276017,.05355164],
("Cirsium vulgare",True):[.03388844,-.11662886,.04963072,-.06251905,.0016768,.0387495,-.06532652,.0016204,.00428392,.00954539,-.0146243,.03482967]}
PAIR={
("Cirsium arvense","introduced_pairs",False):[-.10495807,.06243897,-.01206064,.03458016,.01863238,-.05321254,-.01921052,-.02981891,.04902943,.00438144,-.01652992,.01214848],
("Cirsium arvense","native_pairs",False):[-.13738755,-.01473325,-.13901755,.12961697,-.1872185,.05760153,.01663719,.02904667,-.04568386,.07552217,-.06199022,-.01353195],
("Cirsium arvense","introduced_pairs",True):[-.09704484,.04449985,-.01285599,.03570653,.02116523,-.05687176,-.01395993,-.02882493,.04278487,-.00271538,-.0078724,.01058779],
("Cirsium arvense","native_pairs",True):[-.09654808,-.06424515,-.14751688,.12538303,-.17769278,.05230975,.00128717,.06891944,-.07020662,.05459688,-.01000128,-.0445956],
("Cirsium vulgare","introduced_pairs",False):[-.02318038,-.03040656,.101229,-.08628601,.14550768,-.05922167,-.00301704,-.01136515,.01438219,-.02903435,-.00284477,.03187911],
("Cirsium vulgare","native_pairs",False):[.12494692,-.12049611,.20394937,-.00356372,-.05310876,.05667248,.11362379,-.10540625,-.00821754,.03490102,-.17373552,.1388345],
("Cirsium vulgare","introduced_pairs",True):[.0088889,-.03059444,.07110987,-.09868058,.14482889,-.04614831,-.0204034,.00597408,.01442932,-.02808073,.01223736,.01584337],
("Cirsium vulgare","native_pairs",True):[.09103546,-.10958862,.15652782,-.01450184,-.01386251,.02836436,.08918258,-.05926609,-.02991649,.04005743,-.16612967,.12607224]}
METRICS=("mean","average_local_SD","within_variance","between_variance","total_variance","second_moment",
         "low_frequency","middle_frequency","high_frequency","low_second_moment","middle_second_moment","high_second_moment")
def local_strata(si,lab):
    g,keep=C.original_local(si,lab)
    out=[]
    for s in np.unique(g[keep]):
        a=np.flatnonzero(keep&(g==s)&(lab==0))
        b=np.flatnonzero(keep&(g==s)&(lab==1))
        assert len(a) and len(b)
        bl=np.unique(R.block(si.iloc[np.r_[a,b]]));assert len(bl)==1
        out.append(dict(core=a,edge=b,block=int(bl[0])))
    return out
def summarize(x,w,cut):
    mu=w@x
    var=w@((x-mu)**2)
    low=x<cut[0];high=x>=cut[1];mid=~(low|high)
    freq=np.stack([w@q for q in (low,mid,high)])
    second=np.stack([w@(x*x*q) for q in (low,mid,high)])
    np.testing.assert_allclose(freq.sum(0),1,atol=1e-10)
    np.testing.assert_allclose(second.sum(0),var+mu*mu,atol=1e-10)
    return np.vstack((mu,np.sqrt(var),var,mu*mu,freq,second))
def combine(s,W):
    # s: local group x 10 moments x 3 traits; W: normalized group masses
    d=np.einsum("bg,gmt->bmt",W,s)
    mu,sd,within,mean2=d[:,0],d[:,1],d[:,2],d[:,3]
    between=mean2-mu*mu
    total=within+between
    m2=d[:,7:10].sum(1)
    np.testing.assert_allclose(total+mu*mu,m2,atol=1e-9)
    return np.concatenate((mu[:,None],sd[:,None],within[:,None],between[:,None],total[:,None],m2[:,None],d[:,4:]),axis=1)
def resample(groups,seed):
    b=np.array([g["block"] for g in groups]);ids,ix=np.unique(b,return_inverse=True)
    rng=np.random.default_rng(seed)
    draws=rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=B)
    w=np.vstack((np.ones(len(groups)),draws[:,ix]))
    return w/w.sum(1,keepdims=True)
def interval(d,gate):
    if not gate:return np.nan,np.nan
    a=d[1:][np.isfinite(d[1:])]
    return tuple(np.quantile(a,[.025,.975])) if len(a)>=.9*B else (np.nan,np.nan)
def run_scope(sp,scope,f,z,groups,cut,out,seed):
    blocks=len({g["block"] for g in groups})
    assert len(groups)>0
    counts=[sum(len(q[k]) for q in groups) for k in ("core","edge")]
    # Existing scope-specific gate: V19 local strata >=8 blocks; PR213 paired cells >=25 pairs etc.
    gate=blocks>=8 and (scope=="introduced_local" or M.gate(groups))
    W=resample(groups,seed)
    for obs in (False,True):
        weight="observer_balanced" if obs else "equal_group_class"
        per=[];ess=[]
        for k in ("core","edge"):
            rows=[];ee=[]
            for q in groups:
                ii=q[k];w=M.wclass(f,ii,obs)
                rows.append(summarize(z[ii],w,cut));ee.append(1/(w@w))
            per.append(combine(np.stack(rows),W));ess.append(ee)
        a,b=per;d=b-a
        if scope=="introduced_local":
            key=[0,1,6,8]
            np.testing.assert_allclose(d[0,key,:].ravel(),LOCAL[(sp,obs)],atol=2e-7,rtol=0)
        else:
            target=np.r_[d[0,0],d[0,6:9,:].T.ravel()]
            np.testing.assert_allclose(target,PAIR[(sp,scope,obs)],atol=2e-7,rtol=0)
        out["support"].append(dict(species=sp,scope=scope,weight=weight,groups=len(groups),blocks=blocks,
           core_records=counts[0],edge_records=counts[1],core_ESS_min=float(min(ess[0])),edge_ESS_min=float(min(ess[1])),
           core_ESS_median=float(np.median(ess[0])),edge_ESS_median=float(np.median(ess[1])),gate=gate,baseline_replay=True))
        for j,metric in enumerate(METRICS):
            for t,trait in enumerate(TRAITS):
                lo,hi=interval(d[:,j,t],gate)
                out["moments"].append(dict(species=sp,scope=scope,weight=weight,trait=trait,metric=metric,
                    reference=float(a[0,j,t]),peripheral=float(b[0,j,t]),difference=float(d[0,j,t]),lo=lo,hi=hi))
        # Exact symmetric change decomposition for each bin's second moment:
        # delta p*s = delta p * average severity + average p * delta severity.
        for k,name in enumerate(("low","middle","high")):
            for j,trait in enumerate(TRAITS):
                p0,p1=a[:,6+k,j],b[:,6+k,j]
                m0,m1=a[:,9+k,j],b[:,9+k,j]
                sev0=np.divide(m0,p0,out=np.full_like(m0,np.nan),where=p0>0)
                sev1=np.divide(m1,p1,out=np.full_like(m1,np.nan),where=p1>0)
                freq=(p1-p0)*(sev0+sev1)/2;sev=(p0+p1)*(sev1-sev0)/2
                ok=np.isfinite(freq)&np.isfinite(sev)
                np.testing.assert_allclose((freq+sev)[ok],(m1-m0)[ok],atol=1e-9)
                for term,v in (("frequency_component",freq),("conditional_magnitude_component",sev)):
                    lo,hi=interval(v,gate)
                    out["tail_components"].append(dict(species=sp,scope=scope,weight=weight,trait=trait,
                       bin=name,component=term,difference=float(v[0]),lo=lo,hi=hi))
def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(A.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    ln=F.labels(sn,tr,edges,nat,inv,"core95");li=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((li==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    x0,x1=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    z0,z1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(z0,[.2,.8],axis=0)
    a,_=M.make_pairs(sn,ln,x0,"native");b,_=M.make_pairs(si,li,x1,"introduced")
    c=local_strata(si,li)
    expected={"Cirsium arvense":(20,20,13),"Cirsium vulgare":(18,31,21)}
    assert (len(a),len(b),len(c))==expected[sp]
    for i,(scope,f0,z,g) in enumerate((("native_pairs",sn,z0,a),("introduced_pairs",si,z1,b),("introduced_local",si,z1,c))):
        run_scope(sp,scope,f0,z,g,cut,out,SEED+index*100+i)
def self_test():
    rng=np.random.default_rng(2)
    x=rng.normal(size=(60,3));w=np.ones(len(x))/len(x)
    cut=np.quantile(x,[.2,.8],axis=0)
    a=np.stack([summarize(q,np.ones(len(q))/len(q),cut) for q in np.array_split(x,3)])
    d=combine(a,np.ones((1,3))/3)[0]
    np.testing.assert_allclose(d[4],x.var(0),atol=1e-12)
    np.testing.assert_allclose(d[5],(x*x).mean(0),atol=1e-12)
    np.testing.assert_allclose(d[6:9].sum(0),1)
    print("PASS exact total variance, second-moment and class partition identities")
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("support","moments","tail_components")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for k,v in out.items():
        d=pd.DataFrame(v)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key","cell","block"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k=="support":print(d.to_string(index=False),flush=True)
        else:print(k+"\n"+d[d.trait=="chroma"].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source="authenticated 161089 S2",
        baseline_replays=144,aggregate_only=True,metrics=METRICS,bootstrap=B,
        method="exact equal-group mixture variance and native-scale squared moment partition; no new models or p-values; conditional pointwise bootstrap only; no causal or selection inference"),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
