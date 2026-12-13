"""Fixed measurement aggregation proxy sensitivity; aggregate only, no images."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
from itertools import product
import numpy as np
import pandas as pd
from scipy.special import rel_entr
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_archived_photo_eligibility as E
from analysis.v5 import part2_measured_head_provenance as H
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_historical_spatiotemporal_transfer as G

ROOT=Path("work/submission")
OUT=ROOT/"part2_head_aggregation_module_sensitivity"
PRIV=ROOT/"private"
HEAD_SHA="962e9d680b9dcbef4f2d1fd065334a6a9e445b496035f3665d43a270094be099"
COMP={"arvense":"d0f1ce813ace765a04158654c62f407703f0f7399878b838accb87d5e88eb038",
      "vulgare":"aea6114ca69da19ad1006869e257ccb50f8439c3a0f32d2a7672b57afd3897f5"}
ST=np.array(list(product(range(3),repeat=3)))
TRAITS=("chroma","angle","outline")
PROJECT={name:np.eye(3**len(ix))[np.ravel_multi_index(ST[:,ix].T,(3,)*len(ix))]
         for name,ix in (("chroma",(0,)),("angle",(1,)),("outline",(2,)),("angle_outline",(1,2)))}
CONTEXTS=("pooled","BIO4","annual_PC3","BIO4_month")
TOL=1e-9
SCOLS=[f"s{i}" for i in range(27)]

def open_verified(p,sha):
    assert H.hashfile(p)==sha
    z=ZipFile(p);assert z.testzip() is None
    return z

def component(f,sp):
    with open_verified(PRIV/f"component_{sp}.zip",COMP[sp]) as z:
        old=pd.read_csv(z.open("component_replay.csv")).set_index("component")
    assert old.index.is_unique and old.species.eq("Cirsium "+sp).all()
    lab=np.full(len(f),"",dtype=object);seen=set()
    for arm,prefix in (("native","N"),("introduced","I")):
        i=np.flatnonzero(f.range_state.to_numpy()==arm)
        a,_=G.occupied_components(f.latitude.to_numpy()[i],f.longitude.to_numpy()[i],500)
        lab[i]=[prefix+f"{v+1:03d}" for v in a]
        for v in np.unique(lab[i]):
            mask=lab==v;n=int(mask.sum());u=int(f.user_id[mask].nunique())
            if n>=100 and u>=20:
                s=old.loc[v];assert (n,u)==(int(s.records),int(s.observers))
                seen.add(v)
    assert seen==set(old.index) and (lab!="").all()
    return np.asarray(lab,str)

def contexts(f,native):
    x=f[B.CLIMATE].to_numpy(float);assert x.shape==(len(f),5) and np.isfinite(x).all()
    assert "chelsa_bio04" in B.CLIMATE
    a=x[:,list(B.CLIMATE).index("chelsa_bio04")]
    lo,hi=np.quantile(a[native],[.05,.95]);b=np.where(a<lo,"lo",np.where(a>hi,"hi","mid"))
    mu=x[native].mean(0);sd=x[native].std(0);assert (sd>0).all()
    x=(x-mu)/sd;_,_,v=np.linalg.svd(x[native],full_matrices=False)
    z=x@v[:3].T
    scale=z[native].std(0);assert (scale>0).all()
    pc=np.array([",".join(map(str,r)) for r in np.floor(z/scale+.5).astype(int)])
    month=pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.month.fillna(0).to_numpy(int)
    bm=np.array([f"{a}:{m}" if m else "UNKNOWN" for a,m in zip(b,month)])
    return (np.repeat("all",len(f)),b,pc,bm)

def tab(c,y,u,w,mask):
    i=np.flatnonzero(mask&(w>0))
    d=pd.DataFrame(dict(cell=c[i],state=y[i],u=u[i],w=w[i]))
    if not len(d):return pd.DataFrame(columns=["mass","obs","ess","records"]+SCOLS,index=pd.Index([],name="cell"))
    g=d.groupby("cell",sort=True)
    a=g.w.sum().rename("mass");n=g.u.nunique().rename("obs");r=g.size().rename("records")
    ow=d.groupby(["cell","u"]).w.sum().pow(2).groupby(level=0).sum()
    q=d.groupby(["cell","state"]).w.sum().unstack(fill_value=0).reindex(columns=range(27),fill_value=0)
    q.columns=SCOLS
    t=pd.concat([a,n,(a*a/ow).rename("ess"),r,q],axis=1)
    np.testing.assert_allclose(t[SCOLS].sum(1),t.mass,atol=TOL)
    assert (t.ess<=t.obs+TOL).all()
    return t

def summarize(key,tabs,full,out):
    # Four subgroup arms determine support and the one comparison weighting.
    totals=[float(t.mass.sum()) for t in tabs]
    levels=sorted(set.intersection(*[set(t.index[(t.obs>=10)&~t.index.str.contains("UNKNOWN")]) for t in tabs]))
    a=[t.reindex(levels) for t in tabs]
    mass=np.minimum.reduce([t.mass.to_numpy(float)/s for t,s in zip(a,totals)]) if levels and min(totals)>0 else np.array([])
    z=float(mass.sum())
    row=dict(**key,status="descriptive" if z>TOL else "no_common_support",eligible_cells=len(levels),shared_mass=z)
    for name,t,all_,s in zip(("native_strict","introduced_strict","native_other","introduced_other"),a,tabs,totals):
        row[name+"_records_total"]=int(all_.records.sum())
        row[name+"_records_supported"]=int(t.records.sum())
        row[name+"_original_mass"]=s
        row[name+"_retained"]=float(t.mass.sum()/s) if s>0 else 0.
    out["support"].append(row)
    groups=(("full",full[0].reindex(levels),full[1].reindex(levels)),
            ("strict",a[0],a[1]),("other",a[2],a[3]))
    if not levels or z<=TOL:
        out["scores"].extend(dict(**key,group=name,status="no_common_support") for name,_,_ in groups)
        return
    w=mass/z
    for j in (0,1):
        np.testing.assert_allclose(full[j].loc[levels,SCOLS],a[j][SCOLS]+a[j+2][SCOLS],atol=TOL)
    for group,n,i in groups:
        p=n[SCOLS].to_numpy(float)/n.mass.to_numpy(float)[:,None]
        q=i[SCOLS].to_numpy(float)/i.mass.to_numpy(float)[:,None]
        np.testing.assert_allclose(p.sum(1),1.,atol=TOL);np.testing.assert_allclose(q.sum(1),1.,atol=TOL)
        ps=(p*n.ess.to_numpy(float)[:,None]+1/27)/(n.ess.to_numpy(float)[:,None]+1)
        def tv(a,b):return float(.5*np.abs(a-b).sum())
        def ctv(a,b):return float(w@(.5*np.abs(a-b).sum(1)))
        score=dict(**key,group=group,status="descriptive",eligible_cells=len(levels),shared_mass=z,
                   native_records=int(n.records.sum()),introduced_records=int(i.records.sum()),
                   native_retained=float(n.mass.sum()/(full[0].mass.sum() if group=="full" else totals[0 if group=="strict" else 2])),
                   introduced_retained=float(i.mass.sum()/(full[1].mass.sum() if group=="full" else totals[1 if group=="strict" else 3])),
                   raw_joint_conditional_TV=ctv(q,p),raw_joint_marginal_TV=tv(w@q,w@p),
                   raw_joint_KL=float(w@rel_entr(q,p).sum(1)),native_zero_target_mass=float(w@np.where(p==0,q,0).sum(1)),
                   smooth_joint_conditional_TV=ctv(q,ps),smooth_joint_marginal_TV=tv(w@q,w@ps),smooth_joint_KL=float(w@rel_entr(q,ps).sum(1)))
        for name,x in PROJECT.items():
            r=q@x;s=p@x;ss=ps@x
            # Preserve smoothed native conditional association and match target margin.
            repl=ps*((r/ss)@x.T)
            np.testing.assert_allclose(repl@x,r,atol=TOL);np.testing.assert_allclose(repl.sum(1),1.,atol=TOL)
            gain=score["smooth_joint_conditional_TV"]-ctv(q,repl)
            kl=score["smooth_joint_KL"]-float(w@rel_entr(q,repl).sum(1))
            np.testing.assert_allclose(kl,w@rel_entr(r,ss).sum(1),atol=TOL)
            score.update({name+"_raw_marginal_TV":tv(w@r,w@s),
                name+"_raw_conditional_TV":ctv(r,s),name+"_smooth_conditional_TV_gain":gain,
                name+"_smooth_marginal_TV_gain":score["smooth_joint_marginal_TV"]-tv(w@q,w@repl),
                name+"_smooth_KL_gain":kl})
            if name in TRAITS:
                for k,v in enumerate(("low","middle","high")):score[name+"_"+v+"_difference"]=float(w@(r[:,k]-s[:,k]))
        out["scores"].append(score)
        for j,c in enumerate(levels):
            for k in range(27):
                out["states"].append(dict(**key,group=group,context_cell=c,state=k,weight_common=float(w[j]),
                    native=float(p[j,k]),introduced=float(q[j,k]),native_smooth=float(ps[j,k]),
                    native_ESS=float(n.ess.iloc[j]),native_mass=float(n.mass.iloc[j]),introduced_mass=float(i.mass.iloc[j])))

def self_test():
    H.self_test()
    c=np.repeat(["a","b"],54);u=np.arange(len(c)).astype(str);y=np.arange(len(c))%27;w=np.ones(len(c))/len(c)
    a=np.arange(len(c))%2==0;b=~a
    t=[tab(c,y,u,w,m) for m in (a,a,b,b)]
    full=[tab(c,y,u,w,np.ones(len(c),bool))]*2
    out={k:[] for k in ("support","scores","states")}
    summarize({},t,full,out)
    assert len(out["scores"])==3 and out["support"][0]["eligible_cells"]==2
    for r in out["scores"]:assert abs(r["raw_joint_conditional_TV"])<TOL
    out={k:[] for k in ("support","scores","states")}
    summarize({},[t[0].iloc[:0],*t[1:]],full,out)
    assert all(r["status"]=="no_common_support" for r in out["scores"])
    print("PASS identical four-arm support, exact full recombination, zero-gap and unsupported cases",flush=True)

def run():
    self_test();OUT.mkdir(parents=True,exist_ok=False)
    wild=pd.read_csv(PRIV/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique
    photos=E.recover_archive(wild)
    z=photos.groupby("obs_id").eligible.agg(archived_photos="size",eligible_photos="sum")
    assert (int(z.archived_photos.sum()),int(z.eligible_photos.sum()))==(466629,66145)
    del photos,wild
    raw=pd.read_csv(PRIV/"original-measured.csv.gz",usecols=["obs_id",*H.RAW,*H.NHEAD],dtype={"obs_id":str}).set_index("obs_id")
    assert raw.index.is_unique and len(raw)==406582
    with open_verified(PRIV/"head_provenance_reference.zip",HEAD_SHA) as zz:
        old=pd.read_csv(zz.open("head_count_summary.csv")).set_index(["species","range_state","scope"])
        rr=json.load(zz.open("receipt.json"))
        assert rr["S2"]==161089 and not rr["actual_head_link_validated"]
    out={k:[] for k in ("head_replay","support","scores","states")}
    total=0
    for sp in ("arvense","vulgare"):
        sn,si=B.load("Cirsium "+sp)
        assert (len(sn),len(si))==F.COUNTS[sp]
        f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
        total+=len(f);native=f.range_state.to_numpy()=="native"
        r=raw.loc[f.obs_id];ph=z.loc[f.obs_id]
        np.testing.assert_allclose(r[list(H.RAW)].to_numpy(float),f[list(F.COLS)].to_numpy(float),rtol=0,atol=1e-10)
        n=r[list(H.NHEAD)].to_numpy(float);assert np.isfinite(n).all() and (n>=1).all() and (n==np.floor(n)).all()
        one=(n==1).all(1);onephoto=ph.archived_photos.to_numpy()==1;strict=one&onephoto;elig=ph.eligible_photos.to_numpy()>0
        for arm,side in (("native",native),("introduced",~native)):
            for scope,m in (("full",side),("archive_eligible",side&elig)):
                val=dict(records=int(m.sum()),one_photo=int((m&onephoto).sum()),
                    one_usable_head_all_traits=int((m&one).sum()),one_photo_one_usable_head_all_traits=int((m&strict).sum()))
                for j,t in enumerate(("angle","chroma","outline")):val["one_usable_head_"+t]=int((m&(n[:,j]==1)).sum())
                ref=old.loc[("Cirsium "+sp,arm,scope)]
                assert all(v==int(ref[k]) for k,v in val.items())
                out["head_replay"].append(dict(species="Cirsium "+sp,range_state=arm,scope=scope,**val))
        comp=component(f,sp);u=f.user_id.to_numpy(str)
        y=f[list(F.COLS)].to_numpy(float)[:,[1,0,2]]
        lo,hi=np.quantile(y[native],[.2,.8],axis=0)
        st=np.ravel_multi_index(np.where(y<lo,0,np.where(y>hi,2,1)).T,(3,3,3))
        ctx=contexts(f,native)
        for mode in ("record","observer"):
            w=np.zeros(len(f))
            for side in (native,~native):w[side]=F.weights(u[side],mode)
            for scope,masks in (("whole",(native,~native)),("NA",(native&(comp=="N001"),(~native)&(comp=="I001")))):
                for name,c in zip(CONTEXTS,ctx):
                    full=[tab(c,st,u,w,m) for m in masks]
                    tabs=[tab(c,st,u,w,m&s) for s in (strict,~strict) for m in masks]
                    summarize(dict(species="Cirsium "+sp,geography=scope,weight=mode,context=name),tabs,full,out)
    assert total==161089 and len(out["head_replay"])==8 and len(out["support"])==32 and len(out["scores"])==96
    for k,v in out.items():
        t=pd.DataFrame(v);assert len(t)>0 and not set(t)&{"obs_id","user_id","photo_id","head_id","latitude","longitude","observed_on"}
        t.to_csv(OUT/(k+".csv"),index=False)
    rec=dict(status="COMPLETE_HEAD_AGGREGATION_SENSITIVITY",S2=total,source=297622,strict_records=25699,
        source_head_receipt_sha256=HEAD_SHA,rows={k:len(v) for k,v in out.items()},aggregate_only=True,
        actual_head_link_validated=False,sex_validated=False,stage_validated=False,external_image_requests=0,
        same_support_comparison=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n");print(json.dumps(rec),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:run()
