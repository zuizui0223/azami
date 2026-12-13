"""Matched-anchor three-model support, original regional median control.

The fold builder is an exact copy of the PR309 pre-scoring block. No new
predictors or model settings. Only aggregate, supported regional labels exit.
"""
import argparse, hashlib, itertools, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

ROOT=Path("work/submission")
OUT=ROOT/"part2_matched_anchor_reciprocal"
MIN_N,MIN_U=32,8
TOL=1e-8
EPS=1e-10
EP=tuple(f"{a}20_{b}" for a in ("low","high") for b in ("angle","chroma","outline"))
PINS={
("arvense",32):(16651219937,"c14c09ba735e1c923d5b6b9babdd3fa87e754870c765395974b1193ca393a448"),
("arvense",64):(16652815665,"1b22a203cd7b9a6ecd537e4f4d79be35757f0792b3af8c9f7da0fcb7c9955774"),
("vulgare",32):(16652711627,"591e8f2bd35452592bda58e7784506275f599ce7185c7cfac89bc69692e889e1"),
("vulgare",64):(16652486906,"7996cc40754d6ae84d448492a8761d3ee7678d19bc1d18507769461cce2e9f27")}
SRC_BLOB="f1e4f1650324573b55bbcac924b0a1f47ae00777"

def build_folds(species,scheme,panel,depth,labels,period,native,x,y,e,u,cell,gf,block):
    from analysis.v5.part2_historical_spatiotemporal_transfer import F, group_roster, one_per, donor_prediction
    groups,side,coverage=group_roster(labels,period,native,u,panel,depth)
    meta=dict(species=species,scheme=scheme,panel=panel,depth=depth)
    buckets=F.observer_bucket(u);folds=[];fold_rows=[]
    # Store predictions only for outcome-independent target subsamples. No individual output.
    for g in range(4):
      for h in range(2):
        train={};sample={};chunks=[];offset=0
        for key,ii in groups.items():
            test=ii[(gf[ii]==g)&(buckets[ii]%2==h)]
            tt=one_per(test,u,F.stable_seed((species,scheme,panel,depth,key,g,h,"target")),64)
            if len(tt):
                sample[key]=(slice(offset,offset+len(tt)),tt)
                chunks.append(tt);offset+=len(tt)
            a=ii[(gf[ii]!=g)&(buckets[ii]==1-h)]
            b=ii[(gf[ii]!=g)&(buckets[ii]==3-h)]
            aa=one_per(a,u,F.stable_seed((species,scheme,panel,depth,key,g,h,"structure")),depth)
            bb=one_per(b,u,F.stable_seed((species,scheme,panel,depth,key,g,h,"donor")),depth)
            if min(len(aa),len(bb))==depth:train[key]=(aa,bb)
            fold_rows.append(dict(**meta,region=key[0],period=key[1],range_state=side[key],geo_fold=g,observer_half=h,
                  target_roster=len(test),sampled_targets=len(tt),structure=len(aa),calibration=len(bb),
                  status="eligible" if key in train else "insufficient_donor_depth"))
        if not chunks:continue
        tt=np.concatenate(chunks);pred={}
        for key,(aa,bb) in train.items():
            assert not set(u[aa])&set(u[bb]) and not set(u[aa])&set(u[tt]) and not set(u[bb])&set(u[tt])
            assert not set(cell[aa])&set(cell[tt]) and not set(cell[bb])&set(cell[tt])
            p=donor_prediction(x,y,e,aa,bb,tt,cell,depth,F.stable_seed((species,scheme,panel,depth,key,g,h)))
            rec=dict(**meta,region=key[0],period=key[1],range_state=side[key],geo_fold=g,observer_half=h)
            if p is None:
                fold_rows.append(dict(**rec,status="model_support_gate"));continue
            pred[key]=p
            fold_rows.append(dict(**rec,status="scored_model",threshold=p[3],fallback=p[4],supported_sampled_targets=int(p[2].sum())))
        folds.append((sample,pred))
    return groups,side,coverage,folds,fold_rows


def view(folds,target,models):
    """One target's exact shared observations; prediction arrays remain in memory."""
    ii=[]; p={k:[] for k in models};base={k:[] for k in models}
    for sample,pred in folds:
        if target not in sample or any(k not in pred for k in models):continue
        sl,tt=sample[target]
        ok=np.logical_and.reduce([pred[k][2][sl] for k in models])
        if not ok.any():continue
        ii.append(tt[ok])
        for k in models:
            a,b=pred[k][:2]
            p[k].append(a[sl][ok]);base[k].append(np.broadcast_to(b,(int(ok.sum()),6)))
    ids=np.concatenate(ii) if ii else np.empty(0,int)
    assert len(np.unique(ids))==len(ids)
    def stack(v):
        return {k:np.concatenate(a) if len(a) else np.empty((0,6)) for k,a in v.items()}
    return ids,stack(p),stack(base)

def weight(u,mode):
    if mode=="record":return np.full(len(u),1/len(u))
    _,ix,n=np.unique(u,return_inverse=True,return_counts=True)
    return 1./(len(n)*n[ix])

def arm_info(v,u,block):
    ii=v[0]
    return (len(ii),len(np.unique(u[ii])),len(np.unique(block[ii])))

def status(info):
    return "scored" if info[0]>=MIN_N and info[1]>=MIN_U else "no_bilateral_support" if info[0]==0 else "insufficient_bilateral_support"

def cells(v,a,b,u,mode):
    ix,p,m=v;w=weight(u[ix],mode)
    return w@p[a],w@p[b],w@m[a],w@m[b]

def interaction(aa,ba,ab,bb):
    j=(bb-ba)-(ab-aa)
    np.testing.assert_allclose(j,(bb-ab)-(ba-aa),atol=EPS,rtol=0)
    return j

def triplet_scores(va,vb,vc,a,b,c,u,block,meta):
    """A has a true triple intersection; B,C retain their reciprocal pair support."""
    info=[arm_info(v,u,block) for v in (va,vb,vc)]
    cover=dict(**meta)
    for name,q in zip(("anchor","cross","within"),info):
        cover.update({name+"_records":q[0],name+"_observers":q[1],name+"_blocks":q[2]})
    cover["status"]="descriptive" if all(status(q)=="scored" for q in info) else "insufficient_triplet_support"
    if cover["status"]!="descriptive":return cover,[]
    assert not (set(va[0])&set(vb[0]) or set(va[0])&set(vc[0]) or set(vb[0])&set(vc[0]))
    out=[]
    for mode in ("record","observer"):
        aa,ba,aa0,ba0=cells(va,a,b,u,mode)
        aa2,ca,aa02,ca0=cells(va,a,c,u,mode)
        np.testing.assert_array_equal(aa,aa2);np.testing.assert_array_equal(aa0,aa02)
        ab,bb,ab0,bb0=cells(vb,a,b,u,mode)
        ac,cc,ac0,cc0=cells(vc,a,c,u,mode)
        jc,jw=interaction(aa,ba,ab,bb),interaction(aa,ca,ac,cc)
        mc,mw=interaction(aa0,ba0,ab0,bb0),interaction(aa0,ca0,ac0,cc0)
        rc,rw=jc-mc,jw-mw
        vs=dict(AA=aa,BA=ba,CA=ca,AB=ab,BB=bb,AC=ac,CC=cc,
            AA_M0=aa0,BA_M0=ba0,CA_M0=ca0,AB_M0=ab0,BB_M0=bb0,AC_M0=ac0,CC_M0=cc0,
            J_cross=jc,J_within=jw,J_cross_M0=mc,J_within_M0=mw,J_cross_minus_M0=rc,J_within_minus_M0=rw,
            delta_signed_J=jc-jw,delta_abs_J=abs(jc)-abs(jw),
            delta_signed_J_minus_M0=rc-rw,delta_abs_J_minus_M0=abs(rc)-abs(rw))
        for ep,j in zip(EP,range(6)):
            out.append(dict(**cover,weight=mode,endpoint=ep,**{k:float(v[j]) for k,v in vs.items()}))
    return cover,out

def count_int(value):
    """Read integer-valued archived CSV count (possibly '99.0'), never truncate."""
    x=float(value)
    assert np.isfinite(x) and x>=0 and x==np.floor(x),"invalid archived count"
    return int(x)

def replay_and_candidates(folds,pairs,scores,e,u,block,panel,meta):
    """Exact archived same-period support and original RF/M0 point replay."""
    pairs=pairs[(pairs.panel==panel)&(pairs.target_period==pairs.donor_period)].copy()
    scores=scores[(scores.panel==panel)&(scores.target_period==scores.donor_period)&scores.endpoint.isin(EP)].copy()
    key=["target","target_period","donor","donor_period"]
    assert not pairs.duplicated(key).any() and not scores.duplicated(key+["weight","endpoint"]).any()
    olds=scores.set_index(key+["weight","endpoint"])
    ncheck=0;maxerr=0.;pairs0={}
    for row in pairs.itertuples(index=False):
        a=(row.target,row.target_period);b=(row.donor,row.donor_period)
        v=view(folds,a,tuple(dict.fromkeys((a,b))));ii,p,m=v
        own=sum(int(pred[a][2][sample[a][0]].sum()) for sample,pred in folds if a in sample and a in pred)
        sampled=sum(len(sample[a][1]) for sample,pred in folds if a in sample)
        q=arm_info(v,u,block)
        assert (own,sampled,q[0])==(count_int(row.own_supported),count_int(row.sampled_targets),count_int(row.bilateral_records)),(a,b,"support count")
        assert status(q)==row.status,(a,b,"support status")
        if q[0]:
            assert q[1]==count_int(row.bilateral_observers) and q[2]==count_int(row.blocks)
        pairs0[a,b]=row
        if row.status!="scored":continue
        for mode in ("record","observer"):
            w=weight(u[ii],mode);truth=e[ii]
            metrics={"observed":w@truth}
            for label,z in (("own_RF",p[a]),("other_RF",p[b]),("own_M0",m[a]),("other_M0",m[b])):
                metrics[label+"_frequency"]=w@z
                metrics[label+"_brier"]=w@((z-truth)**2)
            q0=olds.loc[(a[0],a[1],b[0],b[1],mode)].loc[list(EP)]
            for name,values in metrics.items():
                d=np.abs(values-q0[name].to_numpy(float));ncheck+=len(d);maxerr=max(maxerr,float(d.max()))
                assert (d<=TOL).all(),(a,b,mode,name,float(d.max()))
    rows=[];coverage=[]
    for a in sorted({a for a,b in pairs0}):
        cross=[];within=[]
        for aa,b in sorted(pairs0):
            if aa!=a or a==b:continue
            z,r=pairs0[a,b],pairs0[b,a]
            if z.status==r.status=="scored":
                (within if z.target_range==z.donor_range else cross).append(b)
        for b,c in itertools.product(cross,within):
            va=view(folds,a,(a,b,c));vb=view(folds,b,(a,b));vc=view(folds,c,(a,c))
            ab,ac=pairs0[a,b],pairs0[a,c]
            lower=max(0,(count_int(ab.bilateral_records)+count_int(ac.bilateral_records)-count_int(ab.own_supported)))
            upper=min(count_int(ab.bilateral_records),count_int(ac.bilateral_records))
            assert lower<=len(va[0])<=upper
            assert len(vb[0])==count_int(pairs0[b,a].bilateral_records) and len(vc[0])==count_int(pairs0[c,a].bilateral_records)
            info=dict(**meta,panel=panel,period=a[1],anchor=a[0],anchor_range=ab.target_range,
                cross_partner=b[0],within_partner=c[0],anchor_cross_records=count_int(ab.bilateral_records),
                anchor_within_records=count_int(ac.bilateral_records),anchor_own_supported=count_int(ab.own_supported),
                intersection_lower=lower,intersection_upper=upper)
            cr,s=triplet_scores(va,vb,vc,a,b,c,u,block,info)
            if lower>=MIN_N:assert cr["status"]=="descriptive","guaranteed support failed"
            coverage.append(cr);rows.extend(s)
    receipt=dict(**meta,panel=panel,prior_directed_pairs=len(pairs),prior_scored_pairs=int(pairs.status.eq("scored").sum()),numeric_checks=ncheck,max_replay_error=maxerr,
        triplets=len(coverage),supported_triplets=sum(x["status"]=="descriptive" for x in coverage))
    return coverage,rows,receipt

def self_test():
    assert count_int('99.0')==99 and count_int('427')==427 and count_int(0)==0
    for v in ('99.5','nan','inf','-1'):
        try: count_int(v)
        except AssertionError: pass
        else: raise AssertionError('non-integer archived count accepted')
    # Two folds; A has distinct AB/AC supports, actual triple shares two A rows per fold.
    a,b,c=("A","all"),("B","all"),("C","all");folds=[]
    for j in range(2):
        idx=np.arange(12)+12*j;sample={a:(slice(0,4),idx[:4]),b:(slice(4,8),idx[4:8]),c:(slice(8,12),idx[8:])}
        pred={}
        for k,v,s in ((a,.2,[1]*12),(b,.4,[1,1,0,1]+[1]*8),(c,.5,[0,1,1,1]+[1]*8)):
            p=np.full((12,6),v);p[:,3:]=v/2
            pred[k]=(p,np.mean(p,axis=0),np.asarray(s,bool),1.,0.)
        folds.append((sample,pred))
    v=view(folds,a,(a,b,c))
    np.testing.assert_array_equal(v[0],[1,3,13,15])
    assert len(view(folds,a,(a,b))[0])==6 and len(view(folds,a,(a,c))[0])==6
    # Verify strict small-support gate then exercise actual aggregation with expanded synthetic unique rows.
    u=np.array([str(i) for i in range(24)]);block=np.arange(24)%8
    cr,rows=triplet_scores(v,view(folds,b,(a,b)),view(folds,c,(a,c)),a,b,c,u,block,{})
    assert cr["status"]=="insufficient_triplet_support" and not rows
    rng=np.random.default_rng(47);u=np.array([str(i) for i in range(120)]);block=np.arange(120)%10
    views=[]
    for j,ks in enumerate(((a,b,c),(a,b),(a,c))):
        ii=np.arange(j*40,(j+1)*40);p={k:rng.uniform(.05,.4,(40,6)) for k in ks};m={k:np.broadcast_to(p[k].mean(0),(40,6)) for k in ks}
        views.append((ii,p,m))
    cr,rows=triplet_scores(*views,a,b,c,u,block,{})
    assert cr["status"]=="descriptive" and len(rows)==12
    for q in rows:
        np.testing.assert_allclose(q["J_cross"],q["BB"]-q["AB"]-q["BA"]+q["AA"],atol=EPS)
        np.testing.assert_allclose(q["J_within"],q["CC"]-q["AC"]-q["CA"]+q["AA"],atol=EPS)
        np.testing.assert_allclose(q["delta_abs_J_minus_M0"],abs(q["J_cross"]-q["J_cross_M0"])-abs(q["J_within"]-q["J_within_M0"]),atol=EPS)
    print("PASS exact triple intersection, common anchor weights, unsupported case and four-cell identities")

def run(species,depth):
    from analysis.v5 import part2_historical_spatiotemporal_transfer as H
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as C
    F,A=H.F,H.A
    raw=Path(H.__file__).read_bytes()
    assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==SRC_BLOB
    aid,sha=PINS[species,depth];p=ROOT/"temp"/"prior_regional.zip"
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with ZipFile(p) as z:
        assert z.testzip() is None
        old_pairs=pd.read_csv(z.open("pair_support.csv"),keep_default_na=False)
        old_scores=pd.read_csv(z.open("scores.csv"))
        receipt=json.load(z.open("summary.json"))
    assert receipt["species"]==species and receipt["scheme"]=="nested_tdwg3" and receipt["depth"]==depth
    sn,si=B.load("Cirsium "+species);assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    native=f.range_state.eq("native").to_numpy();u=f.user_id.astype(str).to_numpy()
    comp,_=H.geographic(f,species,native,u)
    code=f.tdwg_level3_code.fillna("").astype(str).to_numpy()
    labels=np.asarray([a+":"+b if b and b.lower() not in ("nan","none") else "" for a,b in zip(comp,code)])
    annual=f[B.CLIMATE].to_numpy(float);xx,m,complete,_=C.build_climate(f);assert complete.all()
    phase=(m+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    x=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),xx[np.arange(len(xx)),m])[A.FULL]
    assert x.shape==(len(f),10) and np.isfinite(x).all()
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    e=A.tails(y,*np.quantile(y[native],[.2,.8],axis=0))
    assert tuple(A.ENDPOINTS)==EP
    cell,gf,block=H.cells(f);period=H.periods(f)
    coverage=[];scores=[];replays=[]
    for panel in ("all","recent"):
        groups,side,_,folds,_=build_folds(species,"nested_tdwg3",panel,depth,labels,period,native,x,y,e,u,cell,gf,block)
        c,s,r=replay_and_candidates(folds,old_pairs,old_scores,e,u,block,panel,dict(species=species,depth=depth,scheme="nested_tdwg3"))
        coverage+=c;scores+=s;replays.append(r);print(json.dumps(r),flush=True)
    assert len(scores)==12*sum(x["status"]=="descriptive" for x in coverage)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (("coverage",coverage),("scores",scores),("replay",replays)):
        pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE_MATCHED_ANCHOR_MEDIAN_CONTROL",species=species,depth=depth,records=len(f),
        prior_artifact=aid,prior_sha256=sha,original_fold_blob=SRC_BLOB,rows={"coverage":len(coverage),"scores":len(scores),"replay":len(replays)},
        actual_triple_support=True,common_head_outcome=False,aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--species",choices=("arvense","vulgare"));p.add_argument("--depth",type=int,choices=(32,64));a=p.parse_args()
    if a.self_test:self_test()
    elif a.species and a.depth:run(a.species,a.depth)
    else:p.error("species and depth required")
