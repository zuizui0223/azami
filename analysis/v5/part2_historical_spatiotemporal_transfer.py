"""Literature-anchored observational reciprocal transfer across geographic and recent time units.
Fixed equal-depth small-library RFF forests; aggregate outputs only.
"""
import argparse,csv,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.ensemble import RandomForestRegressor
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_forest_tail_ablation as A
from analysis.v5 import part2_forest_reciprocal as R

ROOT=Path("work/submission")
OUT=ROOT/"part2_historical_spatiotemporal_transfer"
EARTH=6371.0088
PRIOR={
 "components":("pr275_reference.zip","3171e4ab5f477b0c6c309202c0da1122873432323dfb9950a15acd45b75534d3"),
 "history":("pr279_reference.zip","1a4ba752c033bf46eb8f139a2a63a58aab26e484227cfb2e39c059325672d9a8"),
 "firstrecords":("firstrecords_reference.zip","f153b1637efb638f3b403a3d8784fbefe7142d8ca31f1c31cc0a4f798699591c")}
PERIODS=("early","late")
MODEL_NAMES=("own_M0","other_M0","own_RF","other_RF","adjusted_other")
PAIRS=(("other_RF","own_RF"),("adjusted_other","own_RF"),("own_M0","own_RF"),
       ("other_M0","other_RF"),("other_RF","adjusted_other"))
CATEGORIES=("same_space_other_period","other_space_same_period","other_space_other_period",
            "within_range_other_space_same_period","cross_range_same_period")
CATEGORY_PAIRS=((CATEGORIES[0],CATEGORIES[1]),(CATEGORIES[1],CATEGORIES[2]),
                (CATEGORIES[3],CATEGORIES[4]))

def occupied_components(lat,lon,distance):
    assert len(lat)==len(lon) and len(lat)>0
    assert np.isfinite(lat).all() and np.isfinite(lon).all()
    assert (abs(lat)<=90).all() and (abs(lon)<=180).all()
    row=np.minimum(np.floor((lat+90)*2).astype(int),359)
    col=np.floor(((lon+180)%360)*2).astype(int)
    cells,inv=np.unique(np.column_stack((row,col)),axis=0,return_inverse=True)
    y=np.deg2rad((cells[:,0]+.5)/2-90)
    x=np.deg2rad((cells[:,1]+.5)/2-180)
    xyz=np.column_stack((np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)))
    pairs=cKDTree(xyz).query_pairs(2*np.sin(distance/(2*EARTH)),output_type="ndarray")
    n=len(cells)
    graph=coo_matrix((np.ones(len(pairs),dtype=np.int8),(pairs[:,0],pairs[:,1])),shape=(n,n)).tocsr()
    k,lab=connected_components(graph,directed=False)
    size=np.bincount(lab[inv],minlength=k)
    order=np.lexsort((np.arange(k),-size))
    ids=np.empty(k,int);ids[order]=np.arange(k)
    result=ids[lab[inv]]
    assert len(result)==len(lat) and len(np.unique(result))==k
    return result, inv


def verified(key):
    name,digest=PRIOR[key];p=ROOT/"temp"/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest,key
    z=ZipFile(p);assert z.testzip() is None
    return z

def xyz(lat,lon):
    y,x=np.deg2rad(lat),np.deg2rad(lon)
    return np.column_stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)])

def anchor_labels(f,native,radius):
    sites=pd.read_csv("analysis/v5/public_site_anchors_2013.csv")
    assert len(sites)==10 and sites.site.is_unique and (sites.year==2008).all()
    out=np.full(len(f),"",dtype=object)
    for side,name in ((native,"native"),(~native,"introduced")):
        q=sites[sites.range_state==name]
        assert len(q)==5
        dist,j=cKDTree(xyz(q.latitude.to_numpy(),q.longitude.to_numpy())).query(
            xyz(f.latitude.to_numpy()[side],f.longitude.to_numpy()[side]))
        km=2*EARTH*np.arcsin(np.clip(dist/2,0,1))
        ix=np.flatnonzero(side)
        out[ix[km<=radius]]=q.site.to_numpy()[j[km<=radius]]
    return np.asarray(out,str)

def geographic(f,species,native,users):
    out=np.full(len(f),"",dtype=object)
    rows=[]
    with verified("components") as z:
        old=pd.read_csv(z.open("components.csv"))
        cov=pd.read_csv(z.open("coverage.csv"))
    sp="Cirsium "+species
    for side,name,prefix in ((native,"native","N"),(~native,"introduced","I")):
        ix=np.flatnonzero(side)
        label,cells=occupied_components(f.latitude.to_numpy()[side],f.longitude.to_numpy()[side],500)
        represented=0;eligible=0
        for k in np.unique(label):
            hit=label==k;ii=ix[hit]
            gid=prefix+f"{int(k)+1:03d}"
            out[ii]=gid
            nu=len(np.unique(users[ii]));n=len(ii)
            if n<100 or nu<20:continue
            r=old[(old.species==sp)&(old.distance_km==500)&(old.component==gid)]
            assert len(r)==1 and int(r.records.iloc[0])==n and int(r.observers.iloc[0])==nu
            assert int(r.occupied_cells.iloc[0])==len(np.unique(cells[hit]))
            represented+=n;eligible+=1
            rows.append(dict(species=sp,component=gid,range_state=name,records=n,observers=nu))
        v=cov[(cov.species==sp)&(cov.distance_km==500)&(cov.range_state==name)].iloc[0]
        assert (len(ix),len(np.unique(label)),represented,eligible)==tuple(map(int,
            [v.records,v.all_components,v.supported_records,v.supported_components]))
    assert (out!="").all()
    return np.asarray(out,str),rows

def history_audit(species,component_rows):
    # Read and validate existing dated scope context, not assign arrival dates to local records.
    sp="Cirsium "+species
    with verified("firstrecords") as z:
        first=pd.read_csv(z.open("focal_first_records.csv"))
        assert len(first)==33 and len(first[first.taxon==sp])=={"arvense":14,"vulgare":19}[species]
    with verified("history") as z:
        h=pd.read_csv(z.open("history.csv"))
    h=h[(h.species==sp)&(h.distance_km==500)].copy()
    for r in component_rows:
        if r["range_state"]!="introduced":continue
        v=h[h.target_component==r["component"]]
        assert len(v)>0 and int(v.records.sum())==r["records"]
        assert abs(v.record_fraction.sum()-1)<1e-8
    h["interpretation"]="documented geographic context only; no individual introduction age"
    first=first[first.taxon==sp].copy()
    return h,first

def cells(f):
    lat,lon=f.latitude.to_numpy(float),f.longitude.to_numpy(float)
    y=np.clip(np.floor(lat+90).astype(int),0,179);x=np.floor((lon+180)%360).astype(int)
    cid=y*360+x
    gf=np.array([F.stable_seed(("one_degree",int(k)))%4 for k in cid])
    b=(y//5)*72+x//5
    return cid,gf,b

def periods(f):
    year=pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float)
    p=np.full(len(f),"outside",dtype=object)
    p[(year>=2018)&(year<=2021)]="early";p[(year>=2022)&(year<=2025)]="late"
    return np.asarray(p,str)

def one_per(ix,u,seed,limit):
    rng=np.random.default_rng(seed);ix=ix[rng.permutation(len(ix))]
    _,first=np.unique(u[ix],return_index=True);q=ix[first]
    if len(q)>limit:q=rng.choice(q,limit,replace=False)
    assert len(q)==len(np.unique(u[q]))
    return np.sort(q)

def scaled(xa,xb,xt):
    mu=xa.mean(0);sd=xa.std(0);good=sd>1e-10
    def transform(v):
        q=(v-mu)/np.where(good,sd,1.)
        valid=np.all(np.abs(q[:,~good])<=1e-8,axis=1)
        q[:,~good]=0.
        return q,valid
    a,va=transform(xa);b,vb=transform(xb);t,vt=transform(xt)
    assert va.all()
    return a,b,t,vb,vt

def donor_prediction(x,y,e,aa,bb,tt,cell,depth,seed):
    a,b,t,vb,vt=scaled(x[aa],x[bb],x[tt])
    d=np.full(len(bb),np.nan)
    for k in np.unique(cell[bb]):
        test=(cell[bb]==k)&vb;train=cell[aa]!=k
        if test.any() and train.any():
            d[test]=cKDTree(a[train]).query(b[test])[0]
    good=np.isfinite(d)
    if good.sum()<max(16,depth//2):return None
    threshold=float(np.quantile(d[good],.95))
    dist=cKDTree(a).query(t)[0]
    support=vt&(dist<=threshold+1e-12)
    if not support.any():return None
    rf=RandomForestRegressor(n_estimators=32,min_samples_leaf=8,max_features=.8,
          max_samples=.8,bootstrap=True,random_state=seed,n_jobs=1)
    rf.fit(a,F.rff(y[aa]))
    base=e[bb].mean(0)
    p=np.zeros((len(tt),6));miss=0
    w=np.full(len(bb),1/len(bb))
    for tree in rf.estimators_:
        q,m=A.leaf_prob(tree.apply(b),tree.apply(t),e[bb],w)
        p+=q;miss+=m
    p=np.clip(p/len(rf.estimators_),0,1)
    assert np.all(p[:,:3]+p[:,3:]<=1+1e-10)
    return p.astype(np.float64),base,support,threshold,miss/(len(tt)*32)

def classes(donor,target,side):
    a,t=donor; b,s=target
    if donor==target:return []
    out=[]
    if a==b and t!=s:out.append(CATEGORIES[0])
    if a!=b and t==s:
        out.append(CATEGORIES[1]);out.append(CATEGORIES[3] if side[donor]==side[target] else CATEGORIES[4])
    if a!=b and t!=s:out.append(CATEGORIES[2])
    return out

def group_roster(labels,period,native,u,panel,depth):
    groups={};side={};coverage=[]
    for rr,name in ((native,"native"),(~native,"introduced")):
        for pr in (("all",) if panel=="all" else PERIODS):
            use=rr if pr=="all" else rr&(period==pr)
            missed=int((use&(labels=="")).sum())
            sparse_n=sparse_g=0
            for label in sorted(set(labels[use])-{""}):
                ii=np.flatnonzero(use&(labels==label));nu=len(np.unique(u[ii]))
                # Groups below reporting gate still counted in total coverage.
                if len(ii)<20 or nu<8:
                    sparse_n+=len(ii);sparse_g+=1;continue
                key=(label,pr)
                assert key not in groups
                eligible=nu>=2*depth+1
                coverage.append(dict(range_state=name,region=label,period=pr,records=len(ii),
                      observers=nu,status="candidate" if eligible else "insufficient_group_depth"))
                if eligible:groups[key]=ii;side[key]=name
            coverage.append(dict(range_state=name,region="uncovered_or_sparse",period=pr,
                records=missed+sparse_n,observers=np.nan,status="accounting_only",sparse_groups=sparse_g))
    return groups,side,coverage

def paired_stats(e,p,u,block,seed):
    result=[]
    for mode in ("record","observer"):
        w=F.weights(u,mode)
        obs,pm,loss=A.group_stats(e,p,w,block,seed)
        for j,ep in enumerate(A.ENDPOINTS):
            row=dict(weight=mode,endpoint=ep,observed=obs[0,j])
            for m in MODEL_NAMES:row[m+"_frequency"]=pm[m][0,j];row[m+"_brier"]=loss[m][0,j]
            for b,n in PAIRS:
                key=b+"__to__"+n
                d=loss[b]-loss[n];g=abs(obs-pm[b])-abs(obs-pm[n])
                lo,hi=A.interval(d,j);gl,gh=A.interval(g,j)
                row.update({key+"_brier_gain":d[0,j],key+"_brier_lo":lo,key+"_brier_hi":hi,
                            key+"_gap_gain":g[0,j],key+"_gap_lo":gl,key+"_gap_hi":gh})
            result.append(row)
        b,n="adjusted_other","own_RF"
        d=(loss[b]-loss[n]).mean(1)[:,None]
        g=(abs(obs-pm[b])-abs(obs-pm[n])).sum(1)[:,None]
        lo,hi=A.interval(d,0);gl,gh=A.interval(g,0)
        result.append(dict(weight=mode,endpoint="six_tail_summary",observed=np.nan,
             adjusted_other__to__own_RF_brier_gain=d[0,0],
             adjusted_other__to__own_RF_brier_lo=lo,adjusted_other__to__own_RF_brier_hi=hi,
             adjusted_other__to__own_RF_gap_gain=g[0,0],adjusted_other__to__own_RF_gap_lo=gl,
             adjusted_other__to__own_RF_gap_hi=gh,
             own_RF_gap_sum=abs(obs-pm["own_RF"])[0].sum(),
             other_RF_gap_sum=abs(obs-pm["other_RF"])[0].sum(),
             adjusted_other_gap_sum=abs(obs-pm["adjusted_other"])[0].sum(),
             own_M0_gap_sum=abs(obs-pm["own_M0"])[0].sum(),
             other_M0_gap_sum=abs(obs-pm["other_M0"])[0].sum()))
    return result

def contrast_summary(d,u,blocks,seed):
    # d: target-wise difference in average loss of supported donor category.
    rows=[]
    for mode in ("record","observer"):
        w=F.weights(u,mode);ids,iv=np.unique(blocks,return_inverse=True)
        mass=np.bincount(iv,weights=w)
        num=np.column_stack([np.bincount(iv,weights=w*d[:,k]) for k in range(6)])
        z=np.ones((1,len(ids)),int)
        if len(ids)>=8:
            z=np.vstack([z,np.random.default_rng(seed).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=F.BOOT)])
        a=(z@num)/(z@mass)[:,None]
        a=np.column_stack([a,a.mean(1)])
        for j,ep in enumerate(A.ENDPOINTS+("six_tail_summary",)):
            lo,hi=A.interval(a,j);rows.append(dict(weight=mode,endpoint=ep,brier_difference=a[0,j],lo=lo,hi=hi))
    return rows

def evaluate_panel(species,scheme,panel,depth,labels,period,native,x,y,e,u,cell,gf,block):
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
    scores=[];pairs=[];contrasts=[]
    for target in sorted(groups):
        tmeta=dict(**meta,target=target[0],target_period=target[1],target_range=side[target])
        target_sampled=sum(len(s[target][1]) for s,_ in folds if target in s)
        for donor in sorted(groups):
            ix=[];pp={k:[] for k in MODEL_NAMES};own_supported=0
            dmeta=dict(**tmeta,donor=donor[0],donor_period=donor[1],donor_range=side[donor],
                       same_space=donor[0]==target[0],same_period=donor[1]==target[1],
                       same_range=side[donor]==side[target])
            for sample,pred in folds:
                if target not in sample or target not in pred:continue
                sl,tt=sample[target]
                own=pred[target];own_supported+=int(own[2][sl].sum())
                if donor not in pred:continue
                other=pred[donor];ok=own[2][sl]&other[2][sl]
                if not ok.any():continue
                ip=tt[ok];ix.append(ip)
                a,b=own[0][sl][ok],other[0][sl][ok]
                pp["own_RF"].append(a);pp["other_RF"].append(b)
                pp["own_M0"].append(np.broadcast_to(own[1],a.shape))
                pp["other_M0"].append(np.broadcast_to(other[1],b.shape))
                pp["adjusted_other"].append(R.adjust_prior(b,other[1],own[1]))
            if not ix:
                pairs.append(dict(**dmeta,status="no_bilateral_support",sampled_targets=target_sampled,
                                  own_supported=own_supported,bilateral_records=0));continue
            ii=np.concatenate(ix);nu=len(np.unique(u[ii]))
            row=dict(**dmeta,sampled_targets=target_sampled,own_supported=own_supported,
                  bilateral_records=len(ii),bilateral_observers=nu,blocks=len(np.unique(block[ii])),
                  bilateral_fraction=len(ii)/max(1,target_sampled))
            if len(ii)<32 or nu<8:
                pairs.append(dict(**row,status="insufficient_bilateral_support"));continue
            pairs.append(dict(**row,status="scored"))
            ps={k:np.concatenate(v) for k,v in pp.items()}
            for v in paired_stats(e[ii],ps,u[ii],block[ii],F.stable_seed((species,scheme,panel,depth,target,donor))):
                scores.append(dict(**row,**v))
        # Within-target matched donor-category mean loss, not treating donor pairs as replicates.
        parts={p:[] for p in CATEGORY_PAIRS};inds={p:[] for p in CATEGORY_PAIRS}
        depths={p:[] for p in CATEGORY_PAIRS}
        for sample,pred in folds:
            if target not in sample or target not in pred:continue
            sl,tt=sample[target];own=pred[target]
            sums={k:np.zeros((len(tt),6)) for k in CATEGORIES};ns={k:np.zeros(len(tt),int) for k in CATEGORIES}
            for donor,other in pred.items():
                cat=classes(donor,target,side)
                if not cat:continue
                ok=other[2][sl]&own[2][sl]
                if not ok.any():continue
                q=R.adjust_prior(other[0][sl][ok],other[1],own[1])
                loss=(q-e[tt[ok]])**2
                for k in cat:sums[k][ok]+=loss;ns[k][ok]+=1
            for a,b in CATEGORY_PAIRS:
                ok=(ns[a]>0)&(ns[b]>0)
                if ok.any():
                    parts[(a,b)].append(sums[b][ok]/ns[b][ok,None]-sums[a][ok]/ns[a][ok,None])
                    inds[(a,b)].append(tt[ok]);depths[(a,b)].append(np.column_stack([ns[a][ok],ns[b][ok]]))
        for a,b in CATEGORY_PAIRS:
            cmeta=dict(**tmeta,category_a=a,category_b=b)
            if not inds[(a,b)]:
                contrasts.append(dict(**cmeta,status="no_matched_category_support"));continue
            ii=np.concatenate(inds[(a,b)]);nn=np.concatenate(depths[(a,b)])
            cmeta.update(records=len(ii),observers=len(np.unique(u[ii])),blocks=len(np.unique(block[ii])),
                         mean_donors_a=float(nn[:,0].mean()),mean_donors_b=float(nn[:,1].mean()))
            if len(ii)<32 or cmeta["observers"]<8:
                contrasts.append(dict(**cmeta,status="insufficient_matched_support"));continue
            for v in contrast_summary(np.concatenate(parts[(a,b)]),u[ii],block[ii],
                         F.stable_seed((species,scheme,panel,depth,target,a,b))):
                contrasts.append(dict(**cmeta,status="scored",**v))
    return ([dict(**meta,**r) for r in coverage],fold_rows,pairs,scores,contrasts)

def run(species,scheme,depth):
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as clock
    sn,si=B.load("Cirsium "+species)
    assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    native=f.range_state.to_numpy()=="native";u=f.user_id.astype(str).to_numpy()
    component,component_rows=geographic(f,species,native,u)
    if scheme=="component":labels=component
    elif scheme=="nested_tdwg3":
        code=f.tdwg_level3_code.fillna("").astype(str).to_numpy()
        labels=np.asarray([a+":"+b if b and b.lower() not in ("nan","none") else "" for a,b in zip(component,code)])
    else:
        assert species=="arvense"
        labels=anchor_labels(f,native,int(scheme.split("_")[1]))
    annual=f[B.CLIMATE].to_numpy(float)
    xx,m,complete,_=clock.build_climate(f);assert complete.all()
    phase=(m+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    x=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),xx[np.arange(len(xx)),m])[A.FULL]
    assert x.shape==(len(f),10) and np.isfinite(x).all()
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    e=A.tails(y,*np.quantile(y[native],[.2,.8],axis=0))
    cell,gf,block=cells(f);per=periods(f)
    history,first=history_audit(species,component_rows)
    OUT.mkdir(parents=True,exist_ok=True)
    results=[[] for _ in range(5)]
    for panel in ("all","recent"):
        for k,rows in enumerate(evaluate_panel(species,scheme,panel,depth,labels,per,native,x,y,e,u,cell,gf,block)):
            results[k].extend(rows)
        print(species,scheme,depth,panel,"completed",flush=True)
    names=("coverage","folds","pair_support","scores","matched_category")
    for name,rows in zip(names,results):
        pd.DataFrame(rows if rows else [{"status":"no_rows"}]).to_csv(OUT/(name+".csv"),index=False)
    history.to_csv(OUT/"historical_context.csv",index=False);first.to_csv(OUT/"first_documentation.csv",index=False)
    pd.DataFrame(component_rows).to_csv(OUT/"component_replay.csv",index=False)
    time=[]
    for side,name in ((native,"native"),(~native,"introduced")):
        for k in ("early","late","outside"):
            ii=side&(per==k);time.append(dict(range_state=name,period=k,records=int(ii.sum()),
                            in_geographic_scope=int((ii&(labels!="")).sum())))
    pd.DataFrame(time).to_csv(OUT/"time_coverage.csv",index=False)
    summary=dict(species=species,scheme=scheme,depth=depth,original_records=len(f),
                 native_records=int(native.sum()),introduced_records=int((~native).sum()),
                 rows={n:len(r) for n,r in zip(names,results)},context_rows=len(history),
                 source_site_anchors=10 if scheme.startswith("anchor_") else 0,
                 scope="exploratory observational transfer; no ancestry, introduction age or fitness inference")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)

def self_test():
    # Spherical antimeridian and grouping identity; strict observer/cell separation.
    a=np.array([0.,0.,0.]);b=np.array([179.8,-179.8,0.])
    lab,_=occupied_components(a,b,500);assert lab[0]==lab[1] and lab[0]!=lab[2]
    rng=np.random.default_rng(31);n=160
    x=rng.normal(size=(n,10));x[:,0]=1
    y=np.column_stack([x[:,1],x[:,2],x[:,3]])
    e=A.tails(y,*np.quantile(y,[.2,.8],axis=0));cell=np.arange(n)%20
    a,b,t=np.arange(32),np.arange(32,64),np.arange(64,160)
    q=donor_prediction(x,y,e,a,b,t,cell,32,7)
    assert q is not None and q[0].shape==(len(t),6)
    x[t,0]=2
    assert donor_prediction(x,y,e,a,b,t,cell,32,7) is None
    u=np.array([str(i//2) for i in range(n)])
    ix=one_per(np.arange(n),u,9,32);assert len(ix)==len(set(u[ix]))==32
    # Exercise matched and pair statistics with valid disjoint synthetic target sample.
    p={m:e[t]*.8+.1 for m in MODEL_NAMES}
    v=paired_stats(e[t],p,u[t],cell[t],2)
    assert len(v)==14 and all(abs(z["adjusted_other__to__own_RF_brier_gain"])<1e-12 for z in v)
    print("PASS component, constant-axis support, observer depth, paired scores")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--species",choices=tuple(F.COUNTS))
    p.add_argument("--scheme",choices=("component","nested_tdwg3","anchor_100","anchor_250"))
    p.add_argument("--depth",type=int,choices=(32,64))
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.species and a.scheme and a.depth:run(a.species,a.scheme,a.depth)
    else:p.error("--species, --scheme and --depth required")
