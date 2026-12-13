"""Common-head observation comparison. No record-level export."""
import itertools
import numpy as np
import pandas as pd

TRAITS = ("corolla_lab_chroma", "orientation_angle_degrees", "shape_aspect_ratio")
STATUS = ("colour_status", "orientation_status", "shape_status")
NAMES = ("chroma", "angle", "outline")
STAGES = ("A_original", "B_common_observations", "C_common_medians", "D_equal_observation_heads")
STATES = np.array(list(itertools.product(range(3), repeat=3)))
PROJECTIONS = {t: np.eye(3)[STATES[:, j]] for j,t in enumerate(NAMES)}
TOL = 1e-10


def state(y, lo, hi):
    y = np.asarray(y, float)
    assert y.ndim == 2 and y.shape[1] == 3 and np.isfinite(y).all()
    return np.ravel_multi_index(np.where(y < lo, 0, np.where(y > hi, 2, 1)).T, (3,3,3))


def replay(obs, heads, photos):
    """Only exact authenticated original S2 roster and full original donor table.

    Returns in-memory arrays aligned to obs, never serialized at record level.
    Original median/count rule is replayed before the finite physical gate.
    """
    keys = ["obs_id", "photo_id", "annotation_unit_id"]
    assert obs.obs_id.notna().all() and obs.obs_id.is_unique
    assert heads[keys].notna().all().all() and heads.annotation_unit_id.is_unique
    assert photos[["obs_id", "photo_id"]].notna().all().all() and photos.photo_id.is_unique
    ids = pd.Index(obs.obs_id)
    h = heads.loc[heads.obs_id.isin(ids)].copy()
    oi = ids.get_indexer(h.obs_id)
    assert len(np.unique(oi)) == len(ids) and (oi >= 0).all()
    pi = pd.Index(photos.photo_id).get_indexer(h.photo_id)
    assert (pi >= 0).all() and np.array_equal(photos.obs_id.to_numpy()[pi], h.obs_id.to_numpy())
    assert photos.eligible.notna().all() and pd.api.types.is_bool_dtype(photos.eligible)
    elig = photos.eligible.to_numpy()[pi]
    y = h[list(TRAITS)].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    ok = h[list(STATUS)].eq("usable").to_numpy() & ~np.isnan(y)
    orig = obs[[t+"_median" for t in TRAITS]].to_numpy(float)
    count = np.zeros((len(obs),3), dtype=int)
    for j,t in enumerate(TRAITS):
        g = pd.Series(y[ok[:,j],j]).groupby(oi[ok[:,j]])
        count[:,j] = g.size().reindex(np.arange(len(obs)), fill_value=0).to_numpy(int)
        med = g.median().reindex(np.arange(len(obs))).to_numpy(float)
        np.testing.assert_array_equal(count[:,j], obs[t+"_n_usable_heads"].to_numpy(float))
        np.testing.assert_allclose(med, orig[:,j], atol=TOL, rtol=0)
    assert (count > 0).all() and np.isfinite(orig).all() and ((orig[:,1]>=0)&(orig[:,1]<=180)).all()
    common = ok.all(1)
    valid = common & np.isfinite(y).all(1) & (y[:,1] >= 0) & (y[:,1] <= 180)
    raw_n = np.bincount(oi[common], minlength=len(obs))
    n = np.bincount(oi[valid], minlength=len(obs))
    eligible_n = np.bincount(oi[common & elig], minlength=len(obs))
    assert (raw_n <= count.min(1)).all() and (n <= raw_n).all()
    med = pd.DataFrame(y[valid]).groupby(oi[valid]).median().reindex(np.arange(len(obs))).to_numpy(float)
    assert np.array_equal(np.isfinite(med).all(1), n>0)
    # A head-level distribution with equal total weight per observation, not per head.
    native = obs.range_state.to_numpy()=="native"
    assert native.any() and (~native).any()
    lo,hi = np.quantile(orig[native],[.2,.8],axis=0)
    a = np.eye(27)[state(orig,lo,hi)]
    c = np.zeros_like(a); c[n>0] = np.eye(27)[state(med[n>0],lo,hi)]
    d = np.zeros_like(a)
    np.add.at(d, (oi[valid], state(y[valid],lo,hi)), 1/n[oi[valid]])
    np.testing.assert_allclose(d.sum(1),(n>0).astype(float),atol=TOL,rtol=0)
    np.testing.assert_allclose(c[n==1],d[n==1],atol=TOL,rtol=0)
    same_donors = (count == n[:,None]).all(1)
    np.testing.assert_allclose(orig[same_donors], med[same_donors], atol=TOL,rtol=0)
    one_each = (count==1).all(1)
    return dict(a=a,c=c,d=d,n=n,raw_n=raw_n,eligible_n=eligible_n,count=count,one_each=one_each,
                orig=orig,med=med,heads=len(h),invalid_common_heads=int((common & ~valid).sum()),lo=lo,hi=hi)


def compare(meta, cells, users, native, geographic, w, r, min_observers=10):
    """A-D same strata and weights. All outputs aggregate; no IDs/coordinates."""
    cells=np.asarray(cells,str);users=np.asarray(users,str);w=np.asarray(w,float)
    valid=r["n"]>0
    base=[geographic & side & (w>0) for side in (native,~native)]
    keep=[a & valid for a in base]
    totals=np.array([w[m].sum() for m in base+keep])
    row=dict(**meta,status="no_common_support",eligible_cells=0,shared_mass=0.)
    for label,m in zip(("native_full","introduced_full","native_common","introduced_common"),base+keep):
        row[label+"_records"]=int(m.sum())
        row[label+"_observers"]=int(len(set(users[m])))
    rows=[dict(**meta,stage=s,status="no_common_support") for s in STAGES]
    if (totals<=0).any():return row,rows,[]
    levels=[];mass=[];data=[]
    for g in sorted((set(cells[keep[0]]) & set(cells[keep[1]]))-{"UNKNOWN"}):
        k=[m&(cells==g) for m in base+keep]
        if min(len(set(users[x])) for x in k)<min_observers:continue
        mm=np.array([w[x].sum() for x in k]);common=float(np.min(mm/totals))
        if common<=0:continue
        levels.append(g);mass.append(common);data.append((k,mm))
    if not levels:return row,rows,[]
    mass=np.array(mass);alpha=float(mass.sum());mw=mass/alpha
    assert 0<alpha<=1+TOL
    row.update(status="descriptive",eligible_cells=len(levels),shared_mass=alpha)
    for j,label in enumerate(("native_full","introduced_full","native_common","introduced_common")):
        row[label+"_retained_mass"]=sum(d[1][j] for d in data)/totals[j]
    q=np.empty((4,len(levels),2,27))
    for j,(k,mm) in enumerate(data):
        for s in range(4):
            for i in range(2):
                z=i if s==0 else i+2
                v=(r["a"],r["a"],r["c"],r["d"])[s]
                q[s,j,i]=(w[k[z]]@v[k[z]])/mm[z]
    np.testing.assert_allclose(q.sum(-1),1,atol=TOL,rtol=0)
    avg=np.einsum("g,sgac->sac",mw,q)
    diff=avg[:,1]-avg[:,0]
    inc=np.diff(diff,axis=0)
    np.testing.assert_allclose(inc.sum(0),diff[-1]-diff[0],atol=TOL,rtol=0)
    states=[];rows=[]
    for s,name in enumerate(STAGES):
        v=dict(**meta,stage=name,status="descriptive",eligible_cells=len(levels),shared_mass=alpha,
               joint_marginal_TV=float(.5*abs(diff[s]).sum()),
               joint_conditional_TV=float(mw@(.5*abs(q[s,:,1]-q[s,:,0]).sum(1))))
        assert v["joint_marginal_TV"]<=v["joint_conditional_TV"]+TOL
        for t,x in PROJECTIONS.items():
            z=diff[s]@x
            for j,c in enumerate(("low","middle","high")):v[t+"_"+c+"_difference"]=float(z[j])
            v[t+"_marginal_TV"]=float(.5*abs(z).sum())
            if s:
                dd=inc[s-1]@x
                for j,c in enumerate(("low","middle","high")):v[t+"_"+c+"_increment"]=float(dd[j])
        rows.append(v)
        for k in range(27):states.append(dict(**meta,stage=name,state=k,native=float(avg[s,0,k]),introduced=float(avg[s,1,k])))
    return row,rows,states


def self_test():
    # Same-head donors, distinct donors, partially overlapping donors,
    # and multiple heads where the median is not an actual head state.
    rows=[];obs=[];photos=[]
    case=[([(10.,20.,1.),(99.,99.,9.)],[(1,1,1),(0,0,0)]),
          ([(10.,99.,9.),(99.,40.,9.),(99.,99.,1.2)],[(1,0,0),(0,1,0),(0,0,1)]),
          ([(20.,50.,1.1),(80.,60.,1.3)],[(1,1,1),(1,0,0)]),
          ([(10.,10.,.8),(40.,60.,1.4),(70.,110.,1.1)],[(1,1,1)]*3)]
    for side in ("native","introduced"):
        for j,(v,ok) in enumerate(case):
            oid=side+str(j);pid=oid+"p";photos.append(dict(obs_id=oid,photo_id=pid,eligible=True))
            v=np.array(v);ok=np.array(ok,bool)
            if side=="introduced":v[:,0]+=3
            ob=dict(obs_id=oid,range_state=side)
            for k,t in enumerate(TRAITS):ob[t+"_median"]=np.median(v[ok[:,k],k]);ob[t+"_n_usable_heads"]=int(ok[:,k].sum())
            obs.append(ob)
            for k in range(len(v)):
                h=dict(obs_id=oid,photo_id=pid,annotation_unit_id=oid+"h"+str(k))
                h.update(zip(TRAITS,v[k]));h.update(zip(STATUS,np.where(ok[k],"usable","unusable")));rows.append(h)
    obs=pd.DataFrame(obs);heads=pd.DataFrame(rows);photos=pd.DataFrame(photos)
    r=replay(obs,heads,photos);assert r["n"].tolist()==[1,0,1,3]*2
    assert r["med"][2,0]==20 and r["orig"][2,0]==50
    assert (r["c"][3]!=r["d"][3]).any()
    n=obs.range_state.eq("native").to_numpy();all_=np.ones(len(obs),bool)
    sup,scores,states=compare({},np.repeat("pooled",len(obs)),obs.obs_id,n,all_,np.ones(len(obs)),r,min_observers=2)
    assert sup["status"]=="descriptive" and len(scores)==4 and len(states)==108
    assert compare({},np.repeat("pooled",len(obs)),obs.obs_id,n,all_,np.ones(len(obs)),r,min_observers=4)[0]["status"]=="no_common_support"
    wrong=obs.copy();wrong.loc[0,TRAITS[0]+"_median"]+=1
    for o,h,p in ((wrong,heads,photos),(obs,pd.concat([heads,heads.iloc[[0]]]),photos),(obs,heads,photos.assign(obs_id="wrong"))):
        try: replay(o,h,p)
        except AssertionError:pass
        else:raise AssertionError("bad provenance accepted")
    return {"status":"PASS", "synthetic_observations":len(obs),"synthetic_heads":len(heads),"stages":len(scores),"aggregate_state_rows":len(states),"rejected_wrong_provenance_cases":3,"empirical_head_comparison":False}

if __name__=="__main__":
    import json
    print(json.dumps(self_test(),indent=2))
