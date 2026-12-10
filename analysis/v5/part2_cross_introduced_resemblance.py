"""Climate-phenotype distribution correspondence among disjunct introduced sites.
Authenticated PR219 loader; fixed cohort, bandwidth, scopes and support.
No region identifiers, individual records or coordinates exported.
"""
import argparse
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5 import part2_native_repertoire_breadth as B

R,E=B.R,B.E
OUT=B.ROOT/"part2_cross_introduced_resemblance"
SEED=20261210
H=.5
FREQ=512
BOOT=399
MIN_USERS=8
MIN_BLOCKS=8
TRAITS=B.TRAITS
CLIMATE=B.CLIMATE
ENDPOINTS=("joint","trait_1","trait_2","trait_3","joint_freq_first","joint_freq_second")
SCOPES=("II_cross_destination","II_same_destination","NN","NI","II_cross_destination_core95_exterior")

def features(z,omega):
    a=z@omega
    return np.concatenate([np.cos(a),np.sin(a)],axis=1)/np.sqrt(omega.shape[1])

def build_nodes(f,scale,omega):
    """Disjoint observer halves globally. Each unit keeps raw observations."""
    f=f.reset_index(drop=True).copy()
    f["b"]=R.block(f)
    f["ilat"]=np.clip(np.floor(f.latitude.to_numpy()+90),0,179).astype(int)
    f["ilon"]=np.floor((f.longitude.to_numpy()+180)%360).astype(int)
    assert f.tdwg1.notna().all()
    f["destination"]=f.tdwg1.astype(str)
    y=(f[TRAITS].to_numpy(float)-scale[0])/scale[1]
    c=(f[CLIMATE].to_numpy(float)-scale[2])/scale[3]
    geo=R.unit(f.latitude,f.longitude)
    users=f.user_id.to_numpy()
    halves=E.obs_fold(users)
    keys=["range_state","destination","b","ilat","ilon"]
    rows=[];vectors=[{k:[] for k in ENDPOINTS} for _ in range(2)]
    coverage={}
    for key,ii in f.groupby(keys,sort=True).indices.items():
        ii=np.asarray(ii)
        r,d,b,_,_=key
        ix=[ii[halves[ii]==h] for h in (0,1)]
        ns=[len(set(users[j])) for j in ix]
        ok=min(ns)>=MIN_USERS
        ctr=coverage.setdefault(r,dict(total_units=0,total_records=0,eligible_units=0,eligible_records=0))
        ctr["total_units"]+=1;ctr["total_records"]+=len(ii)
        if not ok:continue
        assert not set(users[ix[0]])&set(users[ix[1]])
        ctr["eligible_units"]+=1;ctr["eligible_records"]+=len(ii)
        cc=[];gg=[]
        for h,j in enumerate(ix):
            w=E.weights(users[j])
            cc.append(w@c[j]);gg.append(w@geo[j])
            a=w@features(y[j],omega["joint"])
            vectors[h]["joint"].append(a)
            p=np.r_[np.arange(FREQ//2),np.arange(FREQ,FREQ+FREQ//2)]
            q=np.r_[np.arange(FREQ//2,FREQ),np.arange(FREQ+FREQ//2,FREQ*2)]
            vectors[h]["joint_freq_first"].append(a[p]*np.sqrt(2))
            vectors[h]["joint_freq_second"].append(a[q]*np.sqrt(2))
            for k in range(3):
                name="trait_"+str(k+1)
                vectors[h][name].append(w@features(y[j,k:k+1],omega[name]))
        g=np.mean(gg,axis=0);g/=np.linalg.norm(g)
        rows.append(dict(range=r,destination=d,block=int(b),records=len(ii),users0=ns[0],users1=ns[1],
                         climate=np.mean(cc,axis=0),xyz=g))
    for k,v in coverage.items():
        assert v["total_records"]==int((f.range_state==k).sum())
    return rows,vectors,coverage

def cross_distance(a,b,i,j):
    # Exact dot product for finite shared Fourier features, not squared
    # distance between noisy same-half empirical means.
    c=a@b.T
    d=np.diag(c)
    return d[i]+d[j]-c[i,j]-c[j,i]

def pairs(nodes,vectors):
    n=len(nodes)
    if n<2:return None
    rg=np.array([v["range"] for v in nodes]);dest=np.array([v["destination"] for v in nodes])
    bl=np.array([v["block"] for v in nodes])
    xyz=np.stack([v["xyz"] for v in nodes])
    cli=np.stack([v["climate"] for v in nodes])
    i,j=np.triu_indices(n,1)
    keep=bl[i]!=bl[j]
    i,j=i[keep],j[keep]
    if not len(i):return None
    g=R.km(np.linalg.norm(xyz[i]-xyz[j],axis=1))
    c=np.sqrt(np.mean((cli[i]-cli[j])**2,axis=1))
    y=np.column_stack([cross_distance(np.stack(vectors[0][k]),np.stack(vectors[1][k]),i,j) for k in ENDPOINTS])
    np.testing.assert_allclose(y[:,0],(y[:,-2]+y[:,-1])/2,atol=1e-10)
    assert np.isfinite(y).all()
    ep=[(r,d,int(b)) for r,d,b in zip(rg,dest,bl)]
    ids={e:k for k,e in enumerate(sorted(set(ep)))}
    eid=np.array([ids[e] for e in ep])
    # Units sorted by range, destination, block before cell; canonical
    # unordered endpoints nonetheless checked explicitly.
    sw=eid[i]>eid[j];ii=i.copy();jj=j.copy()
    i[sw]=jj[sw];j[sw]=ii[sw]
    strata=pd.DataFrame({"ei":eid[i],"ej":eid[j]})
    classes=np.where((rg[i]=="introduced")&(rg[j]=="introduced"),
                     np.where(dest[i]!=dest[j],"II_cross_destination","II_same_destination"),
                     np.where((rg[i]=="native")&(rg[j]=="native"),"NN","NI"))
    return dict(i=i,j=j,geo=g,climate=c,y=y,rg=rg,dest=dest,bl=bl,strata=strata,classes=classes)

def moments(p,kind):
    cls="II_cross_destination" if kind.endswith("_exterior") else kind
    select=np.flatnonzero(p["classes"]==cls)
    if len(select)==0:return [],select
    out=[];selected=[]
    a=p["strata"].iloc[select]
    for _,pos in a.groupby(["ei","ej"],sort=True).indices.items():
        ix=select[np.asarray(pos)]
        ii=p["i"][ix];jj=p["j"][ix]
        if len(ix)<4 or min(len(set(ii)),len(set(jj)))<2:continue
        x=np.column_stack([p["climate"][ix],np.log1p(p["geo"][ix])])
        y=p["y"][ix]
        xc=x-x.mean(0);yc=y-y.mean(0)
        b1,b2=int(p["bl"][ii[0]]),int(p["bl"][jj[0]])
        d1,d2=str(p["dest"][ii[0]]),str(p["dest"][jj[0]])
        assert b1!=b2 and len(set(p["bl"][ii]))==len(set(p["bl"][jj]))==1
        out.append(dict(a=xc.T@xc/len(ix),c=xc.T@yc/len(ix),
                        bl=(b1,b2),dest=tuple(sorted((d1,d2))),pairs=len(ix)))
        selected.extend(ix)
    return out,np.array(selected,dtype=int)

def solve(a,c,sd):
    x=a/sd[:,None]/sd[None,:]
    if np.any(np.diag(x)<=1e-12):return None
    d=np.sqrt(np.diag(x))
    cond=np.linalg.cond(x/d[:,None]/d[None,:])
    if not np.isfinite(cond) or cond>1000:return None
    return np.linalg.solve(x,c/sd[:,None])

def analyze(sp,scope,p,nodes):
    m,ix=moments(p,scope) if p is not None else ([],np.array([],int))
    n=len(m)
    blocks=sorted(set(b for v in m for b in v["bl"]))
    dps=sorted(set(v["dest"] for v in m))
    dset=sorted(set(d for a in dps for d in a))
    cls="II_cross_destination" if scope.endswith("_exterior") else scope
    raw_pairs=int((p["classes"]==cls).sum()) if p is not None else 0
    status="insufficient_support"
    support=dict(species=sp,scope=scope,eligible_units_total=len(nodes),candidate_pairs=raw_pairs,
                 strata=n,retained_pairs=len(ix),blocks=len(blocks),destination_pairs=len(dps),
                 destinations=len(dset),retained_units=0,climate_min=np.nan,climate_median=np.nan,climate_max=np.nan,
                 geo_min_km=np.nan,geo_median_km=np.nan,geo_max_km=np.nan)
    if len(ix):
        support["retained_units"]=len(set(p["i"][ix])|set(p["j"][ix]))
        for k,col in (("climate","climate"),("geo","geo")):
            v=p[col][ix];suffix="_km" if k=="geo" else ""
            for s,fn in (("min",np.min),("median",np.median),("max",np.max)):
                support[k+"_"+s+suffix]=float(fn(v))
    beta=np.full((2,len(ENDPOINTS)),np.nan);lo=beta.copy();hi=beta.copy()
    sd=np.array([np.nan,np.nan]);valid=0;omissions=[]
    if n>=3 and len(blocks)>=3:
        aa=np.stack([v["a"] for v in m]);cc=np.stack([v["c"] for v in m])
        a=aa.mean(0);c=cc.mean(0);sd=np.sqrt(np.diag(a))
        fit=solve(a,c,sd) if np.all(sd>1e-8) else None
        if fit is not None:
            beta=fit;status="descriptive_only"
            assert np.isfinite(beta).all()
            np.testing.assert_allclose(beta[:,0],(beta[:,-2]+beta[:,-1])/2,atol=1e-10)
            interval_gate=n>=MIN_BLOCKS and len(blocks)>=MIN_BLOCKS and (not scope.startswith("II_cross") or len(dps)>=2)
            if interval_gate:
                b=np.array([v["bl"] for v in m]);idx={q:i for i,q in enumerate(blocks)}
                bi=np.array([[idx[x] for x in row] for row in b])
                draws=np.random.default_rng(SEED).multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=BOOT)
                weights=draws[:,bi[:,0]]*draws[:,bi[:,1]]
                samples=[]
                for w in weights:
                    if not w.any():continue
                    z=solve(np.einsum("i,ijk->jk",w,aa),np.einsum("i,ijk->jk",w,cc),sd)
                    if z is not None and np.isfinite(z).all():samples.append(z)
                valid=len(samples)
                if valid>=.95*BOOT:
                    lo,hi=np.quantile(samples,[.025,.975],axis=0);status="conditional_pointwise"
            if scope=="II_cross_destination":
                for typ,roster,key in (("block",blocks,"bl"),("destination",dset,"dest")):
                    vals=[]
                    for v in roster:
                        keep=np.array([v not in t[key] for t in m])
                        sub=[t for t,k in zip(m,keep) if k]
                        if len(sub)<3 or len(set(x for t in sub for x in t["bl"]))<3:continue
                        z=solve(aa[keep].sum(0),cc[keep].sum(0),sd)
                        if z is not None:vals.append(float(z[0,0]))
                    omissions.append(dict(species=sp,scope=scope,omission=typ,planned=len(roster),estimated=len(vals),
                         positive=sum(x>0 for x in vals),negative=sum(x<0 for x in vals),
                         minimum=min(vals,default=np.nan),maximum=max(vals,default=np.nan)))
    support.update(status=status,climate_within_sd=sd[0],log_geo_within_sd=sd[1],valid_bootstrap=valid)
    results=[]
    for j,k in enumerate(ENDPOINTS):
        for i,t in enumerate(("climate_distance","geographic_distance")):
            results.append(dict(species=sp,scope=scope,endpoint=k,term=t,estimate=beta[i,j],
                    lo=lo[i,j],hi=hi[i,j],status=status,blocks=len(blocks),strata=n,retained_pairs=len(ix),
                    predictor_within_sd=sd[i]))
    return support,results,omissions

def scales(sn):
    a=sn[TRAITS].to_numpy(float);b=sn[CLIMATE].to_numpy(float)
    s=(a.mean(0),a.std(0),b.mean(0),b.std(0))
    assert (s[1]>0).all() and (s[3]>0).all()
    return s

def frequencies():
    rng=np.random.default_rng(SEED)
    out={"joint":rng.normal(size=(3,FREQ))/H}
    for k in range(3):out["trait_"+str(k+1)]=rng.normal(size=(1,FREQ))/H
    return out

def self_test():
    rng=np.random.default_rng(4)
    a=rng.normal(size=(5,20));b=rng.normal(size=(5,20));i,j=np.triu_indices(5,1)
    np.testing.assert_allclose(cross_distance(a,b,i,j),np.sum((a[i]-a[j])*(b[i]-b[j]),axis=1),atol=1e-10)
    x=rng.normal(size=(100,2));z=rng.normal(size=(2,6));y=x@z
    s=x.std(0)
    np.testing.assert_allclose(solve(x.T@x,x.T@y,s),z*s[:,None],atol=1e-10)
    # Identical distribution half embeddings give exact zero even with different labels.
    t=rng.normal(size=(1,1024));q=np.repeat(t,5,axis=0)
    np.testing.assert_allclose(cross_distance(q,q,i,j),0,atol=1e-10)
    # Simulate complete cell-level support and exercise full group logic,
    # split-observer hashing, pair scopes, fixed effects and aggregate gates.
    records=[]
    for k in range(12):
        for cell in range(2):
            for h in range(40):
                u="synthetic-"+str(k)+"-"+str(cell)+"-"+str(h)
                row=dict(latitude=-69+20*(k%6)+cell,longitude=-159+20*(k//6)*4,
                         range_state="introduced",tdwg1=str(k//4),user_id=u)
                row.update({name:float(rng.normal()+cell) for name in TRAITS+CLIMATE})
                records.append(row)
    f=pd.DataFrame(records);n,v,c=build_nodes(f,scales(f),frequencies())
    assert len(n)==24
    p=pairs(n,v);sup,res,om=analyze("synthetic","II_cross_destination",p,n)
    assert sup["retained_pairs"]>0 and len(res)==12 and len(om)==2
    assert sup["status"]=="conditional_pointwise" and sup["valid_bootstrap"]>=.95*BOOT
    print("PASS cross-fold kernel identity, fixed coefficient recovery, synthetic complete support and bootstrap",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    sn,si=B.load(sp);s=scales(sn);o=frequencies()
    f=pd.concat([sn,si],ignore_index=True)
    n,v,c=build_nodes(f,s,o);p=pairs(n,v)
    coverage=[dict(species=sp,cohort="all",range_state=k,**x) for k,x in c.items()]
    ne,ve,ce=build_nodes(si.loc[si.core95==1],s,o)
    pe=pairs(ne,ve)
    coverage.extend(dict(species=sp,cohort="core95_exterior",range_state=k,**x) for k,x in ce.items())
    support=[];results=[];omit=[]
    for scope in SCOPES:
        sup,res,om=analyze(sp,scope,pe if scope.endswith("_exterior") else p,ne if scope.endswith("_exterior") else n)
        support.append(sup);results.extend(res);omit.extend(om)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in (("coverage",coverage),("support",support),("coefficients",results),("omissions",omit)):
        d=pd.DataFrame(rows)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","block","destination","observer","cell"}
        d.to_csv(OUT/(name+".csv"),index=False);print(name+"\n"+d.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,native=len(sn),introduced=len(si),
        core95_exterior=int((si.core95==1).sum()),trait_order=TRAITS,climate_order=CLIMATE,
        primary="II cross TDWG and block; signed cross-fold joint Gaussian embedding, climate distance",
        h=H,frequency_pairs=FREQ,bootstrap=BOOT,min_users_per_half=MIN_USERS,
        limitations="conditional block-node bootstrap; observer overlap within halves; no genetic origin, selection or evolutionary convergence inference",
        aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":main()
