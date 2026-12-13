"""Pinned GLiM categorical geology extension of the PR323 reciprocal forest.
Same original 14-variable source, observation medians, common donors and support.
"""
import argparse,csv,hashlib,io,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_rf_driver_screen as S

ROOT=Path("work/submission")
OUT=ROOT/"part2_geology_rf"
ARCHIVE_SHA="12a589bc925e08cf2b397024b2f109b61e8650fd7976ddb3dfaeae4338ece71c"
SOURCE_SHA="43b4ce3276b155d804db8ff9fb227d620b4c35015a4cf564eac4d06d2b69d88e"
CODES={1:"su",2:"vb",3:"ss",4:"pb",5:"sm",6:"sc",7:"va",8:"mt",9:"pa",10:"vi",11:"wb",12:"py",13:"pi",14:"ev",15:"nd",16:"ig"}
ROCKS=tuple(k for k in CODES if k not in (11,15,16))
GRID_COUNTS={-9999:172102,1:14687,2:2560,3:11574,4:634,5:11579,6:4866,7:667,8:8959,9:4178,10:1255,11:553,12:365,13:268,14:163,15:47,16:24743}
PRIOR={"arvense":(28456,16465),"vulgare":(21456,16500)}
NAMES=("base12","base14","base12_geology","base14_geology","M0")
PAIRS=(("base12","base12_geology"),("base14","base14_geology"),
       ("base12","base14"),("base12_geology","base14_geology"))

def sha(b):return hashlib.sha256(b).hexdigest()

def read_grid(path):
    b=path.read_bytes();assert sha(b)==ARCHIVE_SHA
    with ZipFile(io.BytesIO(b)) as z:
        assert set(z.namelist())=={"glim_candidate.zip","receipt.json"} and z.testzip() is None
        raw=z.read("glim_candidate.zip");receipt=json.loads(z.read("receipt.json"))
    assert receipt["publisher_handle_resolved"] and receipt["glim_doi"]=="10.1594/PANGAEA.788537"
    assert sha(raw)==SOURCE_SHA and len(raw)==38670
    with ZipFile(io.BytesIO(raw)) as z:
        assert set(z.namelist())=={"Classnames.txt","glim_wgs84_0point5deg.txt.asc"} and z.testzip() is None
        classes=list(csv.DictReader(io.StringIO(z.read("Classnames.txt").decode()),delimiter=";"))
        assert {int(q["Value_"]):q["xx"] for q in classes}==CODES and len(classes)==16
        asc=z.read("glim_wgs84_0point5deg.txt.asc").decode("ascii")
    lines=asc.splitlines()
    header={k.lower():float(v) for k,v in (q.split() for q in lines[:6])}
    assert header=={"ncols":720,"nrows":360,"xllcorner":-180,"yllcorner":-90,"cellsize":.5,"nodata_value":-9999}
    grid=np.loadtxt(io.StringIO(asc),skiprows=6,dtype=np.int16)
    assert grid.shape==(360,720)
    assert dict(zip(*[x.tolist() for x in np.unique(grid,return_counts=True)]))==GRID_COUNTS
    assert np.isin(grid,ROCKS).sum()==61755
    return grid

def assign(lat,lon,grid):
    lat=np.asarray(lat,float);lon=np.asarray(lon,float)
    assert lat.shape==lon.shape
    ok=np.isfinite(lat)&np.isfinite(lon)&(abs(lat)<=90)&(abs(lon)<=180)
    out=np.full(len(lat),-9999,np.int16)
    row=np.clip(np.floor((90-lat[ok])*2).astype(int),0,359)
    col=np.clip(np.floor(((lon[ok]+180)%360)*2).astype(int),0,719)
    out[ok]=grid[row,col]
    return out

def panels(x,rock):
    assert x.shape==(len(rock),14)
    one=(rock[:,None]==np.array(ROCKS)[None,:]).astype(float)
    no_soil=x[:,[j for j in range(14) if j not in (10,11)]]
    return {"base12":no_soil,"base14":x,"base12_geology":np.column_stack([no_soil,one]),
            "base14_geology":np.column_stack([x,one])}

def eligible_classes(rock,u,arms):
    result=[]
    for k in ROCKS:
        keep=[]
        for a in arms:
            q=a&(rock==k);keep.append(int(q.sum())>=32 and len(set(u[q]))>=8)
        if all(keep):result.append(k)
    return result

def prepare(x,orig,rock,native,blocks,u,F,R,species):
    complete=np.isfinite(x).all(1)
    assert (int((complete&native).sum()),int((complete&~native).sum()))==S.COMPLETE[species]
    old,support,common,counts=S.prepare_folds(x,orig,complete,native,blocks,u,F,R,species)
    assert tuple(counts["new_common"])==PRIOR[species],counts
    land=complete&np.isin(rock,ROCKS)
    folds=[];new=np.zeros(len(x),bool);rows=[]
    for g,h,a,b,c,d,tt in old:
        aa,bb,cc,dd=[q&land for q in (a,b,c,d)]
        meta=dict(geo_fold=g,observer_half=h,old_targets=len(tt),
            native_structure=int(aa.sum()),native_calibration=int(bb.sum()),
            introduced_structure=int(cc.sum()),introduced_calibration=int(dd.sum()))
        tt=tt[land[tt]]
        if min(aa.sum(),bb.sum(),cc.sum(),dd.sum())<256 or not len(tt):
            rows.append(dict(**meta,status="insufficient_complete_donors_or_targets",new_targets=0));continue
        cats=eligible_classes(rock,u,(aa,bb,cc,dd));flag=np.isin(rock[tt],cats)
        nclass=int(flag.sum());nt=len(tt)
        # Continuous gate is re-estimated only on geology-complete donors.
        for p in (x,x[:,:10]):
            for q1,q2 in ((aa,bb),(cc,dd)):
                f,_,_=F.support_gate(p[q1],p[q2],p[tt],blocks[q1],blocks[q2])
                flag&=f
        tt=tt[flag];new[tt]=True
        rows.append(dict(**meta,status="scored" if len(tt) else "no_common_targets",
            geology_complete_targets=nt,category_supported_targets=nclass,
            new_targets=len(tt),eligible_classes="|".join(CODES[k] for k in cats)))
        if len(tt):folds.append((g,h,aa,bb,cc,dd,tt))
    assert not (new&~(land&common)).any()
    for side in (native,~native):assert (new&side).sum()>=32 and len(set(u[new&side]))>=8
    pair=lambda q:(int((q&native).sum()),int((q&~native).sum()))
    counts.update(geology_complete=pair(land),geology_common=pair(new))
    return folds,rows,new,counts

def forest(xa,ya,wa,xb,zb,wb,xt,seed,F):
    # Identical PR323 trees and leaf calibration. Only constant columns handled.
    from sklearn.ensemble import RandomForestRegressor
    mu,sd=xa.mean(0),xa.std(0);assert np.isfinite(sd).all()
    constant=sd<=1e-10
    if constant.any():
        # Only binary one-hot constant columns may occur; no hidden imputation.
        assert np.isin(xa[:,constant],[0,1]).all()
        assert np.isin(xb[:,constant],[0,1]).all() and np.isin(xt[:,constant],[0,1]).all()
    sd=np.where(constant,1.,sd)
    a,b,t=[(v-mu)/sd for v in (xa,xb,xt)]
    rf=RandomForestRegressor(n_estimators=F.TREES,min_samples_leaf=64,
        max_features=.8,max_samples=.8,bootstrap=True,random_state=seed,n_jobs=2)
    rf.fit(a,F.rff(ya),sample_weight=wa*len(wa))
    p=np.zeros((len(t),33));miss=0
    for tree in rf.estimators_:
        q,n=S.leaf_average(tree.apply(b),tree.apply(t),zb,wb)
        p+=q;miss+=n
    p/=len(rf.estimators_);S.check_payload(p)
    return p,miss/(len(t)*len(rf.estimators_))

def fit(name,x,y,z,folds,common,users,F,species,mode):
    ids=np.flatnonzero(common);ix=np.full(len(y),-1,int);ix[ids]=np.arange(len(ids))
    p={k:np.full((len(ids),33),np.nan) for k in ("N","I")};fallback=[]
    for g,h,an,bn,ai,bi,tt in folds:
        ii=ix[tt]
        for s,a,b in (("N",an,bn),("I",ai,bi)):
            wa,wb=F.weights(users[a],mode),F.weights(users[b],mode)
            if name=="M0":pp=np.broadcast_to(wb@z[b],(len(tt),33));miss=0.
            else:pp,miss=forest(x[a],y[a],wa,x[b],z[b],wb,x[tt],F.stable_seed((species,g,h)),F)
            p[s][ii]=pp
            fallback.append(dict(model=name,source=s,geo_fold=g,observer_half=h,targets=len(tt),empty_leaf_fraction=miss))
    for v in p.values():S.check_payload(v)
    return p,fallback

def compare(meta,results,obs):
    rows=[]
    for base,new in PAIRS:
        a,b=results[base],results[new]
        ca,cb=S.contrasts(a,obs),S.contrasts(b,obs)
        for j,ep in enumerate(S.ENDPOINTS[:12]):
            row=dict(**meta,base=base,new=new,endpoint=ep,metric="range_contrast")
            for k in ("native_response","own_response","J"):
                S.put(row,k+"_change",(cb[k]-ca[k])[:,j])
            for k in ("native_residual","own_residual"):
                S.put(row,k+"_absolute_gap_reduction",(abs(ca[k])-abs(cb[k]))[:,j])
            rows.append(row)
        for cell in S.CELLS:
            for j,ep in enumerate(S.SCORE_NAMES):
                row=dict(**meta,base=base,new=new,endpoint=ep,metric="score",cell=cell)
                S.put(row,"loss_gain",a[cell]["loss"][:,j]-b[cell]["loss"][:,j]);rows.append(row)
        ja,jb=S.joint_contrasts(a,obs),S.joint_contrasts(b,obs)
        row=dict(**meta,base=base,new=new,endpoint="joint27",metric="joint_gap")
        for k in ("native_joint_gap","own_joint_gap"):
            S.put(row,k+"_reduction",ja[k]-jb[k])
        rows.append(row)
    return rows

def class_moments(y,rock,native,u,F,mode):
    # Exact observed variance decomposition on the same matched targets, no model fit.
    rows=[]
    for label,arm in (("N",native),("I",~native)):
        w=F.weights(u[arm],mode);yy=y[arm];rr=rock[arm]
        mean=w@yy;total=w@((yy-mean)**2);within=np.zeros(3);between=np.zeros(3)
        for k in ROCKS:
            q=rr==k
            if not q.any():continue
            mass=w[q].sum();wc=w[q]/mass;mu=wc@yy[q];v=wc@((yy[q]-mu)**2)
            within+=mass*v;between+=mass*(mu-mean)**2
            # Class detail only where sufficient records and observers.
            if q.sum()>=32 and len(set(u[arm][q]))>=8:
                for j,trait in enumerate(S.TRAITS):rows.append(dict(arm=label,rock=CODES[k],trait=trait,
                    records=int(q.sum()),observers=len(set(u[arm][q])),mass=float(mass),mean=float(mu[j]),variance=float(v[j])))
        np.testing.assert_allclose(total,within+between,atol=1e-9,rtol=0)
        for j,trait in enumerate(S.TRAITS):rows.append(dict(arm=label,rock="ALL",trait=trait,
            records=int(arm.sum()),observers=len(set(u[arm])),mass=1.,mean=float(mean[j]),
            variance=float(total[j]),within_class_variance=float(within[j]),between_class_variance=float(between[j])))
    return rows

def self_test():
    grid=np.full((360,720),-9999,np.int16);grid[180,360]=6;grid[0,0]=1;grid[-1,-1]=14
    np.testing.assert_array_equal(assign([0,89.9,-89.9,91,np.nan],[0,-179.9,179.9,0,0],grid),[6,1,14,-9999,-9999])
    x=np.arange(56,dtype=float).reshape(4,14);rock=np.array([1,6,11,-9999])
    p=panels(x,rock);assert [v.shape[1] for v in p.values()]==[12,14,25,27]
    np.testing.assert_array_equal(p["base14_geology"][:,:14],x)
    np.testing.assert_array_equal(p["base14_geology"][:,14:].sum(1),[1,1,0,0])
    rr=np.repeat([1,6],64);u=np.array([str(j) for j in range(128)])
    a=np.ones(128,bool);b=a.copy();b[64:]=False
    assert eligible_classes(rr,u,(a,a,a,a))==[1,6] and eligible_classes(rr,u,(a,a,a,b))==[1]
    # Real sklearn synthetic fit including all-zero category columns.
    class Fixture:
        TREES=4
        @staticmethod
        def rff(y):return np.column_stack([np.cos(y),np.sin(y)])
        @staticmethod
        def weights(u,mode):return np.ones(len(u))/len(u)
    rng=np.random.default_rng(34);n=640;x=rng.normal(size=(n,14))
    rock=rng.choice([1,6],n);y=rng.normal(size=(n,3));y[:,1]+=rock==6
    z=S.payload(y,*np.quantile(y[:320],[.2,.8],axis=0));v=panels(x,rock)["base14_geology"]
    a=np.arange(200);b=np.arange(200,400);t=np.arange(400,n);w=np.ones(200)/200
    pp,_=forest(v[a],y[a],w,v[b],z[b],w,v[t],19,Fixture)
    S.check_payload(pp)
    native=np.arange(n)<n//2;u=np.array([str(i) for i in range(n)])
    q=class_moments(y,rock,native,u,Fixture,"record")
    assert len([v for v in q if v["rock"]=="ALL"])==6
    print("PASS pinned category geometry, one-hot encoding, strict four-arm support, constant-column forest, variance identity",flush=True)

def run(species,mode):
    from analysis.v5 import part2_distribution_forest_transfer as F
    from analysis.v5 import part2_forest_tail_ablation as A
    from analysis.v5 import part2_forest_reciprocal as R
    from analysis.v5 import part2_forest_public_environment as P
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as C
    grid=read_grid(ROOT/"temp"/"geology-source.zip")
    grids,receipt=P.verify();assert receipt["grid_sha256"]==S.GRID_SHA
    assert tuple(B.CLIMATE)==("chelsa_bio01","chelsa_bio04","chelsa_bio12","chelsa_bio15","chelsa_rsds_mean")
    sn,si=B.load("Cirsium "+species);assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    lat=f.latitude.to_numpy(float);lon=f.longitude.to_numpy(float)
    annual=f[B.CLIMATE].to_numpy(float);mcl,month,eligible,_=C.build_climate(f);assert eligible.all()
    phase=(month+6*(lat<0))*2*np.pi/12
    orig=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),mcl[np.arange(len(mcl)),month])
    x=np.column_stack([orig[A.FULL],P.assign(lat,lon,grids)]);assert x.shape==(len(f),14)
    rock=assign(lat,lon,grid);y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.eq("native").to_numpy();u=f.user_id.astype(str).to_numpy();blocks=B.R.block(f)
    z=S.payload(y,*np.quantile(y[native],[.2,.8],axis=0))
    folds,support,common,counts=prepare(x,orig,rock,native,blocks,u,F,R,species)
    print(json.dumps(counts),flush=True)
    n=native[common];uu=u[common];bb=blocks[common];truth=z[common]
    iv,draw=S.draws_for(n,bb,F.stable_seed((species,mode,"geology_screen")))
    models=panels(x,rock);results={};fallback=[]
    meta=dict(species=species,weight=mode,native_records=int(n.sum()),introduced_records=int((~n).sum()),bootstrap_draws=len(draw)-1)
    for name in NAMES:
        p,ff=fit(name,models.get(name),y,z,folds,common,u,F,species,mode);fallback+=ff
        results[name],obs=S.analyze(p,truth,n,uu,bb,draw,iv,F.weights,mode)
        del p;print(species,mode,name,"scored",flush=True)
    rows={k:[] for k in ("cells","scores","states","contrasts","ablation","joint")}
    full=results["base14_geology"];fc=S.contrasts(full,obs);fj=S.joint_contrasts(full,obs)
    for name,v in results.items():S.output_model(meta,name,v,obs,full,fc,fj,rows)
    rows.update(support=support,fallback=fallback,increments=compare(meta,results,obs),
        geology_class_moments=class_moments(y[common],rock[common],n,uu,F,mode))
    OUT.mkdir(parents=True,exist_ok=True)
    for k,v in rows.items():pd.DataFrame(v).to_csv(OUT/(k+".csv"),index=False)
    rec=dict(status="COMPLETE_GEOLOGY_RF",species=species,weight=mode,counts=counts,
        geology_source_sha256=SOURCE_SHA,geology_archive_sha256=ARCHIVE_SHA,public_grid_sha256=S.GRID_SHA,
        rock_codes={k:CODES[k] for k in ROCKS},models=NAMES,bootstrap_draws=len(draw)-1,
        rows={k:len(v) for k,v in rows.items()},aggregate_only=True,common_head_outcome=False)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--verify-grid",type=Path);p.add_argument("--species",choices=("arvense","vulgare"));p.add_argument("--weight",choices=("record","observer"));a=p.parse_args()
    if a.self_test:self_test()
    elif a.verify_grid is not None:read_grid(a.verify_grid);print("PASS exact publisher GLiM source and 61755 rock cells")
    elif a.species and a.weight:run(a.species,a.weight)
    else:p.error("provide species and weight")
