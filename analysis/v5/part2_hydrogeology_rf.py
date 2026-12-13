"""GLHYMPS hydrogeology addition to authenticated geology RF.

Original S2 observation medians, unchanged forests, fixed common donor/target
support. Public grid must pass the complete source/point-validation contract.
"""
import argparse,hashlib,io,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_rf_driver_screen as S
from analysis.v5 import part2_geology_rf as G

ROOT=Path("work/submission")
OUT=ROOT/"part2_hydrogeology_rf"
SOURCE_SHA="ef28bfaeefcadf35e3bc6eb6450d0023110a88bcad380767ee450aa66714bf58"
DICT_SHA="769f35d8695da03467aad5351a6708ee63a8dbd81cece6766bfc3335dd3088d8"
GRID_FILE="glhymps2_center_0p1deg.npz"
KEYS=("log10_k_no_permafrost","porosity","depth_to_bedrock_m","log10_k_permafrost","source_flag","permafrost_flag")
PRIOR_COMPLETE={"arvense":(44265,38070),"vulgare":(29053,39926)}
PRIOR_COMMON={"arvense":(26702,14444),"vulgare":(20057,14251)}
NAMES=("base14","base14_rock","base14_hydro","full30","omit_permeability","omit_porosity",
       "omit_depth","permafrost_sensitivity","base14_rock_no_thermal","full30_no_thermal","M0")
PAIRS=(("base14","base14_hydro"),("base14_rock","full30"),("base14_hydro","full30"),
       ("base14","base14_rock"),("omit_permeability","full30"),("omit_porosity","full30"),
       ("omit_depth","full30"),("full30","permafrost_sensitivity"),
       ("base14_rock_no_thermal","base14_rock"),("full30_no_thermal","full30"),
       ("base14_rock_no_thermal","full30_no_thermal"))

def sha(b):return hashlib.sha256(b).hexdigest()

def read_grid(path,expected_archive,expected_grid):
    assert len(expected_archive)==len(expected_grid)==64
    raw=path.read_bytes();assert sha(raw)==expected_archive
    with ZipFile(io.BytesIO(raw)) as z:
        assert set(z.namelist())=={GRID_FILE,"receipt.json","Readme_GLHYMPS2_0.txt"}
        assert z.testzip() is None
        rec=json.loads(z.read("receipt.json"));dic=z.read("Readme_GLHYMPS2_0.txt")
        b=z.read(GRID_FILE)
    assert rec["status"]=="VERIFIED_PUBLIC_GRID" and rec["public_only"] is True
    assert rec["doi"]=="10.5683/SP2/TTJNIU" and rec["version"]=="1.0"
    assert rec["archive"]["sha256"]==SOURCE_SHA and rec["archive"]["bytes"]==2595563951
    assert rec["archive"]["md5"]=="cf80bc7a21e3ee3191cec7f3cad621e4"
    assert sha(dic)==rec["dictionary"]["sha256"]==DICT_SHA
    assert sha(b)==rec["grid_sha256"]==expected_grid
    assert rec["grid"]["shape"]==[1800,3600] and rec["grid"]["geotransform"]==[-180.,.1,0.,90.,0.,-.1]
    assert rec["grid"]["crs"]=="EPSG:4326"
    assert rec["native_point_validation"]["checked"]>=100
    assert rec["projection_validation"]["analytic_max_error_m"]<=1e-6
    with np.load(io.BytesIO(b),allow_pickle=False) as z:
        assert set(z.files)==set(KEYS)
        grids={k:z[k] for k in KEYS}
    for k,v in grids.items():
        assert v.shape==(1800,3600) and v.dtype.kind=="f" and not np.isinf(v).any()
        ok=np.isfinite(v);stats=rec["grid"]["layers"][k]
        assert int(ok.sum())==stats["finite"]
        if ok.any():assert float(v[ok].min())==stats["min"] and float(v[ok].max())==stats["max"]
    for k in KEYS[:4]:assert np.isfinite(grids[k]).sum()>100000
    assert np.isin(grids["source_flag"][np.isfinite(grids["source_flag"])],[1,2]).all()
    assert np.isin(grids["permafrost_flag"][np.isfinite(grids["permafrost_flag"])],[0,1]).all()
    for k in (KEYS[0],KEYS[3]):
        v=grids[k];ok=np.isfinite(v);assert ((v[ok]>=-30)&(v[ok]<0)).all()
    v=grids["porosity"];ok=np.isfinite(v);assert ((v[ok]>=0)&(v[ok]<=1)).all()
    v=grids["depth_to_bedrock_m"];assert (v[np.isfinite(v)]>=0).all()
    return grids,rec

def assign(lat,lon,grids):
    lat=np.asarray(lat,float);lon=np.asarray(lon,float);assert lat.shape==lon.shape
    ok=np.isfinite(lat)&np.isfinite(lon)&(abs(lat)<=90)&(abs(lon)<=180)
    out=np.full((len(lat),4),np.nan)
    row=np.clip(np.floor((90-lat[ok])*10).astype(int),0,1799)
    col=np.clip(np.floor(((lon[ok]+180)%360)*10).astype(int),0,3599)
    for j,k in enumerate(KEYS[:4]):out[ok,j]=grids[k][row,col]
    out[:,2]=np.log1p(out[:,2])
    return out

def panels(x,rock,h):
    assert x.shape==(len(rock),14) and h.shape==(len(rock),4)
    g=(rock[:,None]==np.array(G.ROCKS)[None,:]).astype(float)
    y=np.column_stack([x,g]);full=np.column_stack([y,h[:,:3]])
    no_thermal=[j for j in range(14) if j not in S.GROUPS["thermal"]]
    keep=[j for j in range(y.shape[1]) if j not in S.GROUPS["thermal"]]
    p={"base14":x,"base14_rock":y,"base14_hydro":np.column_stack([x,h[:,:3]]),
       "full30":full,"omit_permeability":np.delete(full,27,axis=1),
       "omit_porosity":np.delete(full,28,axis=1),"omit_depth":np.delete(full,29,axis=1),
       "permafrost_sensitivity":np.column_stack([y,h[:,[3,1,2]]]),
       "base14_rock_no_thermal":y[:,keep],"full30_no_thermal":np.column_stack([y[:,keep],h[:,:3]])}
    assert tuple(p)==NAMES[:-1] and [v.shape[1] for v in p.values()]==[14,27,17,30,29,29,29,30,24,27]
    return p

def restrict_folds(old,oldcommon,x,h,rock,native,blocks,u,F):
    hydro_complete=np.isfinite(h).all(1)&np.isfinite(x).all(1)&np.isin(rock,G.ROCKS)
    gates=(("climate10",x[:,:10]),("base14",x),("hydro17",np.column_stack([x,h[:,:3]])),
           ("permafrost17",np.column_stack([x,h[:,[3,1,2]]])))
    new=np.zeros(len(x),bool);folds=[];rows=[];diagnostics=[]
    for g,k,a,b,c,d,tt in old:
        aa,bb,cc,dd=[v&hydro_complete for v in (a,b,c,d)]
        meta=dict(geo_fold=g,observer_half=k,prior_geology_targets=len(tt),
            native_structure=int(aa.sum()),native_calibration=int(bb.sum()),
            introduced_structure=int(cc.sum()),introduced_calibration=int(dd.sum()))
        tt=tt[hydro_complete[tt]];meta["complete_targets"]=len(tt)
        if min(aa.sum(),bb.sum(),cc.sum(),dd.sum())<256 or not len(tt):
            rows.append(dict(**meta,status="insufficient_complete_donors_or_targets",new_targets=0));continue
        cats=G.eligible_classes(rock,u,(aa,bb,cc,dd))
        flag=np.isin(rock[tt],cats);meta["category_supported_targets"]=int(flag.sum())
        try:
            for name,v in gates:
                for arm,q1,q2 in (("N",aa,bb),("I",cc,dd)):
                    ok,cut,ref=F.support_gate(v[q1],v[q2],v[tt],blocks[q1],blocks[q2])
                    flag&=ok
                    diagnostics.append(dict(geo_fold=g,observer_half=k,source=arm,panel=name,targets=len(tt),
                      supported=int(ok.sum()),threshold=float(cut),reference_count=int(ref)))
        except ValueError as exc:
            rows.append(dict(**meta,status="continuous_support_gate_failed",reason=str(exc)[:160],new_targets=0));continue
        tt=tt[flag];assert not new[tt].any();new[tt]=True
        rows.append(dict(**meta,status="scored" if len(tt) else "no_common_targets",
            new_targets=len(tt),eligible_classes="|".join(G.CODES[j] for j in cats)))
        if len(tt):folds.append((g,k,aa,bb,cc,dd,tt))
    assert not (new&~(oldcommon&hydro_complete)).any()
    for side in (native,~native):assert (new&side).sum()>=32 and len(set(u[new&side]))>=8
    return folds,rows,diagnostics,new,hydro_complete

def compare(meta,results,obs):
    rows=[];con={m:S.contrasts(v,obs) for m,v in results.items()}
    jc={m:S.joint_contrasts(v,obs) for m,v in results.items()}
    for a,b in PAIRS:
        ca,cb=con[a],con[b]
        for j,ep in enumerate(S.ENDPOINTS[:12]):
            row=dict(**meta,base=a,new=b,endpoint=ep,metric="range_contrast")
            for k in ("native_response","own_response","J"):S.put(row,k+"_change",(cb[k]-ca[k])[:,j])
            for k in ("native_residual","own_residual"):S.put(row,k+"_absolute_gap_reduction",(abs(ca[k])-abs(cb[k]))[:,j])
            rows.append(row)
        for cell in S.CELLS:
            for j,ep in enumerate(S.SCORE_NAMES):
                row=dict(**meta,base=a,new=b,endpoint=ep,metric="score",cell=cell)
                S.put(row,"loss_gain",results[a][cell]["loss"][:,j]-results[b][cell]["loss"][:,j]);rows.append(row)
        row=dict(**meta,base=a,new=b,endpoint="joint27",metric="joint_gap")
        for k in ("native_joint_gap","own_joint_gap"):S.put(row,k+"_reduction",jc[a][k]-jc[b][k])
        rows.append(row)
    # Descriptive nonadditivity of the paired addition: hydro when thermal present
    # minus hydro when thermal omitted, on the same records, forests and bootstrap.
    a,b,c,d=("base14_rock_no_thermal","base14_rock","full30_no_thermal","full30")
    fact=[]
    for j,ep in enumerate(S.ENDPOINTS[:12]):
        row=dict(**meta,endpoint=ep,metric="thermal_x_hydro")
        for k in ("native_response","own_response","J"):
            S.put(row,k+"_nonadditivity",(con[d][k]-con[b][k]-con[c][k]+con[a][k])[:,j])
        for k in ("native_residual","own_residual"):
            S.put(row,k+"_gap_gain_nonadditivity",(abs(con[b][k])-abs(con[d][k])-abs(con[a][k])+abs(con[c][k]))[:,j])
        fact.append(row)
    for cell in S.CELLS:
        for j,ep in enumerate(S.SCORE_NAMES):
            row=dict(**meta,endpoint=ep,cell=cell,metric="thermal_x_hydro_score")
            S.put(row,"gain_nonadditivity",(results[b][cell]["loss"]-results[d][cell]["loss"]-results[a][cell]["loss"]+results[c][cell]["loss"])[:,j]);fact.append(row)
    return rows,fact

def self_test():
    # Synthetic grid coordinate fixture (no empirical data).
    gr={k:np.full((1800,3600),np.nan,np.float32) for k in KEYS[:4]}
    for j,k in enumerate(KEYS[:4]):gr[k][900,1800]=[ -12.,.2,99.,-14.][j]
    v=assign([0,91,np.nan],[0,0,0],gr)
    np.testing.assert_allclose(v[0],[-12,.2,np.log(100),-14],rtol=1e-6)
    assert np.isnan(v[1:]).all()
    x=np.arange(70,dtype=float).reshape(5,14);h=np.arange(20,dtype=float).reshape(5,4)
    rock=np.array([1,2,3,4,5]);p=panels(x,rock,h)
    np.testing.assert_array_equal(p["full30"][:,-3:],h[:,:3])
    np.testing.assert_array_equal(p["omit_permeability"][:,-2:],h[:,1:3])
    np.testing.assert_array_equal(p["permafrost_sensitivity"][:,-3:],h[:,[3,1,2]])
    np.testing.assert_array_equal(p["full30_no_thermal"][:,-3:],h[:,:3])
    rng=np.random.default_rng(91);n=80;y=rng.normal(size=(n,3));z=S.payload(y,*np.quantile(y[:40],[.2,.8],axis=0))
    native=np.arange(n)<40;u=np.array([str(i) for i in range(n)]);blocks=np.arange(n)%10
    iv,draw=S.draws_for(native,blocks,1,19)
    def weight(u,m):return np.ones(len(u))/len(u)
    results={}
    for i,m in enumerate(NAMES):
        # Independent calibration-like distributions with explicit varying prediction mixtures.
        f=(i+1)/20
        pn=f*z+(1-f)*z.mean(0);pi=(1-f)*z+f*z.mean(0)
        results[m],obs=S.analyze({"N":pn,"I":pi},z,native,u,blocks,draw,iv,weight,"record")
    rows,fact=compare({},results,obs)
    assert len(rows)==len(PAIRS)*(12+4*len(S.SCORE_NAMES)+1)
    assert len(fact)==12+4*len(S.SCORE_NAMES)
    j=next(r for r in fact if r["endpoint"]=="high20_chroma" and r["metric"]=="thermal_x_hydro")
    c={m:S.contrasts(q,obs)["J"][0,10] for m,q in results.items()}
    np.testing.assert_allclose(j["J_nonadditivity"],c["full30"]-c["base14_rock"]-c["full30_no_thermal"]+c["base14_rock_no_thermal"])
    print("PASS fixed ten panels, mapped hydro units, paired additions and thermal nonadditivity",flush=True)

def run(species,mode,archive_sha,grid_sha):
    from analysis.v5 import part2_distribution_forest_transfer as F
    from analysis.v5 import part2_forest_tail_ablation as A
    from analysis.v5 import part2_forest_reciprocal as R
    from analysis.v5 import part2_forest_public_environment as P
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as C
    hydro,_=read_grid(ROOT/"temp"/"hydrogeology.zip",archive_sha,grid_sha)
    rocks=G.read_grid(ROOT/"temp"/"geology-source.zip")
    grids,receipt=P.verify();assert receipt["grid_sha256"]==S.GRID_SHA
    assert tuple(B.CLIMATE)==("chelsa_bio01","chelsa_bio04","chelsa_bio12","chelsa_bio15","chelsa_rsds_mean")
    sn,si=B.load("Cirsium "+species);assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    lat=f.latitude.to_numpy(float);lon=f.longitude.to_numpy(float)
    annual=f[B.CLIMATE].to_numpy(float);mcl,month,eligible,_=C.build_climate(f);assert eligible.all()
    phase=(month+6*(lat<0))*2*np.pi/12
    orig=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),mcl[np.arange(len(mcl)),month])
    x=np.column_stack([orig[A.FULL],P.assign(lat,lon,grids)]);rock=G.assign(lat,lon,rocks)
    h=assign(lat,lon,hydro);del hydro
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    native=f.range_state.eq("native").to_numpy();u=f.user_id.astype(str).to_numpy();blocks=B.R.block(f)
    z=S.payload(y,*np.quantile(y[native],[.2,.8],axis=0))
    old,_,common,counts=G.prepare(x,orig,rock,native,blocks,u,F,R,species)
    assert tuple(counts["geology_complete"])==PRIOR_COMPLETE[species] and tuple(counts["geology_common"])==PRIOR_COMMON[species]
    folds,support,diagnostics,keep,complete=restrict_folds(old,common,x,h,rock,native,blocks,u,F)
    pair=lambda q:(int((q&native).sum()),int((q&~native).sum()))
    counts.update(hydro_complete=pair(complete),hydro_common=pair(keep));print(json.dumps(counts),flush=True)
    n=native[keep];uu=u[keep];bb=blocks[keep];truth=z[keep]
    iv,draw=S.draws_for(n,bb,F.stable_seed((species,mode,"hydrogeology_screen")))
    models=panels(x,rock,h);results={};fallback=[]
    meta=dict(species=species,weight=mode,native_records=int(n.sum()),introduced_records=int((~n).sum()),bootstrap_draws=len(draw)-1)
    for name in NAMES:
        p,ff=G.fit(name,models.get(name),y,z,folds,keep,u,F,species,mode);fallback+=ff
        results[name],obs=S.analyze(p,truth,n,uu,bb,draw,iv,F.weights,mode)
        del p;print(species,mode,name,"scored",flush=True)
    rows={k:[] for k in ("cells","scores","states","contrasts","ablation","joint")}
    full=results["full30"];fc=S.contrasts(full,obs);fj=S.joint_contrasts(full,obs)
    for name,v in results.items():S.output_model(meta,name,v,obs,full,fc,fj,rows)
    increments,factorial=compare(meta,results,obs)
    rows.update(support=support,gate_diagnostics=diagnostics,fallback=fallback,increments=increments,
        thermal_hydro_nonadditivity=factorial,geology_class_moments=G.class_moments(y[keep],rock[keep],n,uu,F,mode))
    OUT.mkdir(parents=True,exist_ok=True)
    for k,v in rows.items():pd.DataFrame(v).to_csv(OUT/(k+".csv"),index=False)
    rec=dict(status="COMPLETE_HYDROGEOLOGY_RF",species=species,weight=mode,counts=counts,
        source_sha256=SOURCE_SHA,grid_sha256=grid_sha,grid_archive_sha256=archive_sha,models=NAMES,
        bootstrap_draws=len(draw)-1,rows={k:len(v) for k,v in rows.items()},aggregate_only=True,common_head_outcome=False)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n");print(json.dumps(rec),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--verify-grid",type=Path);p.add_argument("--archive-sha");p.add_argument("--grid-sha")
    p.add_argument("--species",choices=("arvense","vulgare"));p.add_argument("--weight",choices=("record","observer"));a=p.parse_args()
    if a.self_test:self_test()
    elif a.verify_grid:read_grid(a.verify_grid,a.archive_sha,a.grid_sha);print("PASS verified public GLHYMPS grid contract")
    elif a.species and a.weight and a.archive_sha and a.grid_sha:run(a.species,a.weight,a.archive_sha,a.grid_sha)
    else:p.error("required input missing")
