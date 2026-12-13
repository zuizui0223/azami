"""Joint thermal-water response, observed distributions, no new fitted trait model.
Every contrast uses identical background weights across its required arms.
No individual rows, coordinates, context IDs or observer outputs.
"""
import hashlib,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_rf_driver_screen as D

OUT=D.ROOT/"part2_thermal_water_response"
T,P=9,7
MIN_N,MIN_BLOCKS=30,3
MODES=("marginal","background_PC2")
BANDS=("low","middle","high")
PRIOR_SHA="325203bb6121288bbd32fd99364bbb46adb65e4356a8043791ce3c745906b247"
CASES={f"cell_t{t}_p{p}":((3*t+p,),None) for t in range(3) for p in range(3)}
CASES.update({f"water_t{t}":((3*t,3*t+2),(-1,1)) for t in range(3)})
CASES.update({f"thermal_p{p}":((p,6+p),(-1,1)) for p in range(3)})
CASES["thermal_water_corners"]=((0,2,6,8),(1,-1,-1,1))
assert len(CASES)==16

def close(a,b):np.testing.assert_allclose(a,b,atol=1e-9,rtol=0)

def verify_prior(species,prior,folder):
    """Exact replay of all prior output tables, not just overall moments."""
    assert hashlib.sha256(Path(prior).read_bytes()).hexdigest()==PRIOR_SHA
    folder=Path(folder);prefix="part2_direct_environment_response-"+species+"/"
    checked=0
    with zipfile.ZipFile(prior) as z:
        assert z.testzip() is None
        for name in ("support","curves","contrasts","states","environment","joint"):
            a=pd.read_csv(z.open(prefix+name+".csv"));b=pd.read_csv(folder/(name+".csv"))
            assert a.shape==b.shape and list(a.columns)==list(b.columns)
            for k in a:
                if pd.api.types.is_numeric_dtype(a[k]) and pd.api.types.is_numeric_dtype(b[k]):
                    np.testing.assert_allclose(a[k],b[k],atol=1e-8,rtol=0,equal_nan=True)
                else:assert a[k].fillna("").astype(str).equals(b[k].fillna("").astype(str)),(name,k)
                checked+=len(a)
        a=json.loads(z.read(prefix+"receipt.json"));b=json.loads((folder/"receipt.json").read_text())
        assert a==b
    print("PASS PR325 complete aggregate replay",species,checked,flush=True)
    return checked

def bins(a,ref):
    cut=np.quantile(ref,[1/3,2/3])
    if not np.isfinite(cut).all() or cut[0]>=cut[1]:raise ValueError("non-distinct fixed tertiles")
    return np.searchsorted(cut,a,side="right"),cut

def background(x,ref):
    use=[j for j in range(x.shape[1]) if j not in (T,P)]
    _,_,vt=np.linalg.svd(ref[:,use],full_matrices=False);v=vt[:2].T.copy()
    for j in range(2):v[:,j]*=1 if v[np.argmax(abs(v[:,j])),j]>=0 else -1
    a,b=x[:,use]@v,ref[:,use]@v
    return bins(a[:,0],b[:,0])[0]*3+bins(a[:,1],b[:,1])[0]

def score(payload,x,group,context,iv,draws,arms):
    """Same support for both ranges and every climate cell in an estimand."""
    keys=np.unique(context);nblk=draws.shape[1];m=len(arms);k=len(keys)
    counts=np.zeros((m,k),int);blocks=counts.copy();idx={}
    for a,g in enumerate(arms):
        for j,c in enumerate(keys):
            ix=np.flatnonzero((group==g)&(context==c));idx[a,j]=ix
            counts[a,j]=len(ix);blocks[a,j]=len(np.unique(iv[ix]))
    ng=counts.sum(1);keep=((counts>=MIN_N)&(blocks>=MIN_BLOCKS)).all(0)
    kk=np.flatnonzero(keep);ret=counts[:,kk].sum(1)
    retained_blocks=[len(np.unique(iv[np.concatenate([idx[a,j] for j in kk])])) if len(kk) else 0 for a in range(m)]
    gate=dict(status="no_common_support",common_mass=0.,contexts=0,bootstrap_draws=0,delete_blocks=0,
              records=ng.tolist(),retained_records=ret.tolist(),retained_blocks=retained_blocks)
    if not len(kk):return gate,None
    assert (ng>0).all()
    cm=(counts[:,kk]/ng[:,None]).min(0);mass=cm.sum();w=cm/mass
    data=np.column_stack((payload,x))
    # Reuse the fixed geographic resampling draws. Deletion sensitivity omits
    # each retained union block once and preserves the original context weights.
    used=np.unique(np.concatenate([iv[idx[a,j]] for a in range(m) for j in kk]))
    deletion=np.ones((len(used),nblk),int);deletion[np.arange(len(used)),used]=0
    z=np.vstack((draws,deletion));valid=np.ones(len(z),bool);by=[]
    for a in range(m):
        parts=[]
        for j in kk:
            ix=idx[a,j];n=np.bincount(iv[ix],minlength=nblk)
            s=np.zeros((nblk,data.shape[1]));np.add.at(s,iv[ix],data[ix])
            den=z@n;valid&=den>0
            parts.append((z@s)/np.maximum(den[:,None],1))
        by.append(np.stack(parts,axis=1))
    # Keep the original conservative interval gate. Delete-one is a separate
    # descriptive influence check, not a replacement confidence interval.
    enough=min(retained_blocks)>=8
    nb=399 if enough and len(draws)==400 and valid[:len(draws)].all() else 0
    nd=len(used) if enough and valid[len(draws):].all() else 0
    ix=np.r_[np.arange(1+nb),np.arange(len(draws),len(draws)+nd)].astype(int)
    a=np.stack(by,axis=1)[ix]
    mu=np.einsum("dgkf,k->dgf",a,w)
    cs=np.einsum("dgkt,k->dgt",a[:,:,:,27:30]**2,w)
    mom=np.stack([D.moments(mu[:,g,:33],cs[:,g]) for g in range(m)],axis=1)
    close(mu[:,:,:27].sum(2),1.)
    gate.update(status="descriptive",common_mass=float(mass),contexts=len(kk),bootstrap_draws=nb,delete_blocks=nd)
    return gate,dict(mom=mom,states=mu[:,:,:27],env=mu[:,:,33:])

def stat(v,gate):
    nb,nd=gate["bootstrap_draws"],gate["delete_blocks"]
    assert len(v)==1+nb+nd and np.isfinite(v).all()
    out=dict(value=float(v[0]),lo=None,hi=None,delete_min=None,delete_max=None,delete_same_sign=None)
    if nb:out.update(lo=float(np.quantile(v[1:1+nb],.025)),hi=float(np.quantile(v[1:1+nb],.975)))
    if nd:
        d=v[1+nb:];out.update(delete_min=float(d.min()),delete_max=float(d.max()),delete_same_sign=int(np.sum(np.sign(d)==np.sign(v[0]))))
    return out

def effects(a,coef):
    n=a.shape[1]//2
    if coef is None:
        assert n==1
        return {"range_gap":a[:,1]-a[:,0]}
    c=np.asarray(coef,float);assert c.shape==(n,)
    v=np.einsum("dgk,g->dk",a[:,:n],c);w=np.einsum("dgk,g->dk",a[:,n:],c)
    return {"native_response":v,"introduced_response":w,"range_interaction":w-v}

def emit(meta,arms,coef,gate,result,tables):
    tables["support"].append(dict(**meta,**{k:v for k,v in gate.items() if not isinstance(v,list)},arms=len(arms)))
    for j,a in enumerate(arms):
        base=dict(**meta,range=("native","introduced")[a//9],thermal_band=BANDS[(a%9)//3],water_band=BANDS[a%3])
        tables["arm_support"].append(dict(**base,records=gate["records"][j],retained_records=gate["retained_records"][j],retained_blocks=gate["retained_blocks"][j]))
        if result is None:continue
        for k,ep in enumerate(D.ENDPOINTS):
            tables["curves"].append(dict(**base,endpoint=ep,**stat(result["mom"][:,j,k],gate)))
        for k in range(27):
            tables["states"].append(dict(**base,state=k,probability=float(result["states"][0,j,k])))
        for k,f in enumerate(D.FEATURES):
            tables["environment"].append(dict(**base,environment_feature=f,standardized_mean=float(result["env"][0,j,k])))
    if result is None:return
    for name,v in effects(result["mom"],coef).items():
        for k,ep in enumerate(D.ENDPOINTS):
            tables["contrasts"].append(dict(**meta,contrast=name,endpoint=ep,**stat(v[:,k],gate)))
    for name,v in effects(result["states"],coef).items():
        close(v.sum(1),0)
        tables["joint"].append(dict(**meta,contrast=name,**stat(.5*np.abs(v).sum(1),gate)))

def tables_for(species,x0,xs,ref,rs,p,n,iv,draws):
    t,tc=bins(x0[:,T],ref[:,T]);w,wc=bins(x0[:,P],ref[:,P])
    group=np.where(n,0,9)+3*t+w
    context=background(xs,rs)
    tables={k:[] for k in ("support","arm_support","curves","contrasts","states","environment","joint")}
    for mode in MODES:
        ctx=np.zeros(len(n),int) if mode=="marginal" else context
        for name,(cells,coef) in CASES.items():
            arms=[9*r+c for r in (0,1) for c in cells]
            meta=dict(species=species,mode=mode,case=name)
            gate,res=score(p,xs,group,ctx,iv,draws,arms)
            emit(meta,arms,coef,gate,res,tables)
    assert len(tables["support"])==32 and len(tables["arm_support"])==100
    return tables,dict(thermal_cutpoints=tc.tolist(),water_cutpoints=wc.tolist())

def run_joint(species,x0,xs,ref,rs,p,n,iv,draws,prior,previous_folder):
    checked=verify_prior(species,prior,previous_folder)
    tables,cuts=tables_for(species,x0,xs,ref,rs,p,n,iv,draws)
    OUT.mkdir(parents=True,exist_ok=False)
    # Fixed headers also cover a completely unsupported result.
    meta=["species","mode","case"];arm=meta+["range","thermal_band","water_band"]
    st=["value","lo","hi","delete_min","delete_max","delete_same_sign"]
    cols={"support":meta+["status","common_mass","contexts","bootstrap_draws","delete_blocks","arms"],
          "arm_support":arm+["records","retained_records","retained_blocks"],"curves":arm+["endpoint"]+st,
          "contrasts":meta+["contrast","endpoint"]+st,"states":arm+["state","probability"],
          "environment":arm+["environment_feature","standardized_mean"],"joint":meta+["contrast"]+st}
    for k,v in tables.items():
        df=pd.DataFrame(v,columns=cols[k]);df.to_csv(OUT/(k+".csv"),index=False)
    rec=dict(status="COMPLETE_THERMAL_WATER_RESPONSE",species=species,source=161089,weight="record",
             aggregate_only=True,prior_sha256=PRIOR_SHA,prior_replay_values=checked,
             common_counts=[int(n.sum()),int((~n).sum())],**cuts,
             rows={k:len(v) for k,v in tables.items()})
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("PASS thermal water outputs",rec["rows"],flush=True)

def self_test():
    rng=np.random.default_rng(326)
    group=np.repeat(np.arange(18),160);context=np.tile(np.repeat([0,1],80),18)
    iv=np.tile(np.arange(16),180);draws=np.vstack((np.ones((1,16),int),rng.multinomial(16,np.ones(16)/16,size=399)))
    t=(group%9)//3;p=group%3;r=group//9
    # known mean effects: thermal 2, water 3, interaction 4 in introduced.
    y=np.column_stack((t,2*t+3*p+4*r*t*p,context)).astype(float)
    payload=D.payload(y,np.array([.5,2.,.5]),np.array([1.5,10.,1.5]))
    x=rng.normal(size=(len(group),14))
    tables={k:[] for k in ("support","arm_support","curves","contrasts","states","environment","joint")}
    for mode in MODES:
        for name,(cells,coef) in CASES.items():
            arms=[9*a+b for a in (0,1) for b in cells]
            gate,res=score(payload,x,group,context,iv,draws,arms)
            assert gate["contexts"]==2 and gate["bootstrap_draws"]==399 and gate["delete_blocks"]==16
            close(gate["common_mass"],1)
            if name=="thermal_water_corners":
                close(effects(res["mom"],coef)["range_interaction"][:,1],16.)
            if name=="water_t2":
                close(effects(res["mom"],coef)["range_interaction"][:,1],16.)
            emit(dict(species="synthetic",mode=mode,case=name),arms,coef,gate,res,tables)
    assert len(tables["support"])==32 and len(tables["arm_support"])==100
    # 50 arms per mode (18 cell +24 pair +8 corner).
    assert len(tables["curves"])==1800 and len(tables["states"])==2700
    keep=~((group==17)&(context==1))
    gate,res=score(payload[keep],x[keep],group[keep],context[keep],iv[keep],draws,[0,8,9,17])
    close(gate["common_mass"],.5);assert gate["contexts"]==1
    keep=group!=17
    gate,res=score(payload[keep],x[keep],group[keep],context[keep],iv[keep],draws,[0,8,9,17])
    assert gate["status"]=="no_common_support" and res is None
    # Independent arithmetic: same-context marginal variance for a known two-context mixture.
    for a in range(18):
        ix=group==a
        gate,res=score(payload,x,group,context,iv,draws,[a])
        close(res["mom"][0,0,:3],y[ix].mean(0))
        close(res["mom"][0,0,3:6],y[ix].var(0))
        close(res["mom"][0,0,3:6],res["mom"][0,0,12:15]+res["mom"][0,0,15:18])
    print("PASS 32 production estimands, known thermal-water interaction, 399 draws, 16 deletions, support and variance closure",flush=True)

if __name__=="__main__":self_test()
