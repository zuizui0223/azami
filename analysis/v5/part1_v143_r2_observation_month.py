"""Observation-month composition control of the fixed V14.3 R2 projection."""
import argparse, json, gc
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_v143_r2_water_deficit as R
X,C,H,S,B,h=R.X,R.C,R.H,R.S,R.B,R.h
AXES=X.AXES
TRAITS=R.TRAITS
SPECS=("original","equal_month","same_month_original","same_month_observed")
CONTRASTS=(("equal_month","original"),("same_month_original","original"),
           ("same_month_observed","equal_month"),("same_month_observed","same_month_original"),
           ("same_month_observed","original"))
PHENO=("orientation_image_vertical_angle","corolla_lab_chroma","capitulum_outline_aspect_ratio")
CELL_KEYS=["accepted_key","_latcell","_loncell"]

def moments(x,y0,ym,has,w):
    """Within/between calendar month decomposition with fixed endpoint mass.

    Every sampled cell has equal total base weight, split equally among its
    observed months. The centered month means are nuisance group means;
    no calendar months are imputed and singleton groups contribute zero.
    """
    w=w/w.sum(axis=-1,keepdims=True)
    share=has/has.sum(axis=-1,keepdims=True)
    ya=np.einsum("knm,knmj->knj",share,ym)
    xx,xy0=R.endpoint_moments(x,y0,w)
    _,xy1=R.endpoint_moments(x,ya,w)
    mass=np.einsum("bkn,knm->bkm",w,share,optimize=True)
    xm=np.einsum("bkn,kni->bki",w,x)
    y0m=np.einsum("bkn,knj->bkj",w,y0)
    y1m=np.einsum("bkn,knj->bkj",w,ya)
    sx=np.einsum("bkn,knmi->bkmi",w,share[...,None]*x[:,:,None,:],optimize=True)
    sy0=np.einsum("bkn,knmj->bkmj",w,share[...,None]*y0[:,:,None,:],optimize=True)
    sy1=np.einsum("bkn,knmj->bkmj",w,share[...,None]*ym,optimize=True)
    dx=sx-mass[...,None]*xm[:,:,None,:]
    dy0=sy0-mass[...,None]*y0m[:,:,None,:]
    dy1=sy1-mass[...,None]*y1m[:,:,None,:]
    inv=np.divide(1.,mass,out=np.zeros_like(mass),where=mass>0)
    bx=np.einsum("bkm,bkmi,bkmj->bkij",inv,dx,dx,optimize=True)
    by0=np.einsum("bkm,bkmi,bkmj->bkij",inv,dx,dy0,optimize=True)
    by1=np.einsum("bkm,bkmi,bkmj->bkij",inv,dx,dy1,optimize=True)
    wx=xx-bx
    wx=(wx+wx.swapaxes(-1,-2))/2
    return ((xx,xy0),(xx,xy1),(wx,xy0-by0),(wx,xy1-by1))

def selftest():
    X.selftest()
    rng=np.random.default_rng(20261211)
    x=rng.normal(size=(3,8,6));y=rng.normal(size=(3,8,3))
    has=rng.random((3,8,12))>.6;has[:,:,0]=True
    ym=rng.normal(size=(3,8,12,3));ym[~has]=0
    w=rng.uniform(.05,2,(4,3,8))
    got=moments(x,y,ym,has,w)
    for b in range(4):
        for k in range(3):
            v=w[b,k]/w[b,k].sum()
            xx=np.zeros((6,6));xy0=np.zeros((6,3));xy1=np.zeros((6,3))
            for m in range(12):
                a=v*has[k,:,m]/has[k].sum(1);mass=a.sum()
                if not mass:continue
                a/=mass
                dx=x[k]-a@x[k]
                dy0=y[k]-a@y[k]
                dy1=ym[k,:,m]-a@ym[k,:,m]
                xx+=mass*(dx*a[:,None]).T@dx
                xy0+=mass*(dx*a[:,None]).T@dy0
                xy1+=mass*(dx*a[:,None]).T@dy1
            np.testing.assert_allclose(got[2][0][b,k],xx,atol=1e-12)
            np.testing.assert_allclose(got[2][1][b,k],xy0,atol=1e-12)
            np.testing.assert_allclose(got[3][1][b,k],xy1,atol=1e-12)
    beta=rng.normal(size=(6,3));ym=x[:,:,None,:]@beta+rng.normal(size=(3,1,12,3))
    ym[~has]=0
    q=moments(x,y,ym,has,np.ones((1,3,8)))[3]
    np.testing.assert_allclose(np.linalg.solve(q[0].sum(1)[0],q[1].sum(1)[0]),beta,atol=1e-10)
    print("PASS direct weighted month-centering identity and exact known coefficient recovery",flush=True)

def make_taxa(d,deg):
    c,_=C.geo_aggregate(d,deg,C.EXTRA)
    z,sc=C.standardise_cells(c,C.EXTRA)
    taxa=h.eligible_taxa(z)
    q=d.assign(_latcell=np.floor((d.latitude+90)/deg).astype(int),
               _loncell=np.floor((d.longitude+180)/deg).astype(int))
    q=q.merge(c[CELL_KEYS],on=CELL_KEYS,how="inner",validate="many_to_one")
    assert len(q)==int(c.n_photos.sum())
    md=q.groupby(CELL_KEYS+["month"],sort=True)[list(PHENO)].median()
    assert np.isfinite(md.to_numpy()).all()
    names=[];cellmonths=0;multi=0;overlap=0;shared=0
    for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(k);names.append(k)
        t["x"]=np.column_stack((t["x"],g[["_z6","_z7"]].to_numpy()))
        t["geo"]=g[["latitude","longitude"]].to_numpy()
        mi=pd.MultiIndex.from_arrays([np.repeat(g[col].to_numpy(),12) for col in CELL_KEYS]+[np.tile(np.arange(1,13),len(g))],names=CELL_KEYS+["month"])
        ym=md.reindex(mi).to_numpy().reshape(len(g),12,3)
        has=np.isfinite(ym).all(2)
        assert (has.sum(1)>0).all()
        assert (np.isfinite(ym).all(2)|np.isnan(ym).all(2)).all()
        ym=(ym-np.array([sc["global_mean"][a] for a in PHENO]))/np.array([sc["global_sd"][a] for a in PHENO])
        ym[~has]=0
        t["month_y"]=ym;t["month_has"]=has
        cellmonths+=int(has.sum());multi+=int((has.sum(1)>1).sum())
        overlap+=int((has.sum(0)>=2).any())
        shared+=int(has[:,has.sum(0)>=2].sum())
    assert (len(taxa),len(z),int(c.n_photos.sum()))==C.EXPECTED[deg]
    assert cellmonths==len(md)
    return taxa,dict(degrees=deg,taxa=len(taxa),cells=len(z),records=len(q),
        observed_cell_months=cellmonths,cells_multiple_months=multi,
        taxa_with_shared_month=overlap,cell_months_with_shared_month=shared)

def init(modes):
    return {key:[(np.zeros((len(v),6,6)),np.zeros((len(v),6,3))) for _ in SPECS] for key,v in modes.items()}

def accumulate(acc,mode,nw,mom,start,end):
    for (xx,xy),(a,b) in zip(acc[mode],mom,strict=True):
        xx[start:end]+=R.pool(nw,a)/R.DRAWS
        xy[start:end]+=R.pool(nw,b)/R.DRAWS

def run_grain(taxa,deg):
    k=len(taxa);n=R.N_BOOT
    sector=np.array([t["sector"] for t in taxa])
    blocks=[R.geographic_blocks(t["geo"]) for t in taxa]
    mult=np.random.default_rng(R.SEED+deg).multinomial(k,np.full(k,1/k),size=n)
    bm=np.random.default_rng(R.SEED).exponential(size=(n,R.N_BLOCKS))
    modes={"point":np.ones((1,k)),"taxon":mult,"crossed":mult}
    acc=init(modes)
    good={key:np.ones(len(v),bool) for key,v in modes.items()}
    rng=np.random.default_rng(20261109)
    info=[]
    for draw in range(R.DRAWS):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        x=np.concatenate((x0,(x0[:,:,0]*x0[:,:,4])[...,None]),axis=2)
        y0=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
        ym=np.stack([t["month_y"][p] for t,p in zip(taxa,ix,strict=True)])
        has=np.stack([t["month_has"][p] for t,p in zip(taxa,ix,strict=True)])
        b=np.stack([v[p] for v,p in zip(blocks,ix,strict=True)])
        pairs,support=h.matched_pairs(x0,y0,sector,C.THRESH)
        assert support["status"]=="qualified"
        i,j=pairs["i"],pairs["j"]
        p=np.bincount(np.r_[i,j],minlength=k)
        share=has/has.sum(-1,keepdims=True)
        shared_mass=(share*(has.sum(1)>=2)[:,None,:]).sum((1,2))/8
        info.append(dict(draw=draw,represented_taxa=int((p>0).sum()),
            represented_taxa_shared_month=int(((p>0)&(has.sum(1)>=2).any(1)).sum()),
            shared_month_weight=float(p@shared_mass/p.sum())))
        base=moments(x,y0,ym,has,np.ones((1,k,8)))
        for mode in ("point","taxon"):
            nw,ok=R.node_weights(modes[mode],i,j,k)
            good[mode]&=ok
            accumulate(acc,mode,nw,base,0,len(nw))
        for start in range(0,n,64):
            end=min(start+64,n)
            nw,ok=R.node_weights(mult[start:end],i,j,k)
            good["crossed"][start:end]&=ok
            m=moments(x,y0,ym,has,bm[start:end,b])
            accumulate(acc,"crossed",nw,m,start,end)
    fits={key:[R.fit(xx,xy,good[key]) for xx,xy in acc[key]] for key in modes}
    base=acc["point"][0][0][0];within=acc["point"][2][0][0]
    np.testing.assert_allclose(acc["point"][1][0][0],base,atol=1e-12)
    np.testing.assert_allclose(acc["point"][3][0][0],within,atol=1e-12)
    assert np.linalg.eigvalsh(base-within).min()>-1e-10
    def residual_info(a):
        if np.linalg.matrix_rank(a)<6:return 0.
        return float(1/np.linalg.inv(a)[4,4])
    summary=dict(climate_trace_retained=float(np.trace(within)/np.trace(base)),
        BIO15_residual_information_retained=residual_info(within)/residual_info(base),
        original_design_condition=float(np.linalg.cond(base)),
        same_month_design_condition=float(np.linalg.cond(within)),
        draws=len(info),mean_shared_month_weight=float(np.mean([q["shared_month_weight"] for q in info])),
        min_draw_taxa_shared_month=min(q["represented_taxa_shared_month"] for q in info))
    return fits,summary

def bounds(a):
    ok=np.isfinite(a).all(axis=(1,2))
    n=int(ok.sum())
    if n<.95*len(a):return np.full((2,6,3),np.nan),n
    return np.quantile(a[ok],[.025,.975],axis=0),n

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","metadata","prior","out"):ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert all(getattr(a,k) is not None for k in ("source","receipt","metadata","prior","out"))
    prior,_=R.load_prior(a.prior)
    d,prov=C.load_source(a.source,a.receipt,C.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    header=pd.read_csv(a.source,nrows=0).columns
    cols=["obs_id","accepted_key","latitude","longitude"]
    raw=pd.read_csv(a.source,usecols=cols+(["observed_on"] if "observed_on" in header else []),dtype={"obs_id":str},low_memory=False)
    assert len(raw)==313350 and raw.obs_id.is_unique
    frame=raw.loc[d.index].copy()
    np.testing.assert_array_equal(frame[["accepted_key","latitude","longitude"]].to_numpy(),d[["accepted_key","latitude","longitude"]].to_numpy())
    month=pd.to_datetime(R.date_column(frame,a.metadata),format="mixed",errors="coerce",utc=True).dt.month.to_numpy(float)
    assert np.isfinite(month).all() and ((month>=1)&(month<=12)).all()
    d["month"]=month.astype(int)
    rows=[];changes=[];support=[]
    for deg in (1,5):
        taxa,s=make_taxa(d,deg);f,summary=run_grain(taxa,deg)
        s.update(summary);support.append(s)
        for j,spec in enumerate(SPECS):
            beta=f["point"][j][0]
            ti,tn=bounds(f["taxon"][j]);ci,cn=bounds(f["crossed"][j])
            for i,axis in enumerate(AXES):
                for k,trait in enumerate(TRAITS):
                    b=float(beta[i,k]);tlo,thi=ti[:,i,k];clo,chi=ci[:,i,k]
                    if j==0:
                        ref=prior.loc[(deg,trait,axis)]
                        np.testing.assert_allclose([b,tlo,thi,clo,chi],
                            ref[["beta","prior_taxon_lo","prior_taxon_hi","prior_crossed_lo","prior_crossed_hi"]].to_numpy(float),
                            atol=1e-8,rtol=1e-7)
                    rows.append(dict(degrees=deg,model=spec,axis=axis,trait=trait,beta=b,
                        taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi,
                        valid_taxon=tn,valid_crossed=cn,
                        supported=bool(np.isfinite(b) and tn>=.95*R.N_BOOT and cn>=.95*R.N_BOOT)))
        for new,old in CONTRASTS:
            j,k=SPECS.index(new),SPECS.index(old)
            delta=f["point"][j][0]-f["point"][k][0]
            ti,tn=bounds(f["taxon"][j]-f["taxon"][k]);ci,cn=bounds(f["crossed"][j]-f["crossed"][k])
            for i,axis in enumerate(AXES):
                for t,trait in enumerate(TRAITS):
                    changes.append(dict(degrees=deg,new=new,old=old,axis=axis,trait=trait,
                        beta_change=float(delta[i,t]),taxon_lo=ti[0,i,t],taxon_hi=ti[1,i,t],
                        crossed_lo=ci[0,i,t],crossed_hi=ci[1,i,t],
                        valid_taxon=tn,valid_crossed=cn,
                        focal=(deg==1 and axis=="precipitation_seasonality" and trait=="chroma" and new=="same_month_observed" and old in ("original","same_month_original"))))
        del taxa,f;gc.collect()
        print("PASS original six-predictor replay and month decomposition",deg,flush=True)
    assert len(rows)==144 and len(changes)==180 and len(support)==2
    a.out.mkdir(parents=True,exist_ok=False)
    for name,tab in (("coefficients",rows),("paired_changes",changes),("support",support)):
        pd.DataFrame(tab).to_csv(a.out/(name+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V143_R2_OBSERVATION_MONTH_COMPLETE",source=prov,
        prior_sha256=R.PR267_SHA,original_coefficients_replayed=36,
        limitations="Fixed observed calendar-month support and original climate cell medians. Changed aggregation/centering, not same original phenotype estimand. Taxon and crossed geographic resampling only; no transplanted Matérn covariance. Photo date does not establish flowering stage, timing of anthesis or true temporal variation. No causal or independent confirmatory inference."),indent=2)+"\n")
    print(pd.DataFrame(rows).query("trait=='chroma' and axis=='precipitation_seasonality'").to_csv(index=False),flush=True)

if __name__=="__main__":main()
