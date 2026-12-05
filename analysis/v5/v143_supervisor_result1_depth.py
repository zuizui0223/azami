"""Fixed original-roster cell-depth sensitivity; aggregate-only outputs."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5.v143_supervisor_result1_aligned import (
    recover_native, EXPECTED, EXTRA, geo_aggregate, standardise_cells,
    h, distances, B, DRAWS, THRESH, group_statistics, solve, base_result,
)
OUT=Path("work/submission/supervisor_result1_depth")
CAPS=(8,16,32,"all")
SCOPES=("within_taxon","cross_taxon")

def stats(t,u,ia,ib,within,chunk=128):
    # Exact all pairs with bounded memory; support entirely climate-defined.
    x,y,g=t["x"][ia],t["y"][ia],t["geo"][ia]
    xx,yy,gg=u["x"][ib],u["y"][ib],u["geo"][ib]
    n=len(x);m=len(xx)
    total=near=0
    left=np.zeros(n,bool);right=np.zeros(m,bool)
    ss=np.zeros(4);gram=np.zeros((4,4));asum=np.zeros(4)
    for lo in range(0,n,chunk):
        hi=min(n,lo+chunk)
        mask=np.ones((hi-lo,m),bool)
        if within:
            mask=np.arange(lo,hi)[:,None]<np.arange(m)[None,:]
        a=(cdist(x[lo:hi],xx)<=THRESH)&mask
        near+=int(a.sum())
        left[lo:hi]|=a.any(1);right|=a.any(0)
        d=cdist(y[lo:hi],yy)[mask]
        l=np.log1p(distances(g[lo:hi],gg)[mask]/100.)
        z=np.column_stack([(~a[mask]).astype(float),l,l*l,d])
        total+=len(z);ss+=z.sum(0);gram+=z.T@z;asum+=z[a[mask]].sum(0)
    assert total==(n*(n-1)//2 if within else n*m)
    eligible=(2<=near<total) if within else (near>=3 and left.sum()>=2 and right.sum()>=2)
    if not eligible:return None,total,near
    p=near/total;q=1-p
    mean=ss/total
    cov=(gram/total-np.outer(mean,mean))/p
    contrast=(mean-asum/near)[[3,1,2]]
    np.testing.assert_allclose(cov[0,[3,1,2]],contrast,atol=1e-8,rtol=1e-8)
    np.testing.assert_allclose(cov[0,0],q,atol=1e-10)
    return np.r_[cov.ravel(),q,1/p,contrast],total,near

def direct_stats(t,u,ia,ib,within):
    x,y,g=t["x"][ia],t["y"][ia],t["geo"][ia]
    xx,yy,gg=u["x"][ib],u["y"][ib],u["geo"][ib]
    a=cdist(x,xx)<=THRESH
    d=cdist(y,yy);geo=distances(g,gg)
    if within:
        ix=np.triu_indices(len(ia),1)
        a=a[ix];d=d[ix];geo=geo[ix]
        eligible=2<=a.sum()<len(a)
    else:
        eligible=a.sum()>=3 and a.any(0).sum()>=2 and a.any(1).sum()>=2
    return (group_statistics(a,geo,d) if eligible else None),a.size,int(a.sum())

def selftest():
    rng=np.random.default_rng(81)
    def tax(n):
        return dict(x=rng.normal(0,.2,(n,5)),y=rng.normal(size=(n,3)),geo=np.column_stack([rng.uniform(-40,60,n),rng.uniform(-130,130,n)]))
    t=tax(24);u=tax(13)
    t["x"][-5:]+=2.;u["x"][-4:]+=2.
    for x,y,within in [(t,t,True),(t,u,False)]:
        a=stats(x,y,np.arange(len(x["x"])),np.arange(len(y["x"])),within,chunk=7)
        b=direct_stats(x,y,np.arange(len(x["x"])),np.arange(len(y["x"])),within)
        assert a[1:]==b[1:] and a[0] is not None
        np.testing.assert_allclose(a[0],b[0],atol=1e-8,rtol=1e-8)
    print("Chunked full-cell moments match direct calculation.",flush=True)

def draw_groups(taxa,ids,cross,full):
    fn=stats if full else direct_stats
    groups={s:[] for s in SCOPES}
    for k,t in enumerate(taxa):
        v,m,a=fn(t,t,ids[k],ids[k],True)
        if v is not None:groups["within_taxon"].append((k,k,v,m,a))
    for i,j in cross:
        v,m,a=fn(taxa[i],taxa[j],ids[i],ids[j],False)
        if v is not None:groups["cross_taxon"].append((i,j,v,m,a))
    sec=set(tuple(sorted((taxa[i]["sector"],taxa[j]["sector"]))) for i,j,*_ in groups["cross_taxon"])
    qualified=len(groups["cross_taxon"])>=40 and len(sec)>=2
    return groups,qualified

def summarize(draws,mult,grain,scope,cap,k):
    nr=len(draws)
    groups=set();informed=set()
    n_pair=n_analogue=0
    vals=[];boot=np.zeros((B,21));good=np.ones(B,bool)
    support_draws=[]
    for rows in draws:
        i=np.array([r[0] for r in rows],int);j=np.array([r[1] for r in rows],int)
        v=np.stack([r[2] for r in rows])
        vals.append(v.mean(0));support_draws.append(len(i))
        groups.update(zip(i.tolist(),j.tolist()))
        informed.update(zip(i[v[:,16]>0].tolist(),j[v[:,16]>0].tolist()))
        n_pair+=sum(r[3] for r in rows);n_analogue+=sum(r[4] for r in rows)
        w=mult[:,i].astype(float)
        if scope=="cross_taxon":w*=mult[:,j]
        d=w.sum(1)
        good&=d>0
        boot+=(w@v)/np.where(d>0,d,1)[:,None]/nr
    it=len(set(x for a in informed for x in a))
    assert len(informed)>=10 and it>=10
    base=base_result(np.mean(vals,0))
    assert base["condition_index"]<1e6
    data=boot[good];fit=solve(data);ok=np.isfinite(fit).all(1)
    assert ok.sum()>=.95*B
    idx=np.flatnonzero(good)[ok];data=data[ok];fit=fit[ok]
    t=data[:,18];ta=data[:,16]*fit[:,1]
    np.testing.assert_allclose(data[:,16]*fit[:,0],t,atol=1e-8,rtol=1e-8)
    unadj=np.quantile(t,[.025,.975]);adj=np.quantile(ta,[.025,.975])
    family=4 if cap==8 else 12
    bonf=np.quantile(ta,[.05/(2*family),1-.05/(2*family)])
    full=np.full(B,np.nan);full[idx]=ta
    row=dict(grain=grain,scope=scope,cap=cap,taxa_in_original_roster=k,
             draws=nr,informative_taxa=it,distinct_groups=len(groups),
             informative_groups=len(informed),group_draws=sum(support_draws),
             mean_groups_per_draw=np.mean(support_draws),pair_draws=n_pair,
             analogue_pair_draws=n_analogue,bootstrap_success=len(idx),**base,
             unadjusted_pointwise_lo=unadj[0],unadjusted_pointwise_hi=unadj[1],
             adjusted_pointwise_lo=adj[0],adjusted_pointwise_hi=adj[1],
             interval_family_size=family,adjusted_bonf_lo=bonf[0],adjusted_bonf_hi=bonf[1],
             positive_bonf=bool(bonf[0]>0))
    return row,full

def calculate(frame,grain):
    cells,_=geo_aggregate(frame,grain,EXTRA)
    z,_=standardise_cells(cells,EXTRA)
    taxa=h.eligible_taxa(z)
    assert (len(taxa),len(cells),int(cells.n_photos.sum()))==EXPECTED[grain]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    k=len(taxa);n=np.array([len(t["x"]) for t in taxa])
    cross=[(i,j) for i in range(k) for j in range(i+1,k) if taxa[i]["sector"]!=taxa[j]["sector"]]
    cov=dict(grain=grain,taxa=k,total_cells=int(n.sum()),min_cells=int(n.min()),
             q25_cells=float(np.quantile(n,.25)),median_cells=float(np.median(n)),
             q75_cells=float(np.quantile(n,.75)),max_cells=int(n.max()))
    cov.update({f"taxa_at_least_{m}":int((n>=m).sum()) for m in (8,16,32,64)})
    rr=np.random.default_rng(20261109);extra=np.random.default_rng(20261205)
    sampled={cap:[] for cap in CAPS}
    used={cap:[set() for _ in taxa] for cap in CAPS}
    for rep in range(DRAWS):
        eight=[rr.choice(nn,8,replace=False) for nn in n]
        expanded=[]
        for nn,ii in zip(n,eight,strict=True):
            unused=np.setdiff1d(np.arange(nn),ii)
            rest=extra.choice(unused,min(24,len(unused)),replace=False)
            expanded.append(np.r_[ii,rest])
        for cap in CAPS[:-1]:
            ids=[a[:cap] for a in expanded]
            for k0,a in enumerate(ids):used[cap][k0].update(a.tolist())
            sampled[cap].append(ids)
    sampled["all"]=[[np.arange(nn) for nn in n]]
    used["all"]=[set(range(nn)) for nn in n]
    mult=np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=B)
    rows=[];boot8={};baselines={}
    for cap in CAPS:
        valid={s:[] for s in SCOPES}
        for ids in sampled[cap]:
            g,qualified=draw_groups(taxa,ids,cross,cap=="all")
            # Original group-level support: no replacement of failed draws.
            assert qualified and len(g["within_taxon"])>0,(grain,cap,"unsupported draw")
            for scope in SCOPES:valid[scope].append(g[scope])
        ct=np.array([len(a) for a in used[cap]])
        for scope in SCOPES:
            row,boot=summarize(valid[scope],mult,grain,scope,cap,k)
            if cap==8:
                boot8[scope]=boot;baselines[scope]=row["adjusted_original_scale"]
                refs={(1,"within_taxon"):(.083954362371718,.02779960802834259,-.028947355203587814,.08257627043563524),
                      (1,"cross_taxon"):(.030485132046580873,.03471002198542629,-.09035922588826571,.1622392789929759),
                      (5,"within_taxon"):(.23860971009581933,.1596055828168258,.05372698059077273,.291246324897861),
                      (5,"cross_taxon"):(.0666214989245004,.04417427774706444,-.17706542513133902,.27099752825925594)}
                np.testing.assert_allclose([row["original_observed"],row["adjusted_original_scale"],row["adjusted_bonf_lo"],row["adjusted_bonf_hi"]],refs[grain,scope],atol=1e-9,rtol=1e-8)
            d=boot-boot8[scope];d=d[np.isfinite(d)]
            assert len(d)>=.90*B
            lo,hi=np.quantile(d,[.025,.975])
            row.update(mean_cells_per_taxon_per_draw=float(np.mean([len(a) for ids in sampled[cap] for a in ids])),
                total_distinct_cells_used=int(ct.sum()),fraction_distinct_cells_used=float(ct.sum()/n.sum()),
                median_taxon_fraction_used=float(np.median(ct/n)),
                change_vs_eight=row["adjusted_original_scale"]-baselines[scope],
                change_vs_eight_pointwise_lo=lo,change_vs_eight_pointwise_hi=hi)
            rows.append(row)
        print(f"grain {grain}, cap {cap}: all fixed-scope contrasts complete",flush=True)
    return cov,rows

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    frame=recover_native()
    cov=[];rows=[]
    for grain in (1,5):
        a,b=calculate(frame,grain);cov.append(a);rows.extend(b)
    assert len(rows)==16
    pd.DataFrame(cov).to_csv(OUT/"cell_coverage.csv",index=False)
    pd.DataFrame(rows).to_csv(OUT/"depth_sensitivity.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="RESULT1_CELL_DEPTH_COMPLETE",
        caps=list(CAPS),grains=[1,5],source_records=len(frame),bootstrap=B,
        original_eight_aligned_reproduced=True,nested_draws=24,full_draws=1,
        sensitivity_interval_family_size=12,source_rows_exported=0,
        interpretation="Fixed original roster; eligible groups may change with depth. Sensitivity conditional on observed cells, no independent confirmation."),indent=2)+"\n")
    print("All sixteen endpoints complete.",flush=True)
if __name__=="__main__":main()
