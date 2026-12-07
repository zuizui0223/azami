"""Whole Part I community sensitivity: binary resemblance, signed response, descriptive PCA.
No private identifiers in outputs. Original fixed draws and weighting are replayed.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE,load_source,geo_aggregate,standardise_cells,SOURCE_N
from analysis.v5.part1_community_context import KEY,GRID,grid_keys,EXTRA,DRAWS,RAREFY,UV,EXPECTED
from analysis.v5.part1_bidirectional_distance import great_circle

THRESH=.9*np.sqrt(5/3)
BS=3999
SS=499
MIN=10
SCOPES=("full_base","full_counts","composition_base","composition_adjusted","dispersion_base","dispersion_adjusted")
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
BREF={(1,"within"):.039550151404534425,(5,"within"):.20963222503184115,
      (1,"cross"):.026808763063994094,(5,"cross"):.00644030855185601}
CREF=Path("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv")
CROSS=np.indices((8,8)).reshape(2,-1)

def xyz(geo):
    lat,lon=np.deg2rad(geo).T
    return np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])

def make_context(raw,d,z,meta,deg):
    r=grid_keys(raw,deg);e=grid_keys(d,deg)
    counts=r.groupby(KEY).size().unstack("accepted_key",fill_value=0)
    names=counts.columns
    codes={k:i for i,k in enumerate(names)}
    # Fit five fixed Hellinger incidence axes on all observed native geographic
    # cells, without trait data or weights derived from responses.
    ct=counts.to_numpy(np.int64);inc=ct>0
    H=inc/np.sqrt(inc.sum(1))[:,None]
    centered=H-H.mean(0)
    ev,V=np.linalg.eigh(centered.T@centered)
    V=V[:,::-1][:,:5]
    explained=float(ev[-5:].sum()/ev.sum())
    assert np.isfinite(explained)
    # All complete taxon-cell medians, including taxa ineligible as focal.
    t=e.groupby(KEY)[list(PHENOTYPE)].median()
    val=np.stack([((t[p]-meta["global_mean"][p])/meta["global_sd"][p]).unstack("accepted_key")
         .reindex(index=counts.index,columns=names).to_numpy() for p in PHENOTYPE],axis=-1)
    valid=np.isfinite(val).all(-1)
    assert np.array_equal(valid,np.isfinite(val).any(-1))
    v0=np.where(valid[...,None],val,0.)
    ss=(v0*v0).sum(-1)
    ctx=dict(ct=ct,inc=inc,proj=inc@V,V=V,rich=inc.sum(1),records=ct.sum(1),
      valid=valid,vals=v0,sq=ss,ncomplete=valid.sum(1),sumvals=v0.sum(1),sumsq=ss.sum(1))
    cells=counts.index.get_indexer(pd.MultiIndex.from_frame(z[GRID]))
    assert (cells>=0).all()
    own=np.array([codes[k] for k in z.accepted_key])
    assert (ct[cells,own]>=z.n_photos).all()
    np.testing.assert_allclose(val[cells,own],z[["_z3","_z4","_z5"]],atol=1e-10)
    return ctx,cells,own,explained

def endpoint(ctx,idx,own,other):
    """Remove both focal taxa from each endpoint, once if same taxon."""
    rem=[own] if own==other else [own,other]
    n=ctx["ct"][idx][:,rem]
    present=n>0
    rich=ctx["rich"][idx]-present.sum(1)
    rec=ctx["records"][idx]-n.sum(1)
    focal=ctx["ct"][idx,own]
    assert (rich>=0).all() and (rec>=rich).all() and (focal>0).all()
    counts=np.log1p(np.column_stack([rich,rec,focal]))
    bits=ctx["inc"][idx].copy();bits[:,rem]=False
    proj=ctx["proj"][idx]-present@ctx["V"][rem]
    pc=np.divide(proj,np.sqrt(rich)[:,None],out=np.full_like(proj,np.nan),where=rich[:,None]>0)
    ok=ctx["valid"][idx][:,rem]
    k=ctx["ncomplete"][idx]-ok.sum(1)
    su=ctx["sumvals"][idx]-ctx["vals"][idx][:,rem].sum(1)
    sq=ctx["sumsq"][idx]-ctx["sq"][idx][:,rem].sum(1)
    v=np.full(len(idx),np.nan);m=k>=2
    v[m]=(sq[m]-(su[m]**2).sum(1)/k[m])/(k[m]-1)
    assert (v[m]>=-1e-7).all()
    return counts,bits,pc,np.sqrt(np.maximum(v,0)),rich

def dissimilarity(a,b,u,v):
    aa,bb=a[u],b[v]
    s=(aa&bb).sum(1);l=aa.sum(1)-s;r=bb.sum(1)-s
    ok=(s+l>0)&(s+r>0)
    mn=np.minimum(l,r)
    x=np.full((len(u),2),np.nan)
    x[ok,0]=mn[ok]/(s[ok]+mn[ok])
    x[ok,1]=(l[ok]+r[ok])/(2*s[ok]+l[ok]+r[ok])-x[ok,0]
    assert np.nanmin(x,initial=0)>=-1e-10
    return x,ok

def mean_gap(a,b,u,v):
    l,r=a[u],b[v]
    return np.stack([(l+r)/2,abs(l-r)],axis=-1).reshape(len(u),-1)

def gram(x,y):
    q=np.column_stack([x,y]);q-=q.mean(0)
    return q.T@q/len(q)

def solve(m,p,k):
    a=m[...,:p,:p];b=m[...,:p,p:]
    s=np.sqrt(np.maximum(np.diagonal(a,axis1=-2,axis2=-1),0))
    safe=np.where(s>1e-12,s,1)
    cc=a/safe[...,None,:]/safe[...,:,None]
    eig=np.linalg.eigvalsh(cc)
    ok=(s>1e-12).all(-1)&(eig[...,0]>1e-9)&(eig[...,0]*1e9>eig[...,-1])
    out=np.full(m.shape[:-2]+(p,k),np.nan)
    if ok.any():out[ok]=np.linalg.solve(cc[ok],b[ok]/safe[ok,:,None])/safe[ok,:,None]
    return out

def diagnostics(m,p):
    a=m[:p,:p];sd=np.sqrt(np.diag(a))
    if (sd<=1e-12).any():return np.nan,np.nan
    cc=a/np.outer(sd,sd);c=float(np.linalg.cond(cc))
    return c,float(np.diag(np.linalg.inv(cc)).max()) if c<1e9 else np.nan

def aggregate(m,w):
    total=w.sum(1)
    norm=np.divide(w,total[:,None],out=np.zeros_like(w,dtype=float),where=total[:,None]>0)
    return (norm@m.reshape(len(m),-1)).reshape(len(w),m.shape[1],m.shape[2])

def interval(v,b):
    point=float(v[0]);r=v[1:b+1];r=r[np.isfinite(r)]
    if not np.isfinite(point) or len(r)<.9*b:return dict(estimate=point,lo=np.nan,hi=np.nan,p=np.nan,valid=len(r))
    lo,hi=np.quantile(r,[.025,.975])
    return dict(estimate=point,lo=float(lo),hi=float(hi),p=float((1+(abs(r-point)>=abs(point)).sum())/(len(r)+1)),valid=len(r))

def b_design(x,y,g,A,B,u,v):
    c=np.linalg.norm(x[0][u]-x[1][v],axis=1)
    dy=np.linalg.norm(y[0][u]-y[1][v],axis=1)
    l=np.log1p(great_circle(g[0][u],g[1][v])/100)
    base=np.column_stack([(c>THRESH).astype(float),l,l*l])
    adj=mean_gap(A[0],B[0],u,v)
    cp,ok=dissimilarity(A[1],B[1],u,v)
    disp=mean_gap(A[3][:,None],B[3][:,None],u,v)
    full=np.column_stack([base,adj]);com=np.column_stack([full,cp])
    dd=ok&np.isfinite(disp).all(1)
    return dy[:,None],[(base,np.ones(len(u),bool)),(full,np.ones(len(u),bool)),
        (base,ok),(com,ok),(base,dd),(np.column_stack([com,disp]),dd)]

def s_design(x,y,g,A,B,u,v):
    dx=x[0][u]-x[1][v];dy=y[0][u]-y[1][v]
    # Signed covariate differences transform together with trait/climate
    # differences if the arbitrary order of taxa is reversed.
    geo=xyz(g[0])[u]-xyz(g[1])[v]
    cov=A[0][u]-B[0][v]
    full=np.column_stack([dx,geo,cov])
    pc=A[2][u]-B[2][v];ok=np.isfinite(pc).all(1)
    com=np.column_stack([full,pc])
    disp=A[3][u]-B[3][v];dd=ok&np.isfinite(disp)
    return dy,[(dx,np.ones(len(u),bool)),(full,np.ones(len(u),bool)),
        (dx,ok),(com,ok),(dx,dd),(np.column_stack([com,disp]),dd)]

def pca_a(z,ctx,cells,own,deg):
    # A is descriptive; assess the displayed 3-trait space's weighting
    # sensitivity. Keep the original z scale and report only eigen summaries.
    y=z[["_z3","_z4","_z5"]].to_numpy()
    n=z.groupby("accepted_key").size()
    wt=z.accepted_key.map(1/n).to_numpy(float)
    rows=[]
    for name,w in [("cell_equal",np.ones(len(y))),("taxon_equal",wt)]:
        w=w/w.sum();d=y-w@y;ev,V=np.linalg.eigh((d*w[:,None]).T@d)
        for j in range(3):
            axis=V[:,2-j];axis*=np.sign(axis[np.argmax(abs(axis))])
            rows.append(dict(degrees=deg,weighting=name,pc=j+1,fraction=ev[2-j]/ev.sum(),
                 angle_loading=axis[0],chroma_loading=axis[1],outline_loading=axis[2]))
    return rows

def calculate(deg,d,raw):
    cells,_=geo_aggregate(d,deg,EXTRA);z,meta=standardise_cells(cells,EXTRA)
    z=z.sort_values(KEY).reset_index(drop=True)
    ctx,cell,own,ev=make_context(raw,d,z,meta,deg)
    taxa=h.eligible_taxa(z);k=len(taxa)
    assert (k,len(z))==EXPECTED[deg]
    for t,(_,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        ix=g.index.to_numpy();t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy();t["cell"]=cell[ix];t["own"]=int(own[ix[0]])
    sec=np.array([t["sector"] for t in taxa])
    ii,jj=np.triu_indices(k,1);mask=sec[ii]!=sec[jj];ii,jj=ii[mask],jj[mask]
    groups={"within":(np.arange(k),np.arange(k)),"cross":(ii,jj)}
    lookup={(a,b):i for i,(a,b) in enumerate(zip(ii,jj))}
    bp=(3,9,3,11,3,13);sp=(5,11,5,16,5,17)
    bm={s:[np.zeros((len(ab[0]),p+1,p+1)) for p in bp] for s,ab in groups.items()}
    bn={s:np.zeros((len(ab[0]),6),int) for s,ab in groups.items()}
    bdy={s:np.zeros_like(bn[s]) for s in groups}
    binf={s:np.zeros_like(bn[s]) for s in groups}
    # Original signed estimand normalizes pair weights within each draw,
    # then averages the draws. Retain this rather than pooling dyads.
    sm=[np.zeros((SS+1,p+3,p+3)) for p in sp]
    svalid=np.ones((SS+1,6),bool)
    scount=np.zeros((DRAWS,6,3),int)
    mults=np.vstack([np.ones(k,int),np.random.default_rng(20261112).multinomial(k,np.full(k,1/k),size=SS)])
    rng=np.random.default_rng(20261109)
    for rep in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,picks)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,picks)])
        geo=np.stack([t["geo"][a] for t,a in zip(taxa,picks)])
        ids=np.stack([t["cell"][a] for t,a in zip(taxa,picks)])
        pair,stat=h.matched_pairs(x,y,sec,THRESH);assert stat["status"]=="qualified"
        eligible={lookup[a,b]:j for j,(a,b) in enumerate(zip(pair["i"],pair["j"]))}
        sg=[np.zeros((len(eligible),p+3,p+3)) for p in sp]
        sok=np.zeros((len(eligible),6),bool);sdn=np.zeros_like(sok,dtype=int)
        for scope,(aids,bids) in groups.items():
            u,v=UV if scope=="within" else CROSS
            for j,(a,b) in enumerate(zip(aids,bids)):
                A=endpoint(ctx,ids[a],taxa[a]["own"],taxa[b]["own"])
                B=A if a==b else endpoint(ctx,ids[b],taxa[b]["own"],taxa[a]["own"])
                xx=(x[a],x[b]);yy=(y[a],y[b]);gg=(geo[a],geo[b])
                Y,design=b_design(xx,yy,gg,A,B,u,v)
                for s,(X,ok) in enumerate(design):
                    if ok.sum()<3:continue
                    bm[scope][s][j]+=gram(X[ok],Y[ok]);bn[scope][j,s]+=1
                    bdy[scope][j,s]+=ok.sum()
                    binf[scope][j,s]+=int(np.unique(X[ok,0]).size>1)
                if scope=="cross" and j in eligible:
                    m=eligible[j];Y,design=s_design(xx,yy,gg,A,B,u,v)
                    for s,(X,ok) in enumerate(design):
                        if ok.sum()<3:continue
                        sg[s][m]=gram(X[ok],Y[ok]);sok[m,s]=True;sdn[m,s]=ok.sum()
        w=mults[:,pair["i"]]*mults[:,pair["j"]]
        for s in range(6):
            ok=sok[:,s]
            nt=len(set(pair["i"][ok])|set(pair["j"][ok]))
            scount[rep,s]=[ok.sum(),nt,sdn[:,s].sum()]
            if nt<MIN or ok.sum()<MIN:svalid[:,s]=False
            ww=w*ok[None,:];svalid[:,s]&=ww.sum(1)>0
            sm[s]+=aggregate(sg[s],ww)/DRAWS
    rows=[];support=[];changes=[]
    multb=np.vstack([np.ones(k,int),np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=BS)])
    for scope,(a,b) in groups.items():
        w=multb[:,a].astype(float)
        if scope=="cross":w*=multb[:,b]
        vals=[]
        for s,p in enumerate(bp):
            valid=bn[scope][:,s]>=12
            info=valid&(binf[scope][:,s]>0)
            nt=len(set(a[info])|set(b[info]))
            ww=w*valid[None,:]
            mat=np.divide(bm[scope][s],bn[scope][:,s,None,None],out=np.zeros_like(bm[scope][s]),where=bn[scope][:,s,None,None]>0)
            m=aggregate(mat,ww)
            v=solve(m,p,1)[:,0,0]
            if info.sum()<MIN or nt<MIN:v[:]=np.nan
            vals.append(v)
            c,vif=diagnostics(m[0],p)
            support.append(dict(degrees=deg,analysis="B",level=scope,scope=SCOPES[s],groups=int(valid.sum()),
                 taxa=len(set(a[valid])|set(b[valid])),informative_taxa=nt,draw_dyads=int(bdy[scope][valid,s].sum()),
                 condition=c,max_vif=vif))
            rows.append(dict(degrees=deg,analysis="B",level=scope,scope=SCOPES[s],
                 axis="nonanalogue",trait="joint_distance",**interval(v,BS)))
        np.testing.assert_allclose(vals[0][0],BREF[deg,scope],rtol=0,atol=1e-8)
        for a,b in ((0,1),(2,3),(4,5)):
            changes.append(dict(degrees=deg,analysis="B",level=scope,base=SCOPES[a],adjusted=SCOPES[b],
                 axis="nonanalogue",trait="joint_distance",**interval(vals[b]-vals[a],BS)))
    vals=[]
    for s,p in enumerate(sp):
        m=sm[s];v=solve(m,p,3);v[~svalid[:,s]]=np.nan;vals.append(v)
        c,vif=diagnostics(m[0],p)
        support.append(dict(degrees=deg,analysis="R2",level="cross_signed",scope=SCOPES[s],
             groups=float(scount[:,s,0].mean()),taxa=int(scount[:,s,1].min()),
             informative_taxa=np.nan,draw_dyads=int(scount[:,s,2].sum()),condition=c,max_vif=vif))
        for i,axis in enumerate(AXES):
            for j,trait in enumerate(TRAITS):
                rows.append(dict(degrees=deg,analysis="R2",level="cross_signed",scope=SCOPES[s],
                     axis=axis,trait=trait,**interval(v[:,i,j],SS)))
    ref=pd.read_csv(CREF)
    q=ref[(ref.degrees==deg)&(ref["sample"]=="all_cells")&(ref.scale=="within_pair")].set_index(["axis","trait"])
    for i,axis in enumerate(AXES):
        for j,trait in enumerate(TRAITS):
            r=q.loc[(axis,trait)]
            np.testing.assert_allclose(vals[0][0,i,j],r.beta,rtol=1e-8,atol=1e-9)
            np.testing.assert_allclose(np.quantile(vals[0][1:,i,j],[.025,.975]),[r.lo,r.hi],rtol=1e-8,atol=1e-9)
            for a,b in ((0,1),(2,3),(4,5)):
                changes.append(dict(degrees=deg,analysis="R2",level="cross_signed",base=SCOPES[a],adjusted=SCOPES[b],
                     axis=axis,trait=trait,**interval(vals[b][:,i,j]-vals[a][:,i,j],SS)))
    return rows,support,changes,pca_a(z,ctx,cell,own,deg),dict(degrees=deg,taxa=k,taxon_cells=len(z),
       geographic_cells=z[GRID].drop_duplicates().shape[0],community_pc5_variance=ev)

def main():
    p=argparse.ArgumentParser()
    for key in ("source","receipt","out"):p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    d,prov=load_source(a.source,a.receipt,EXTRA);assert len(d)==157822 and d.accepted_key.nunique()==242
    raw=pd.read_csv(a.source,usecols=["obs_id","accepted_key","latitude","longitude"],dtype={"obs_id":str},low_memory=False)
    assert len(raw)==SOURCE_N and raw.obs_id.is_unique and raw.obs_id.notna().all()
    raw=raw.loc[raw.accepted_key.notna()&raw.latitude.between(-90,90)&raw.longitude.between(-180,180)]
    assert len(raw)==313350 and raw.accepted_key.nunique()==306
    rows=[];support=[];changes=[];pca=[];coverage=[]
    for deg in (1,5):
        r,s,c,p,g=calculate(deg,d,raw);rows+=r;support+=s;changes+=c;pca+=p;coverage.append(g)
    t=pd.DataFrame(rows);t["holm"]=np.nan;t["family"]=""
    adj=t.scope.isin(["full_counts","composition_adjusted","dispersion_adjusted"])
    focal=(t.axis.eq("annual_rain")&t.trait.eq("angle"))|(t.axis.eq("precipitation_seasonality")&t.trait.eq("chroma"))
    for name,mask in {"B_12":adj&t.analysis.eq("B"),"R2_focal_12":adj&t.analysis.eq("R2")&focal,
         "R2_other_78":adj&t.analysis.eq("R2")&~focal}.items():
        assert mask.sum()==int(name.rsplit("_",1)[-1])
        v=t.loc[mask,"p"];t.loc[mask,"holm"]=np.where(v.notna(),multipletests(v.fillna(1),method="holm")[1],np.nan)
        t.loc[mask,"family"]=name
    a.out.mkdir(parents=True,exist_ok=True)
    tables={"coefficients":t,"support":pd.DataFrame(support),"changes":pd.DataFrame(changes),"pca":pd.DataFrame(pca),"coverage":pd.DataFrame(coverage)}
    for name,v in tables.items():
        v.to_csv(a.out/(name+".csv"),index=False)
        # full tables in artifact; only focal coefficients and summaries in logs
        if name=="coefficients":v=v[(v.analysis=="B")|((v.axis=="annual_rain")&(v.trait=="angle"))|((v.axis=="precipitation_seasonality")&(v.trait=="chroma"))]
        if name=="changes":v=v[(v.analysis=="B")|((v.axis=="annual_rain")&(v.trait=="angle"))|((v.axis=="precipitation_seasonality")&(v.trait=="chroma"))]
        print(name.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="exploratory_post_result_sensitivity",source=prov,
       rarefy=8,draws=24,b_boot=BS,s_boot=SS,
       B="binary climate indicator; all original within and cross-sector dyads; equal group/draw; log geography and square",
       R2="original cross-sector climate-qualified group draws; signed endpoint differences; original per-draw node weight normalization",
       counts="both focal taxa excluded from background at both endpoints; own record count retained",
       composition="B Simpson turnover plus nestedness; signed R2 five fixed Hellinger incidence PCA coordinate differences",
       dispersion="nonfocal complete-taxon cell median RMS sample variance; at least two other taxa per endpoint",
       signed_geography="unit-sphere Cartesian coordinate differences",
       A="descriptive equal cell versus equal taxon covariance of three traits in original global z scale",
       original_replays=True,no_raw_exports=True,phylogeny_not_adjusted=True),indent=2)+"\n")
    print("PASS original B point estimates and all original R2 point estimates and 95% intervals",flush=True)

if __name__=="__main__":main()
