"""Full native taxonomic coverage: observation hierarchy and all-cell regional structure.
No minimum taxon sample size. No record/taxon/cell IDs in outputs.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v4.s1_climate_trait_hypervolume import standardise_cells
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

BOOT=3999
ENDS=("joint3","joint2_angle_chroma")+B.TRAITS
CLIM=B.CLIMATE+B.EXTRA
THRESH=.9/np.sqrt(3)
TOL=np.log(1.25)
WEIGHTS=("taxon_equal_photo","photo_equal_global","taxon_equal_density100")

def counts_boot(n,seed):
    return np.vstack([np.ones(n),np.random.default_rng(seed).multinomial(n,np.full(n,1/n),size=BOOT)])

def norm_rows(w):
    den=w.sum(1)
    return np.divide(w,den[:,None],out=np.zeros_like(w,dtype=float),where=den[:,None]>0)

def trait_cohorts(source):
    cols=["obs_id","accepted_key","latitude","longitude",*CLIM,*B.PHENOTYPE,
          *(p+"__eligible" for p in B.PHENOTYPE)]
    raw=pd.read_csv(source,usecols=cols,dtype={"obs_id":str},low_memory=False)
    assert len(raw)==313350 and raw.obs_id.notna().all() and raw.obs_id.is_unique
    geo=raw[["latitude","longitude"]].to_numpy(float)
    g=np.isfinite(geo).all(1)&raw.latitude.between(-90,90)&raw.longitude.between(-180,180)
    climate=np.isfinite(raw[list(CLIM)].to_numpy(float)).all(1)
    out={};coverage=[]
    for j,p in enumerate(B.PHENOTYPE):
        qc=raw[p+"__eligible"].fillna(False).eq(True)&np.isfinite(raw[p])
        if j==0:qc &=raw[p].between(0,180)
        ok=qc&g&climate
        out[B.TRAITS[j]]=raw.loc[ok,["accepted_key","latitude","longitude",*CLIM,p]].copy()
        coverage.append(dict(cohort=B.TRAITS[j],raw_records=len(raw),raw_taxa=raw.accepted_key.nunique(),
                             qc_records=int(qc.sum()),qc_taxa=raw.loc[qc,"accepted_key"].nunique(),
                             eligible_records=int(ok.sum()),eligible_taxa=raw.loc[ok,"accepted_key"].nunique()))
    return out,coverage

def hierarchy(d,cohort,mean,sd,seed):
    traits=B.TRAITS if cohort=="joint" else (cohort,)
    cols=list(CLIM)+[B.PHENOTYPE[B.TRAITS.index(t)] for t in traits]
    scaleidx=list(range(5))+[5+B.TRAITS.index(t) for t in traits]
    data=[]
    for _,g in d.groupby("accepted_key",sort=True):
        geo=g[["latitude","longitude"]].to_numpy(float)
        z=(g[cols].to_numpy(float)-mean[scaleidx])/sd[scaleidx]
        data.append((z,geo,B.norm(B.local_weights(geo,100))))
    n=len(data);N=np.array([len(z) for z,_,_ in data]);W0=counts_boot(n,seed)
    rows=[];signed=[];coverage=[]
    for weight in WEIGHTS:
        W=norm_rows(W0*(N[None,:] if weight=="photo_equal_global" else 1.))
        mu=[];V=[];cells={1:[],5:[]}
        for z,g,dw in data:
            w=dw if weight=="taxon_equal_density100" else np.full(len(z),1/len(z))
            mu.append(w@z);V.append(B.cov(z,w))
            for deg in (1,5):cells[deg].append(B.cell_moments(z,g,w,deg))
        mu=np.stack(mu);V=np.stack(V)
        within=B.aggregate(V,W);between=B.batched_cov(mu,W);total=within+between
        M={deg:{key:np.stack([c[key] for c in cells[deg]]) for key in ("local","regional")} for deg in (1,5)}
        Q={deg:{key:B.aggregate(v,W) for key,v in m.items()} for deg,m in M.items()}
        for q in Q.values():np.testing.assert_allclose(q["local"]+q["regional"],within,atol=1e-9)
        middle=Q[5]["local"]-Q[1]["local"]
        assert np.linalg.eigvalsh(middle).min()>-1e-8
        def shares(grain,level,C):
            x=np.diagonal(C[:,5:,5:],axis1=1,axis2=2)
            den=np.diagonal(total[:,5:,5:],axis1=1,axis2=2)
            for i,t in enumerate(traits):
                rows.append(dict(cohort=cohort,weight=weight,grain=grain,level=level,trait=t,
                                 **B.report(x[:,i]/den[:,i],False)))
            if cohort=="joint":
                for t,ix in (("joint3",slice(None)),("joint2_angle_chroma",slice(0,2))):
                    rows.append(dict(cohort=cohort,weight=weight,grain=grain,level=level,trait=t,
                                     **B.report(x[:,ix].sum(1)/den[:,ix].sum(1),False)))
        for level,C in (("within_1",Q[1]["local"]),("among_1_within_5",middle),("among_5_within_taxon",Q[5]["regional"]),("among_taxa",between),("within_taxon",within)):
            shares("nested",level,C)
        for deg in (1,5):
            q=Q[deg]
            for level,C in (("local",q["local"]),("regional",q["regional"]),("within_taxon",within),("among_taxa",between)):
                shares(str(deg),level,C)
            mats=dict(local=q["local"],regional=q["regional"],within_taxon=within,among_taxa=between)
            beta={k:B.slopes(v[:,:5,:5],v[:,:5,5:]) for k,v in mats.items()}
            beta["regional_minus_local"]=beta["regional"]-beta["local"]
            beta["among_taxa_minus_regional"]=beta["among_taxa"]-beta["regional"]
            info={k:np.diagonal(v[:,:5,:5],axis1=1,axis2=2)>1e-12 for k,v in M[deg].items()}
            info["within_taxon"]=np.diagonal(V[:,:5,:5],axis1=1,axis2=2)>1e-12
            info["among_taxa"]=np.ones((n,5),bool)
            info["regional_minus_local"]=info["regional"]&info["local"]
            info["among_taxa_minus_regional"]=info["regional"]
            for level,b in beta.items():
                for i,axis in enumerate(B.AXES):
                    for j,t in enumerate(traits):
                        signed.append(dict(cohort=cohort,weight=weight,grain=deg,level=level,axis=axis,trait=t,
                            taxa=n,taxa_with_axis_variation=int(info[level][:,i].sum()),
                            **B.report(b[:,i,j],cohort=="joint" and weight=="taxon_equal_photo")))
            cs=cells[deg]
            coverage.append(dict(cohort=cohort,weight=weight,grain=deg,taxa=n,records=int(N.sum()),cells=sum(len(c["mass"]) for c in cs),
                taxa_one_record=int((N==1).sum()),taxa_one_cell=sum(len(c["mass"])==1 for c in cs),
                singleton_cells=sum(int((c["count"]==1).sum()) for c in cs),
                singleton_mass=float(W[0]@np.array([c["mass"][c["count"]==1].sum() for c in cs]))))
        print("PASS all-observation hierarchy",cohort,weight,n,int(N.sum()),flush=True)
    return rows,signed,coverage

def all_cells(d,deg,legacy):
    work=d.copy()
    code=B.codes(work[["latitude","longitude"]].to_numpy(float),deg)
    work["_latcell"]=code[:,0];work["_loncell"]=code[:,1]
    cols=list(CLIM)+list(B.PHENOTYPE)
    cells=work.groupby(["accepted_key","_latcell","_loncell"],sort=True).agg(
        **{c:(c,"median") for c in cols},latitude=("latitude","median"),longitude=("longitude","median"),
        n_photos=(B.PHENOTYPE[0],"size")).reset_index()
    assert cells.n_photos.sum()==len(d) and cells.accepted_key.nunique()==242
    _,scale=standardise_cells(legacy,B.EXTRA)
    taxa=[];names=[]
    for name,g in cells.groupby("accepted_key",sort=True):
        z=np.column_stack([(g[c].to_numpy(float)-scale["global_mean"][c])/scale["global_sd"][c] for c in cols])
        geo=g[["latitude","longitude"]].to_numpy(float)
        sector=int(np.bincount(geographic_sector(geo[:,1]),minlength=3).argmax())
        taxa.append(dict(x=z[:,:5],y=z[:,5:],geo=geo,sector=sector,records=int(g.n_photos.sum()),cells=len(g)))
        names.append(name)
    return taxa,names,cells

def nearest_match(g,y,near,tol=TOL):
    if not near.any() or near.all():return None
    a,b=g[near],g[~near]
    unique,idx=np.unique(b,return_inverse=True)
    cnt=np.bincount(idx)
    target=np.column_stack([np.bincount(idx,weights=y[~near,j]) for j in range(y.shape[1])])/cnt[:,None]
    p=np.searchsorted(unique,a)
    l=np.clip(p-1,0,len(unique)-1);r=np.clip(p,0,len(unique)-1)
    dl=abs(a-unique[l]);dr=abs(a-unique[r])
    use=np.minimum(dl,dr)<=tol
    if not use.any():return None
    tied=np.isclose(dl,dr,atol=1e-12,rtol=0)&(l!=r)
    ref=np.where((dl<=dr)[:,None],target[l],target[r])
    # Average every tied control, not merely the two unique distance groups.
    ref[tied]=(cnt[l[tied],None]*target[l[tied]]+cnt[r[tied],None]*target[r[tied]])/(cnt[l[tied]]+cnt[r[tied]])[:,None]
    return (y[near][use]-ref[use]).mean(0),int(use.sum())

def group(a,b,within):
    n,m=len(a["x"]),len(b["x"])
    sx=np.zeros(9);sy=np.zeros(5);xx=np.zeros((9,9));xy=np.zeros((9,5));pairs=0
    left=np.zeros(n,bool);right=np.zeros(m,bool);nnear=0;nearsum=np.zeros(5)
    gs=[];ys=[];ns=[]
    for start in range(0,n,128):
        stop=min(n,start+128)
        i,j=np.indices((stop-start,m));i=i.ravel()+start;j=j.ravel()
        if within:
            keep=i<j;i,j=i[keep],j[keep]
        if not len(i):continue
        dx=np.abs(a["x"][i]-b["x"][j])
        c=np.linalg.norm(dx,axis=1)/np.sqrt(5)
        g=np.log1p(B.great_circle(a["geo"][i],b["geo"][j])/100)
        near=c<=THRESH
        dy=np.abs(a["y"][i]-b["y"][j])
        y=np.column_stack([np.linalg.norm(dy,axis=1),np.linalg.norm(dy[:,:2],axis=1),dy])
        x=np.column_stack([c,g,~near,g*g,dx])
        sx+=x.sum(0);sy+=y.sum(0);xx+=x.T@x;xy+=x.T@y;pairs+=len(i)
        nnear+=int(near.sum());nearsum+=y[near].sum(0)
        if near.any():left[i[near]]=True;right[j[near]]=True
        gs.append(g);ys.append(y);ns.append(near)
    if not pairs:return None
    xx=xx/pairs-np.outer(sx/pairs,sx/pairs);xy=xy/pairs-np.outer(sx/pairs,sy/pairs)
    qualified=(nnear>=2 if within else nnear>=3 and left.sum()>=2 and right.sum()>=2)
    contrast=qualified and nnear<pairs
    raw=sy/pairs-nearsum/nnear if contrast else np.full(5,np.nan)
    match=nearest_match(np.concatenate(gs),np.concatenate(ys),np.concatenate(ns)) if contrast else None
    return dict(xx=xx,xy=xy,pairs=pairs,near=nnear,qualified=qualified,contrast=contrast,raw=raw,
                match=match[0] if match else np.full(5,np.nan),matched=match[1] if match else 0)

def weighted_groups(M,W,aa,bb,within,mask):
    # Reuse taxon-node multiplicities for every incident dyad; bounded memory.
    M=np.asarray(M)[mask];a=aa[mask];b=bb[mask]
    shape=M.shape[1:];flat=M.reshape(len(M),int(np.prod(shape)))
    out=np.full((len(W),flat.shape[1]),np.nan)
    if not len(M):return out.reshape((len(W),)+shape)
    for k in range(0,len(W),128):
        sub=W[k:k+128]
        w=sub[:,a] if within else sub[:,a]*sub[:,b]
        den=w.sum(1)
        out[k:k+len(sub)]=np.divide(w@flat,den[:,None],out=np.full((len(sub),flat.shape[1]),np.nan),where=den[:,None]>0)
    return out.reshape((len(W),)+shape)

def safe_slopes(A,C):
    ok=np.isfinite(A).all((1,2))&np.isfinite(C).all((1,2))
    v=np.full(C.shape,np.nan)
    if ok.any():v[ok]=B.slopes(A[ok],C[ok])
    return v

def regional_stage(taxa,names,legacy_names,common,deg,seed):
    n=len(taxa);W=counts_boot(n,seed)
    names=np.asarray(names)
    variants={"all_eligible":np.ones(n,bool),"legacy_eligible":np.isin(names,list(legacy_names)),"common_31":np.isin(names,list(common))}
    V=np.stack([B.cov(np.column_stack([t["x"],t["y"]]),np.full(t["cells"],1/t["cells"])) for t in taxa])
    rows=[];signed=[];support=[]
    for within in (True,False):
        level="within_taxon" if within else "cross_sector_taxon_pair"
        groups=[];aa=[];bb=[]
        for i in range(n):
            for j in ([i] if within else range(i+1,n)):
                if not within and taxa[i]["sector"]==taxa[j]["sector"]:continue
                g=group(taxa[i],taxa[j],within)
                if g is not None:groups.append(g);aa.append(i);bb.append(j)
        aa=np.array(aa,int);bb=np.array(bb,int)
        xx=np.stack([g["xx"] for g in groups]);xy=np.stack([g["xy"] for g in groups])
        pair_count=np.array([g["pairs"] for g in groups]);near_count=np.array([g["near"] for g in groups])
        qual=np.array([g["qualified"] for g in groups]);cont=np.array([g["contrast"] for g in groups])
        matchn=np.array([g["matched"] for g in groups])
        def meta(mask,variant,model):
            ids=np.unique(np.r_[aa[mask],bb[mask]])
            return dict(variant=variant,grain=deg,level=level,model=model,taxa=len(ids),groups=int(mask.sum()),
                        cells=sum(taxa[i]["cells"] for i in ids),records=sum(taxa[i]["records"] for i in ids),
                        cell_pairs=int(pair_count[mask].sum()),near_pairs=int(near_count[mask].sum()))
        for variant,keep in variants.items():
            base=keep[aa]&keep[bb]
            support.append(meta(base,variant,"all_pair_support"))
            for model,ix,preds in (("distance",[0,1],("climate_distance","geographic_distance")),
                                    ("binary",[2,1,3],("nonanalogue",)),
                                    ("axes",[4,5,6,7,8,1],B.AXES)):
                A=xx[:,ix][:,:,ix];C=xy[:,ix,:]
                ok=base&(np.trace(A,axis1=1,axis2=2)>1e-12)&(pair_count>=2)
                if model=="binary":ok &= cont
                b=safe_slopes(weighted_groups(A,W,aa,bb,within,ok),weighted_groups(C,W,aa,bb,within,ok))
                m=meta(ok,variant,model)
                for p,pred in enumerate(preds):
                    for j,t in enumerate(ENDS):
                        rows.append(dict(**m,predictor=pred,trait=t,**B.report(b[:,p,j],variant=="all_eligible")))
            for model,key,ok in (("analogue","raw",base&cont),("geographic_match","match",base&(matchn>0))):
                val=weighted_groups(np.stack([g[key] for g in groups]),W,aa,bb,within,ok)
                m=meta(ok,variant,model)
                for j,t in enumerate(ENDS):
                    rows.append(dict(**m,predictor="analogue_contrast",trait=t,**B.report(val[:,j],variant=="all_eligible")))
            if not within:
                ok=base&qual
                ids=np.unique(np.r_[aa[ok],bb[ok]])
                paircov=V[aa]+V[bb]
                M=weighted_groups(paircov,W,aa,bb,False,ok)
                # Equal-taxon comparison is restricted to exactly represented taxa.
                w=norm_rows(W[:,ids]) if len(ids) else np.zeros((len(W),0))
                eq=B.aggregate(V[ids],w) if len(ids) else np.full((len(W),8,8),np.nan)
                for mode,Q in (("pair_weighted",M),("equal_taxon",eq)):
                    b=safe_slopes(Q[:,:5,:5],Q[:,:5,5:])
                    m=meta(ok,variant,mode)
                    for p,axis in enumerate(B.AXES):
                        for j,t in enumerate(B.TRAITS):
                            signed.append(dict(**m,axis=axis,trait=t,**B.report(b[:,p,j],variant=="all_eligible" and mode=="pair_weighted")))
        print("PASS all-cell regional pairs",deg,level,len(groups),flush=True)
    return rows,signed,support

def adjust(df,mask,expected):
    if "holm_p" not in df:df["holm_p"]=np.nan
    assert mask.sum()==expected,(int(mask.sum()),expected)
    df.loc[mask,"holm_p"]=multipletests(df.loc[mask,"p"].fillna(1),method="holm")[1]
    df.loc[df.p.isna(),"holm_p"]=np.nan

def main():
    B.BOOT=BOOT
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    _,mean,sd=B.prepare(d,"photo_equal")
    single,sourcecoverage=trait_cohorts(a.source)
    sourcecoverage.append(dict(cohort="joint",raw_records=313350,eligible_records=len(d),eligible_taxa=d.accepted_key.nunique()))
    A=[];R=[];C=[]
    for name,cohort in (("joint",d),*single.items()):
        if name!="joint":assert len(cohort)>=len(d) and cohort.accepted_key.nunique()>=242
        v,s,c=hierarchy(cohort,name,mean,sd,202612081)
        A+=v;R+=s;C+=c
    c1,_=B.geo_aggregate(d,1,B.EXTRA);c5,_=B.geo_aggregate(d,5,B.EXTRA)
    common=set(c1.accepted_key)&set(c5.accepted_key)
    assert (len(set(c1.accepted_key)),len(set(c5.accepted_key)),len(common))==(63,31,31)
    D=[];S=[];U=[];G=[]
    for deg,legacy in ((1,c1),(5,c5)):
        taxa,names,cells=all_cells(d,deg,legacy)
        G.append(dict(grain=deg,taxa=len(taxa),records=int(cells.n_photos.sum()),cells=len(cells),
                      singleton_cells=int(cells.n_photos.eq(1).sum()),taxa_one_cell=sum(t["cells"]==1 for t in taxa)))
        q,r,u=regional_stage(taxa,names,set(legacy.accepted_key),common,deg,202612082+deg)
        D+=q;S+=r;U+=u
    R=pd.DataFrame(R);D=pd.DataFrame(D);S=pd.DataFrame(S)
    adjust(R,R.cohort.eq("joint")&R.weight.eq("taxon_equal_photo"),180)
    for model,n in (("distance",40),("binary",20),("axes",100),("analogue",20),("geographic_match",20)):
        adjust(D,D.variant.eq("all_eligible")&D.model.eq(model),n)
    adjust(S,S.variant.eq("all_eligible")&S.model.eq("pair_weighted"),30)
    frames={"hierarchy":pd.DataFrame(A),"observation_signed":R,"observation_support":pd.DataFrame(C),
            "source_coverage":pd.DataFrame(sourcecoverage),"regional_distance":D,"regional_signed":S,
            "regional_pair_support":pd.DataFrame(U),"regional_cell_support":pd.DataFrame(G)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(k+".csv"),index=False)
        if k=="hierarchy":f=f[(f.grain=="nested")&(f.trait.isin(["joint3","joint2_angle_chroma"]))]
        elif k=="observation_signed":f=f[((f.axis=="annual_rain")&(f.trait=="angle")|(f.axis=="precipitation_seasonality")&(f.trait=="chroma"))]
        elif k=="regional_distance":f=f[f.trait.isin(["joint3","joint2_angle_chroma"])]
        elif k=="regional_signed":f=f[((f.axis=="annual_rain")&(f.trait=="angle")|(f.axis=="precipitation_seasonality")&(f.trait=="chroma"))]
        print(k.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="full_eligible_PartI",source=prov,joint_taxa=242,joint_records=157822,bootstrap=BOOT,
        no_taxon_minimum=True,individual_trait_maximal_cohorts=True,all_cell_exact_pairs=True,
        pair_inference_conditional_on_sampling=True,main_estimand="all eligible data",
        old_scales_fixed_for_regional=True,common_and_legacy_sensitivity_only=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS all-eligible Part I",flush=True)
if __name__=="__main__":main()
