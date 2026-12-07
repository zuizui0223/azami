"""Frozen final Part I, same 5-axis estimands and section scopes, 19,999 node draws.

No model/endpoint chosen by observed significance. Reuse unchanged full
permutation/configuration/legacy climate-variant outputs from verified run.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5 import part1_section_workflow as old
from analysis.v5.part1_section_integration import resolve,matrices,cov
from analysis.v5.part1_section_reanalysis import node_weights
from analysis.v5.part1_all_community_sensitivity import aggregate,solve,interval

BOOT=19999
SCOPES=("all_reference","mapped","supported","section_weighted")
PRIMARY={"B_binary_joint":4,"C_distance_joint":12,"C_axis_context_joint":40,"R2_all_cells_within_pair":30}
MAP=old.MAP
TRAITS=old.TRAITS
AXES=old.AXES
DRAWS=old.DRAWS
VARIANT="seasonal5"

def ci(v):
    v=np.asarray(v,float);r=v[1:];r=r[np.isfinite(r)]
    if not np.isfinite(v[0]) or len(r)<.9*BOOT:return dict(estimate=float(v[0]),lo=np.nan,hi=np.nan,valid=len(r))
    lo,hi=np.quantile(r,[.025,.975])
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),valid=len(r))

def fit_family(row):
    m,term,ep,lev=row.module,row.term,row.endpoint,row.level
    suffix="joint" if ep=="joint" else "components"
    if m=="geographic_polynomial":
        return ("B_" if term=="binary" else "B_aux_continuous_")+("binary_" if term=="binary" else "")+suffix
    if m=="distance":
        return "C_"+("tight_matching_" if term=="analogue_minus_control_tight" else "distance_")+suffix
    if m=="axis_context":return "C_axis_context_"+suffix
    if m=="signed":return "R2_"+lev.replace(":","_")
    raise ValueError(m)

def adjust(q):
    q=q.copy()
    q["frozen_family"]=q.apply(fit_family,axis=1)
    q["primary"]=q.frozen_family.isin(PRIMARY)
    q["holm_final"]=np.nan;q["family_size"]=0
    q["holm_previous_broad_definition"]=np.nan
    for (s,f),g in q.groupby(["scope","frozen_family"],sort=True):
        if f in PRIMARY:assert len(g)==PRIMARY[f],(s,f,len(g))
        p=g.p
        q.loc[g.index,"family_size"]=len(g)
        q.loc[g.index,"holm_final"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
    for (_,f),g in q.groupby(["scope","family"],sort=True):
        p=g.p
        q.loc[g.index,"holm_previous_broad_definition"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
    assert q[q.primary].groupby("scope").size().eq(sum(PRIMARY.values())).all()
    return q

def sum_outer(z,w):
    return (w@np.einsum("ni,nj->nij",z,z).reshape(len(z),-1)).reshape(len(w),z.shape[1],z.shape[1])

def batch_cov(mu,V,lab,weights,grouped):
    den=weights.sum(1,keepdims=True);assert (den>0).all()
    w=weights/den
    mean=w@mu
    B=sum_outer(mu,w)-np.einsum("ni,nj->nij",mean,mean)
    W=(w@V.reshape(len(mu),-1)).reshape(B.shape)
    result={"total":W+B,"within_taxon":W,"between_taxa":B}
    if grouped:
        C=np.zeros_like(B)
        assert "unmapped" not in lab
        for s in np.unique(lab):
            m=lab==s
            a=w[:,m];total=a.sum(1)
            c=np.divide(a@mu[m],total[:,None],out=np.zeros((len(w),mu.shape[1])),where=total[:,None]>0)
            C+=total[:,None,None]*np.einsum("ni,nj->nij",c,c)
        C-=np.einsum("ni,nj->nij",mean,mean)
        result["between_taxa_within_section"]=B-C
        result["between_sections"]=C
    return result

def a_stage(deg,taxa,lab,scopes):
    data=[np.column_stack([t["x"],t["y"]]) for t in taxa]
    mu=np.stack([x.mean(0) for x in data]);V=np.stack([cov(x,np.full(len(x),1/len(x))) for x in data])
    Wsec=node_weights(lab,BOOT,202612074+deg)
    W0=np.vstack([np.ones(len(lab),int),np.random.default_rng(202612074+deg).multinomial(len(lab),np.full(len(lab),1/len(lab)),size=BOOT)])
    out=[];part=[];slopes=[]
    for s,f in scopes.items():
        keep=f>0;grouped=s!="all_reference";w=(W0 if s=="all_reference" else Wsec)[:,keep]*f[keep][None,:]
        M=batch_cov(mu[keep],V[keep],lab[keep],w,grouped)
        reference=matrices(mu[keep],V[keep],lab[keep] if grouped else None,weights=f[keep])
        for k,mat in M.items():np.testing.assert_allclose(mat[0],reference[k],rtol=1e-10,atol=1e-10)
        total=np.trace(M["total"][:,5:,5:],axis1=1,axis2=2)
        meta=dict(degrees=deg,scope=s,taxa=int(keep.sum()),sections=len(set(lab[keep])-{"unmapped"}))
        def describe(level,C):
            vv=np.diagonal(C,axis1=1,axis2=2)
            met={"trace_share":np.trace(C,axis1=1,axis2=2)/total,"trace":np.trace(C,axis1=1,axis2=2)}
            for i in range(3):met["var_"+TRAITS[i]]=vv[:,i]
            for i,j in ((0,1),(0,2),(1,2)):
                denom=np.sqrt(np.maximum(vv[:,i]*vv[:,j],0))
                met["cov_"+TRAITS[i]+"_"+TRAITS[j]]=C[:,i,j]
                met["r_"+TRAITS[i]+"_"+TRAITS[j]]=np.divide(C[:,i,j],denom,out=np.full(len(C),np.nan),where=denom>1e-10)
            for name,v in met.items():out.append({**meta,"level":level,"metric":name,**ci(v)})
        R={}
        for k,mat in M.items():
            describe(k,mat[:,5:,5:])
            if k not in ("within_taxon","between_taxa","between_taxa_within_section"):continue
            df=int(keep.sum())-5-(meta["sections"] if k=="between_taxa_within_section" else 1)
            if k!="within_taxon" and df<10:continue
            beta=solve(mat,5,3)
            resid=mat[:,5:,5:]-mat[:,:5,5:].transpose(0,2,1)@beta
            resid=(resid+resid.transpose(0,2,1))/2
            R[k]=resid
            describe(k+"_climate_residual",resid)
            for i,ax in enumerate(AXES):
                for j,trait in enumerate(TRAITS):
                    slopes.append({**meta,"level":k,"axis":ax,"trait":trait,**ci(beta[:,i,j])})
        if grouped and all(k in R for k in ("between_taxa","between_taxa_within_section")):
            tr=lambda A:np.trace(A,axis1=1,axis2=2)
            den=tr(M["between_taxa"][:,5:,5:])
            env=1-tr(R["between_taxa"])/den
            sect=1-tr(M["between_taxa_within_section"][:,5:,5:])/den
            joint=1-tr(R["between_taxa_within_section"])/den
            terms={"unique_climate":joint-sect,"unique_section":joint-env,"shared":env+sect-joint,"unexplained":1-joint}
            np.testing.assert_allclose(sum(v[0] for v in terms.values()),1,atol=1e-9)
            for k,v in terms.items():part.append({**meta,"term":k,**ci(v)})
    return out,part,slopes

def signed_stage(deg,taxa,lab,scopes):
    """Exact former 5-axis signed estimands, streamed over draws and batches."""
    n=len(taxa);sect=sorted(set(lab)-{"unmapped"})
    sector=np.array([t["sector"] for t in taxa])
    S=np.array([[float(x==s) for s in sect] for x in lab]);k=len(sect)
    W0=np.vstack([np.ones(n,int),np.random.default_rng(20261112).multinomial(n,np.full(n,1/n),size=BOOT)])
    W1=node_weights(lab,BOOT,202612073+deg)
    samples=("all_cells","analogues");levels=("within_pair","pair_mean","pair_mean_section_FE")
    acc={};valid={};ndraw={};sup={s:[] for s in scopes}
    for s in scopes:
        for sample in samples:
            for lev in levels:
                if s=="all_reference" and lev.endswith("_FE"):continue
                key=(s,sample,lev);p=8+(k if lev.endswith("_FE") else 0)
                acc[key]=np.zeros((BOOT+1,p,p));valid[key]=np.ones(BOOT+1,bool);ndraw[key]=0
    rng=np.random.default_rng(20261109)
    for draw in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x,y=(np.stack([t[v][i] for t,i in zip(taxa,picks)]) for v in ("x","y"))
        pair,meta=h.matched_pairs(x,y,sector,old.THRESH)
        assert meta["status"]=="qualified"
        a,b=pair["i"],pair["j"];g=len(a)
        dx=(x[a,:,None,:]-x[b,None,:,:]).reshape(g,64,5)
        dy=(y[a,:,None,:]-y[b,None,:,:]).reshape(g,64,3)
        Q=np.concatenate([dx,dy],axis=2);D=S[a]-S[b]
        grams={}
        for sample,ww in (("all_cells",np.ones((g,64))),("analogues",pair["mask"].reshape(g,64).astype(float))):
            ww=ww/ww.sum(1,keepdims=True)
            m=(Q*ww[:,:,None]).sum(1);q=Q-m[:,None,:]
            grams[sample,"within_pair"]=np.einsum("nki,nkj,nk->nij",q,q,ww)
            grams[sample,"pair_mean"]=m[:,:,None]*m[:,None,:]
            F=np.column_stack([D,m]);grams[sample,"pair_mean_section_FE"]=F[:,:,None]*F[:,None,:]
        for s,f in scopes.items():
            fac=f[a]*f[b];ok=fac>0
            if not (s=="all_reference" or old.adequate(a,b,ok)):continue
            sup[s].append((len(np.unique(np.r_[a[ok],b[ok]])),int(ok.sum())))
            N=W0 if s=="all_reference" else W1
            for (sample,lev),G in grams.items():
                key=(s,sample,lev)
                if key not in acc:continue
                ndraw[key]+=1
                for start in range(0,BOOT+1,512):
                    end=min(start+512,BOOT+1);w=N[start:end,a]*N[start:end,b]*fac[None,:]
                    valid[key][start:end]&=w.sum(1)>0
                    acc[key][start:end]+=aggregate(G,w)
    rows=[]
    for (s,sample,lev),A in acc.items():
        key=(s,sample,lev);draws=ndraw[key];v=np.full((BOOT+1,5,3),np.nan)
        if draws>=12:
            for start in range(0,BOOT+1,512):
                end=min(start+512,BOOT+1);G=A[start:end]/draws
                if lev.endswith("_FE"):
                    D=G[:,:k,k:]
                    G=G[:,k:,k:]-D.transpose(0,2,1)@np.linalg.pinv(G[:,:k,:k],rcond=1e-10)@D
                    G=(G+G.transpose(0,2,1))/2
                v[start:end]=solve(G,5,3)
            v[~valid[key]]=np.nan
        for j,axis in enumerate(AXES):
            for t,trait in enumerate(TRAITS):
                rr=interval(v[:,j,t],BOOT)
                rows.append(dict(degrees=deg,variant=VARIANT,module="signed",level=sample+":"+lev,scope=s,
                    family="signed_all",term=axis,endpoint=trait,taxa=min((x[0] for x in sup[s]),default=0),
                    groups=min((x[1] for x in sup[s]),default=0),draws=draws,**rr,
                    status="estimated" if np.isfinite(rr["lo"]) else "insufficient_support"))
    return rows

KEY=["degrees","variant","module","level","scope","term","endpoint"]
def check_previous(final,previous):
    ref=pd.concat([pd.read_csv(previous/"distance_all.csv"),pd.read_csv(previous/"signed_all.csv")],ignore_index=True)
    ref=ref[(ref.variant==VARIANT)&ref.scope.isin(SCOPES)]
    assert not ref.duplicated(KEY).any() and not final.duplicated(KEY).any()
    z=final.merge(ref[KEY+["estimate","taxa","groups"]],on=KEY,how="outer",suffixes=("","_previous"),indicator=True)
    assert z._merge.eq("both").all(),z._merge.value_counts().to_dict()
    np.testing.assert_allclose(z.estimate,z.estimate_previous,rtol=1e-8,atol=1e-8,equal_nan=True)
    np.testing.assert_array_equal(z.taxa,z.taxa_previous)
    np.testing.assert_array_equal(z.groups,z.groups_previous)
    print("PASS all frozen point and support gates",len(z),flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","previous","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    d,prov=load_source(a.source,a.receipt,old.EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False);assert len(raw)==313350
    mp0=pd.read_csv(MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    # Reuse the validated distance implementation unchanged except resampling
    # length and the four common scopes. Preserve the old section/pair-level
    # and 3-axis / permutation families in the immutable previous artifact.
    old.BOOT=BOOT
    old.scopes_for=lambda lab,a,b,within,base:dict(base)
    rows=[];ctx=[];diag=[];ac=[];ap=[];asl=[];support=[]
    for deg in (1,5):
        cells,_=geo_aggregate(d,deg,old.EXTRA);z,_=standardise_cells(cells,old.EXTRA)
        z=z.reset_index(drop=True);taxa=h.eligible_taxa(z);keys=[]
        assert (len(taxa),len(z))==({1:(63,7117),5:(31,814)}[deg])
        for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
            assert t["taxon"]==str(key);keys.append(key)
            t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
            t["geo"]=g[["latitude","longitude"]].to_numpy()
        lab=resolve(raw,keys,mp);scope,_=old.design(lab)
        scopes={s:scope[s] for s in SCOPES}
        assert int((lab!="unmapped").sum())==({1:53,5:29}[deg])
        assert int((scopes["supported"]>0).sum())==({1:46,5:22}[deg])
        for s,f in scopes.items():
            keep=f>0
            support.append(dict(degrees=deg,scope=s,taxa=int(keep.sum()),taxon_cells=sum(len(t["x"]) for t,i in zip(taxa,keep) if i),
                sections=len(set(lab[keep])-{"unmapped"})))
        r,p,s=a_stage(deg,taxa,lab,scopes);ac+=r;ap+=p;asl+=s
        print("PASS A partition",deg,flush=True)
        old.distance_stage(deg,taxa,lab,scopes,rows,ctx,diag)
        print("PASS B/C all endpoints",deg,flush=True)
        rows+=signed_stage(deg,taxa,lab,scopes)
        print("PASS R2 all signed specifications",deg,flush=True)
    q=pd.DataFrame(rows)
    check_previous(q,a.previous)
    q=adjust(q)
    primary=q[q.primary].copy()
    assert len(primary)==344
    # Permutation values and KDE/configuration/legacy diagnostic outputs are
    # not recalculated: bootstrap count cannot improve a permutation P value.
    per=pd.read_csv(a.previous/"permutation_all.csv")
    per=per[(per.variant==VARIANT)&per.scope.isin(SCOPES)].copy()
    assert len(per)==64
    per["holm_within_original_family"]=per.holm
    inventory=q.groupby(["scope","frozen_family","primary"]).agg(planned=("status","size"),estimated=("p","count"),
        supported=("holm_final",lambda x:int((x<.05).sum())),supported_broad=("holm_previous_broad_definition",lambda x:int((x<.05).sum()))).reset_index()
    a.out.mkdir(parents=True,exist_ok=True)
    tables={"all_final_coefficients":q,"primary_tests":primary,"final_inventory":inventory,
        "A_covariance":pd.DataFrame(ac),"A_variance_partition":pd.DataFrame(ap),"A_climate_slopes":pd.DataFrame(asl),
        "section_support":pd.DataFrame(support),"conditional_context":pd.DataFrame(ctx),"diagnostics":pd.DataFrame(diag),
        "unchanged_permutation_5axis":per}
    for name,t in tables.items():
        assert not any(c in t for c in ("obs_id","accepted_key","taxon_name","latitude","longitude"))
        t.to_csv(a.out/(name+".csv"),index=False)
        print("OUTPUT",name,len(t),flush=True)
    focus=primary[((primary.frozen_family=="B_binary_joint")|
          ((primary.frozen_family=="C_distance_joint")&(primary.level=="within_taxon"))|
          ((primary.frozen_family=="C_axis_context_joint")&(primary.term=="axis:precipitation_seasonality")&(primary.level=="within_taxon"))|
          ((primary.frozen_family=="R2_all_cells_within_pair")&(((primary.term=="annual_rain")&(primary.endpoint=="angle"))|((primary.term=="precipitation_seasonality")&(primary.endpoint=="chroma")))))]
    # Show ALL supported primary rows too, irrespective of the poster's focus.
    for name,t in (("INVENTORY",inventory),("PRIMARY",primary),("FOCUS",focus),
                   ("SUPPORTED_PRIMARY",primary[primary.holm_final<.05]),
                   ("A_TRACE",tables["A_covariance"][tables["A_covariance"].metric.eq("trace_share")]),
                   ("A_PARTITION",tables["A_variance_partition"]),("COVERAGE",tables["section_support"])):
        print(name+"_BEGIN\n"+t.to_csv(index=False,float_format="%.10g")+name+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="final_frozen_post_result_exploratory",source=prov,
        map_sha256=hashlib.sha256(MAP.read_bytes()).hexdigest(),bootstrap=BOOT,draws=DRAWS,rarefy=8,
        scopes=SCOPES,primary_families=PRIMARY,primary_global="all_reference",secondary_taxonomy="mapped/supported/section_weighted",
        prior_aggregate_run=47819162769,prior_aggregate_artifact=16059484037,
        unchanged_permutations=499,original_previous_broad_correction_recomputed=True,
        exact_points_and_support_replayed=True,
        p_method="centered conditional taxon bootstrap tail approximation, plus-one correction; finite and >=90% valid",
        all_reference_distance_resampling="previous integrated sector stratification",
        all_reference_signed_resampling="original unstratified taxon nodes",
        section_resampling="conditional within observed historical section, unknown sampling stratum only; shared node multiplicities",
        no_new_community_adjustment=True,no_PGLS=True,no_raw_export=True),indent=2)+"\n")
    print("PASS final fixed families and aggregate-only outputs",flush=True)
if __name__=="__main__":main()
