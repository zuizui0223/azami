"""Part I: fixed thermal/hydrological four-axis primary; five-axis sensitivity.
Historical section/taxon hierarchy, two-scale spherical random-field prior,
explicit conditional trait dependence and spatial residual diagnostics.
No geographical cell aggregation or new significance search.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J
from analysis.v5.part1_section_integration import resolve
from analysis.v5.part1_grid_free_sections import MAP
from analysis.v5 import probability_distribution_pilot as P
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_all_eligible as A
from analysis.v5 import part1_bidirectional_distance as D
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

SEED=20261208
BOOT=999
MAX_POINTS=64
MAX_PAIR=256
CLIM=B.CLIMATE+B.EXTRA
TRAITS=B.TRAITS
ENDS=("joint",*TRAITS)
METRICS=("space_only_tv","climate_space_tv","space_only_expected_mismatch","heldout_observed_mismatch","space_independent_tv","space_joint_minus_independent_tv")

def interval(v):
    v=np.asarray(v,float);q=v[1:][np.isfinite(v[1:])]
    if not np.isfinite(v[0]) or len(q)<.9*BOOT:return dict(estimate=float(v[0]),lo=np.nan,hi=np.nan,valid=len(q))
    lo,hi=np.quantile(q,[.025,.975])
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),valid=len(q))

def aggregate(y,w,blocks,seed=SEED):
    y=np.asarray(y,float);w=np.asarray(w,float)
    if y.ndim==1:y=y[:,None]
    ids,g=np.unique(blocks,return_inverse=True)
    mass=np.bincount(g,weights=w)
    a=np.column_stack([np.bincount(g,weights=w*y[:,j]) for j in range(y.shape[1])])
    rng=np.random.default_rng(seed)
    W=np.vstack([np.ones(len(ids)),rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)])
    return (W@a)/(W@mass)[:,None]

def sample_points(g,geo,f):
    rng=np.random.default_rng(SEED)
    samples=[]
    for k in range(g.max()+1):
        ii=np.flatnonzero(g==k)
        perm=rng.permutation(ii)
        _,u=np.unique(geo[perm],axis=0,return_index=True)
        ix=perm[u]
        if len(ix)>MAX_POINTS:ix=rng.choice(ix,MAX_POINTS,replace=False)
        samples.append(np.sort(ix))
    return samples

def pair_indices(ia,ib,f,within,rng):
    if within:
        u,v=np.triu_indices(len(ia),1)
    else:u,v=np.indices((len(ia),len(ib))).reshape(2,-1)
    i,j=ia[u],ib[v]
    ok=f[i]==f[j] # both observations excluded from this fold's fit
    i,j=i[ok],j[ok]
    if len(i)>MAX_PAIR:
        s=rng.choice(len(i),MAX_PAIR,replace=False);i,j=i[s],j[s]
    return i,j

def pair_values(i,j,x,geo,y,m,p0,p1,m0,m1,q0):
    dx=abs(x[i]-x[j])
    geo_d=np.log1p(D.great_circle(geo[i],geo[j])/100)
    d=np.column_stack([np.linalg.norm(dx,axis=1)/np.sqrt(x.shape[1]),geo_d])
    ax=np.column_stack([dx,geo_d])
    tv=lambda p,pm:np.column_stack([.5*abs(p[i]-p[j]).sum(1),.5*abs(pm[i]-pm[j]).sum(2)])
    mm=lambda p,pm:np.column_stack([1-(p[i]*p[j]).sum(1),1-(pm[i]*pm[j]).sum(2)])
    obs=np.column_stack([y[i]!=y[j],m[i]!=m[j]]).astype(float)
    j0=tv(p0,m0);i0=tv(q0,m0)
    Y=np.stack([j0,tv(p1,m1),mm(p0,m0),obs,i0,j0-i0],axis=1)
    return d,ax,Y

def moments(d,ax,Y):
    z=d-d.mean(0);a=ax-ax.mean(0);v=Y-Y.mean(0)
    near=d[:,0]<=D.ANALOGUE_RMS
    m=A.nearest_match(d[:,1],Y.reshape(len(Y),-1),near,D.GEO_TOL)
    return dict(xx=z.T@z/len(d),ax=a.T@a/len(d),xy=np.einsum("ni,njk->ijk",z,v)/len(d),
        axy=np.einsum("ni,njk->ijk",a,v)/len(d),yy=Y.mean(0),
        pairs=len(d),near=int(near.sum()),matched=0 if m is None else m[1],
        contrast=np.full((len(METRICS),len(ENDS)),np.nan) if m is None else m[0].reshape(len(METRICS),len(ENDS)))

def R1(x,geo,g,y,m,p0,p1,f,axes_names,sections):
    samples=sample_points(g,geo,f);m0=F.marginal(p0);m1=F.marginal(p1);q0=J.independence(p0)
    sec=np.array([np.bincount(geographic_sector(geo[g==k,1]),minlength=3).argmax() for k in range(len(samples))])
    rng=np.random.default_rng(SEED+1)
    rows=[];axes=[];support=[]
    for within in (True,False):
        level="within_taxon" if within else "cross_sector_taxon_pair"
        G=[];aa=[];bb=[]
        for a,ia in enumerate(samples):
            for b in ([a] if within else range(a+1,len(samples))):
                if not within and sec[a]==sec[b]:continue
                i,j=pair_indices(ia,samples[b],f,within,rng)
                if len(i)<8:continue
                d,ax,Y=pair_values(i,j,x,geo,y,m,p0,p1,m0,m1,q0)
                G.append(moments(d,ax,Y));aa.append(a);bb.append(b)
        a,b=np.asarray(aa,int),np.asarray(bb,int)
        mask=np.ones(len(a),bool)
        gate=len(a)>0 and D.support(a,b,mask)
        match=np.array([v["matched"]>0 for v in G],bool)
        mgate=len(a)>0 and D.support(a,b,match)
        support.append(dict(level=level,taxa=len(np.unique(np.r_[a,b])),groups=len(a),pairs=sum(v["pairs"] for v in G),
             analogue_pairs=sum(v["near"] for v in G),matched_pairs=sum(v["matched"] for v in G),
             regression_gate=gate,match_gate=mgate))
        if not len(a):continue
        # Section-level resampling plus taxon nodes within sectors. Known
        # sections share a multiplier even across geographical sectors.
        rngw=np.random.default_rng(SEED+2)
        W=D.taxon_weights(sec,BOOT,rngw)
        cl=J.section_clusters(np.arange(len(sections)),sections);nc=cl.max()+1
        sw=np.vstack([np.ones(nc,int),rngw.multinomial(nc,np.full(nc,1/nc),size=BOOT)])
        W=W*sw[:,cl]
        def agg(k,select=mask):
            return A.weighted_groups(np.stack([v[k] for v in G]),W,a,b,within,select)
        mean=agg("yy")
        X=agg("xx");AX=agg("ax");C=agg("xy");AC=agg("axy")
        co=agg("contrast",match) if mgate else np.full((BOOT+1,len(METRICS),len(ENDS)),np.nan)
        for j,metric in enumerate(METRICS):
            c=A.safe_slopes(X,C[:,:,j,:]) if gate else np.full((BOOT+1,2,len(ENDS)),np.nan)
            ac=A.safe_slopes(AX,AC[:,:,j,:]) if gate else np.full((BOOT+1,len(axes_names)+1,len(ENDS)),np.nan)
            for k,ep in enumerate(ENDS):
                for h,term in enumerate(("climate_distance","geographic_distance","analogue_minus_control","mean_distance")):
                    v=c[:,h,k] if h<2 else co[:,j,k] if h==2 else mean[:,j,k]
                    rows.append(dict(level=level,metric=metric,endpoint=ep,term=term,**interval(v)))
                for h,axis in enumerate((*axes_names,"geographic_distance")):
                    axes.append(dict(level=level,metric=metric,endpoint=ep,axis=axis,**interval(ac[:,h,k])))
    return pd.DataFrame(rows),pd.DataFrame(axes),pd.DataFrame(support)

def summarize(geo,g,y,preds,deriv,fold,sections):
    blocks=F.block(geo);cl=J.section_clusters(g,sections)
    val=J.dependence_validation(preds,y);rows=[];slope=[];cov=[];local=[]
    for wm,w in J.weights(g).items():
        for model,p in preds.items():
            for metric,v in val[model].items():
                if metric in ("rake_ok","rake_error"):continue
                keep=np.isfinite(v)
                a=J.joint_draw(v[keep],w[keep],blocks[keep],cl[keep])[:,0]
                fs=[np.average(v[keep&(fold==k)],weights=w[keep&(fold==k)]) for k in range(F.NFOLD) if (keep&(fold==k)).any()]
                rows.append(dict(weight=wm,model=model,metric=metric,n=int(keep.sum()),fold_min=min(fs),fold_max=max(fs),**J.interval(a)))
            if model!="space_only":
                for metric,v in (("space_minus_joint_logloss",val["space_only"]["joint_loss"]-val[model]["joint_loss"]),):
                    a=J.joint_draw(v,w,blocks,cl)[:,0]
                    fs=[np.average(v[fold==k],weights=w[fold==k]) for k in range(F.NFOLD)]
                    rows.append(dict(weight=wm,model=model,metric=metric,n=len(v),fold_min=min(fs),fold_max=max(fs),**J.interval(a)))
            z=J.stats(p)
            a=J.joint_draw(z,w,blocks,cl)
            for j,name in enumerate(J.NAMES):
                local.append(dict(weight=wm,model=model,endpoint=name,**J.interval(a[:,j])))
            for scope,z,components in (
                ("all",J.cov_partition(p,g,w),("within_site","within_taxon_spatial","among_taxa","total")),
                ("mapped",J.section_partition(p,g,w,sections),("within_site","within_taxon_spatial","among_taxa_within_section","among_sections","total"))):
                if z is None:continue
                for k,comp in enumerate(components):
                    for j,pair in enumerate(J.PAIR_NAMES):
                        cov.append(dict(weight=wm,model=model,scope=scope,component=comp,pair=pair,covariance=float(z[k,j])))
        for model,d in deriv.items():
            ii=[i for i in range(5) if model=="five_axis" or i!=RAD]
            for lev in range(2):
                for i in ii:
                    a=J.joint_draw(d[:,lev,i],w,blocks,cl)
                    for j,name in enumerate(J.NAMES):
                        v=d[:,lev,i,j]
                        fs=[np.average(v[fold==k],weights=w[fold==k]) for k in range(F.NFOLD)]
                        slope.append(dict(weight=wm,model=model,level=("within_taxon","among_taxa_conditioned_on_section")[lev],
                            axis=B.AXES[i],endpoint=name,fold_min=min(fs),fold_max=max(fs),**J.interval(a[:,j])))
    return [pd.DataFrame(a) for a in (rows,slope,cov,local)]

RAD=list(B.AXES).index("radiation")
def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    g,keys=pd.factorize(d.accepted_key,sort=True)
    sections=resolve(raw,list(keys),mp)
    assert len(sections)==242
    _,mean,sd=B.prepare(d,"photo_equal")
    geo=d[["latitude","longitude"]].to_numpy(float);x=(d[list(CLIM)].to_numpy(float)-mean[:5])/sd[:5]
    v=d[list(B.PHENOTYPE)].to_numpy(float)
    cut=P.cuts(v,[.2,.8],1/np.bincount(g)[g]);y,m,k=P.codes(v,cut);assert k==3
    coverage=dict(taxa=len(keys),mapped_taxa=int((sections!="unmapped").sum()),mapped_records=int((sections[g]!="unmapped").sum()),sections=len(set(sections)-{"unmapped"}))
    print("section coverage",coverage,flush=True)
    rdiag,frac=J.radiation_diagnostic(x,geo,g,RAD)
    print("radiation overlap",rdiag,"within_taxon_fraction",frac,flush=True)
    preds,deriv,fold,diag=J.fit_models(geo,g,x,y,RAD,sections=sections)
    a.out.mkdir(parents=True,exist_ok=True)
    frames={"fit_diagnostics":pd.DataFrame(diag),"radiation_confounding":pd.DataFrame(rdiag)}
    for model,ix in (("four_axis",[i for i in range(5) if i!=RAD]),("five_axis",list(range(5)))):
        names=[B.AXES[i] for i in ix]
        r1,ax,sup=R1(x[:,ix],geo,g,y,m,preds["space_only"],preds[model],fold,names,sections)
        frames[model+"_R1_distances"]=r1;frames[model+"_R1_axes"]=ax;frames[model+"_R1_support"]=sup
    val,slope,cov,local=summarize(geo,g,y,preds,deriv,fold,sections)
    frames.update(heldout_validation=val,R2_joint_slopes=slope,covariance_partition=cov,conditional_dependence=local,
        residual_spatial=pd.DataFrame(J.residual_spatial(geo,g,y,preds,fold)))
    for name,df in frames.items():
        assert not set(df)&{"obs_id","accepted_key","latitude","longitude","taxon_name"}
        df.to_csv(a.out/(name+".csv"),index=False)
        if name in ("heldout_validation","covariance_partition","residual_spatial","radiation_confounding"):print(name+"\n"+df.to_string(index=False),flush=True)
        elif name=="R2_joint_slopes":print(name+"\n"+df[(df.weight=="equal_group")].to_string(index=False),flush=True)
        elif name=="four_axis_R1_distances":print(name+"\n"+df[df.endpoint.eq("joint")].to_string(index=False),flush=True)
    rec=dict(status="COMPLETE",source=prov,records=len(d),**coverage,primary_axes=[v for v in B.AXES if v!="radiation"],
        sensitivity_axes=list(B.AXES),radiation_within_taxon_fraction=frac,section_map="historical 174-name scheme-prefixed map; no unknown section",
        spatial_model="shared and taxon-specific two-scale spherical Wendland coefficient priors, ridge MAP",broad_km=F.SUPPORT_KM,fine_km=J.FINE_SUPPORT_KM,
        all_fits_certified=all(z["converged"] for z in diag),conditional_intervals="geography/section-cluster evaluation resampling; no refit uncertainty",
        fixed_cutpoints=cut.tolist(),no_causal_claims=True,no_detection_correction=True,aggregate_only=True)
    # coverage already contains taxa, not records.
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:
        J.self_test()
    else:main()
