"""All five climate predictors audited on the same authenticated S1 cohort.

Descriptive, phenotype-independent diagnostic (no phenotype model refit).
The primary projection exactly reuses the radiation_diagnostic specification
and native equal-taxon sampling target. Also report record weighting, mapped
sections, within-section centered taxon means, climate correlation/VIF and
geographic blocked prediction. No new variable selection or p-value search.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_grid_free_sections import MAP
from analysis.v5.part1_section_integration import resolve

AXES=tuple(B.AXES)
COLS=B.CLIMATE+B.EXTRA

def position(geo):
    v=F.unit(geo)
    return np.column_stack([v,abs(v[:,2]),v**2,v[:,0]*v[:,1],v[:,0]*v[:,2],v[:,1]*v[:,2]])

def groups(A,g,w):
    g=np.unique(g,return_inverse=True)[1]
    mass=np.bincount(g,weights=w)
    gm=np.column_stack([np.bincount(g,weights=w*A[:,j])/mass for j in range(A.shape[1])])
    return gm,mass,g

def centered(A,w):
    return A-np.average(A,axis=0,weights=w)

def r2(y,x,w):
    a=centered(np.column_stack([y,x]),w);sw=np.sqrt(w)
    yy=a[:,0];xx=a[:,1:]
    beta,_,rank,_=np.linalg.lstsq(xx*sw[:,None],yy*sw,rcond=1e-9)
    den=np.sum(w*yy**2)
    return (float(1-np.sum(w*(yy-xx@beta)**2)/den) if den>1e-12 else np.nan,int(rank))

def diagnose(A,w,meta):
    # A = five standardized climate axes, then exact legacy spherical terms.
    rows=[];pairs=[]
    x=A[:,:5];geo=A[:,5:]
    for i,axis in enumerate(AXES):
        y=x[:,i];c=np.delete(x,i,axis=1)
        rg,rankg=r2(y,geo,w);rc,rankc=r2(y,c,w)
        rb,rankb=r2(y,np.column_stack([geo,c]),w)
        rows.append(dict(**meta,axis=axis,geography_r2=rg,other_climate_r2=rc,joint_r2=rb,
            unique_geography=rb-rc,unique_climate=rb-rg,shared=rg+rc-rb,
            residual=1-rb,climate_vif=1/(1-rc) if rc<1-1e-10 else np.inf,
            geography_rank=rankg,climate_rank=rankc,joint_rank=rankb))
    z=centered(x,w);cov=(z*w[:,None]).T@z/w.sum()
    sd=np.sqrt(np.diag(cov))
    cor=cov/np.outer(sd,sd)
    for i in range(5):
        for j in range(i+1,5):
            pairs.append(dict(**meta,axis1=AXES[i],axis2=AXES[j],correlation=float(cor[i,j])))
    return rows,pairs

def audit(x,geo,g,sections):
    g=np.asarray(g,int);sections=np.asarray(sections,str);assert len(sections)==g.max()+1
    A=np.column_stack([x,position(geo)])
    n=np.bincount(g)
    rows=[];var=[];corr=[]
    for mode in ("equal_taxon","record","equal_section"):
        for scope in ("all","mapped"):
            if mode=="equal_section" and scope=="all":continue
            ok=np.ones(len(g),bool) if scope=="all" else sections[g]!="unmapped"
            a=A[ok];gg=g[ok];lab=sections[gg]
            w=1/n[gg] if mode!="record" else np.ones(len(a))
            if mode=="equal_section":
                names,scnt=np.unique(sections[sections!="unmapped"],return_counts=True)
                w=w/scnt[np.searchsorted(names,lab)]
            w/=w.sum()
            gm,mass,iv=groups(a,gg,w)
            tax=np.unique(gg);nt=len(tax)
            sl=sections[tax]
            within=a-gm[iv]
            total=centered(a,w)
            tot=np.sum(w[:,None]*total[:,:5]**2,axis=0)
            win=np.sum(w[:,None]*within[:,:5]**2,axis=0)
            bt=np.sum(mass[:,None]*centered(gm,mass)[:,:5]**2,axis=0)
            np.testing.assert_allclose(win+bt,tot,atol=1e-10)
            components={"within_taxon":win,"among_taxa":bt,"total":tot}
            levels=[("within_group",within,w),("among_groups",gm,mass),("total",a,w)]
            if scope=="mapped":
                sm,sw,sid=groups(gm,sl,mass)
                secwithin=gm-sm[sid]
                bs=np.sum(sw[:,None]*centered(sm,sw)[:,:5]**2,axis=0)
                ws=np.sum(mass[:,None]*secwithin[:,:5]**2,axis=0)
                np.testing.assert_allclose(ws+bs,bt,atol=1e-10)
                components.update(among_taxa_within_section=ws,among_sections=bs)
                levels.append(("among_taxa_within_section",secwithin,mass))
                # Only ten section means: descriptive variance, not a multivariate R2
                # regression on 13 covariates with insufficient degrees of freedom.
            info=dict(weight=mode,scope=scope,taxa=nt,records=len(a),sections=len(set(sl)-{"unmapped"}))
            for k,v in components.items():
                for j,axis in enumerate(AXES):
                    var.append(dict(**info,axis=axis,component=k,variance=float(v[j]),fraction=float(v[j]/tot[j])))
            for level,b,ww in levels:
                m=dict(**info,level=level)
                p,q=diagnose(b,ww,m);rows.extend(p);corr.extend(q)
    return pd.DataFrame(rows),pd.DataFrame(var),pd.DataFrame(corr)

def blocked(x,geo,g):
    """Global geographic/other-climate predictors held out by 20-degree block.
    Uses fixed native scales; scores compared to the training-weighted mean.
    This does not fit a response spatial field or species-specific regressions.
    """
    f=F.folds(geo);z=position(geo);n=np.bincount(g);rows=[]
    for mode,w in (("record",np.ones(len(g))),("equal_taxon",1/n[g])):
        for i,axis in enumerate(AXES):
            c=np.delete(x,i,axis=1)
            for name,a in (("geography",z),("other_climate",c),("both",np.column_stack([z,c]))):
                a=np.column_stack([np.ones(len(a)),a])
                loss=base=0.
                for k in range(F.NFOLD):
                    tr=f!=k;te=~tr;sw=np.sqrt(w[tr]);y=x[:,i]
                    b=np.linalg.lstsq(a[tr]*sw[:,None],y[tr]*sw,rcond=1e-9)[0]
                    s=float(np.sum(w[te]*(y[te]-a[te]@b)**2))
                    b0=float(np.sum(w[te]*(y[te]-np.average(y[tr],weights=w[tr]))**2))
                    rows.append(dict(weight=mode,axis=axis,model=name,fold=k,r2=1-s/b0 if b0>0 else np.nan))
                    loss+=s;base+=b0
                rows.append(dict(weight=mode,axis=axis,model=name,fold="pooled",r2=1-loss/base if base>0 else np.nan))
    return pd.DataFrame(rows)

def self_test():
    rng=np.random.default_rng(13)
    g=np.repeat(np.arange(24),12)
    geo=rng.uniform([-65,-170],[65,170],(len(g),2))
    x=rng.normal(size=(len(g),5))
    x[:,2]+=2*F.unit(geo)[:,2]
    lab=np.array(["a"]*8+["b"]*8+["unmapped"]*8)
    d,v,c=audit(x,geo,g,lab)
    for i in range(5):
        old,frac=J.radiation_diagnostic(x,geo,g,i)
        q=d[(d.weight=="equal_taxon")&(d.scope=="all")&(d.axis==AXES[i])]
        for row in old:
            z=q[q.level==row["level"]].iloc[0]
            for key in ("geography_r2","other_climate_r2","joint_r2","shared"):
                np.testing.assert_allclose(row[key],z[key],atol=1e-10)
        z=v[(v.weight=="equal_taxon")&(v.scope=="all")&(v.axis==AXES[i])&(v.component=="within_taxon")]
        np.testing.assert_allclose(z.fraction.iloc[0],frac,atol=1e-10)
    a=blocked(x,geo,g)
    assert len(a)==120 and np.isfinite(a.r2).all()
    print("PASS legacy projection equivalence for all five axes, variance identities, geographic holdout")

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
    _,mean,sd=B.prepare(d,"photo_equal")
    x=(d[list(COLS)].to_numpy(float)-mean[:5])/sd[:5]
    geo=d[["latitude","longitude"]].to_numpy(float)
    rr,v,co=audit(x,geo,g,sections);cv=blocked(x,geo,g)
    # Independent numerical crosscheck of previously archived radiation values.
    z=rr[(rr.weight=="equal_taxon")&(rr.scope=="all")&(rr.axis=="radiation")].set_index("level")
    np.testing.assert_allclose(z.loc[["within_group","among_groups","total"],"geography_r2"],[.293297,.853222,.800111],atol=2e-6)
    fr=v[(v.weight=="equal_taxon")&(v.scope=="all")&(v.axis=="radiation")&(v.component=="within_taxon")].fraction.iloc[0]
    np.testing.assert_allclose(fr,.09272587457674682,atol=1e-10)
    a.out.mkdir(parents=True,exist_ok=True)
    for name,frame in (("all_axes_projection",rr),("all_axes_variance",v),("all_axes_correlations",co),("geographic_block_prediction",cv)):
        frame.to_csv(a.out/(name+".csv"),index=False)
    print("PRIMARY_ALL_AXES\n"+rr[(rr.weight=="equal_taxon")&(rr.scope=="all")].to_string(index=False),flush=True)
    print("PRIMARY_VARIANCE\n"+v[(v.weight=="equal_taxon")&(v.scope=="all")].to_string(index=False),flush=True)
    print("MAPPED_SECTION_CENTERED\n"+rr[(rr.weight=="equal_taxon")&(rr.scope=="mapped")&(rr.level=="among_taxa_within_section")].to_string(index=False),flush=True)
    print("MAPPED_VARIANCE\n"+v[(v.weight=="equal_taxon")&(v.scope=="mapped")].to_string(index=False),flush=True)
    print("HELDOUT\n"+cv[cv.fold=="pooled"].to_string(index=False),flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=prov,axes=AXES,
        records=len(d),taxa=len(keys),mapped_taxa=int((sections!="unmapped").sum()),
        legacy_radiation_reproduced=True,aggregate_only=True,phenotype_model_refits=0,
        descriptive_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
