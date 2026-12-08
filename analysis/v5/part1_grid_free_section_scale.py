"""Grid-free smooth distance profiles conditional on historical taxonomic sections."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5 import part1_grid_free_continuous_scale as C
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_reanalysis import node_weights

def profile(taxa,traits,lab,cohort,seed):
    q=[];labels=[]
    for i,t in enumerate(taxa):
        r=C.integrate(t,seed+3*i)
        if r is not None:q.append(r);labels.append(lab[i])
        if (i+1)%50==0:print("PASS mapped anchors",cohort,i+1,flush=True)
    lab=np.asarray(labels);n=len(lab);k=len(traits)
    if not n:return [],[],[],[],[]
    H=np.stack([r["half"] for r in q]);X=np.stack([r["exact"] for r in q]);M=H.mean(1)
    W=node_weights(lab,G.BOOT,seed+900000).astype(float)
    scopes=S.factors(lab)
    scopes.update({"section:"+s:(lab==s).astype(float) for s in np.unique(lab)})
    _,_,_,y0=C.unpack(X,k)
    T=G.maps(traits)[1][5:5+k,:];base=y0@T;good=base>1e-12
    ends=G.endpoints(traits)
    labs=[("whole_range_exact",0.)]+[("smooth_near",h) for h in C.BANDWIDTH]+[("complement",h) for h in C.BANDWIDTH]
    slope=[];dist=[];sup=[];delta=[];check=[]
    for scope,f in scopes.items():
        ix=f>0
        if not ix.any():continue
        point=scope.startswith("section:")
        w=G.normalize(W[:1] * f[None,:]) if point else G.normalize(W*f[None,:])
        fits={};halves={}
        meta=dict(cohort=cohort,scope=scope,taxa=int(ix.sum()),sections=len(np.unique(lab[ix])),
            records=sum(r["n"] for r,a in zip(q,ix) if a))
        def rep(v):return S.info_report(v,point=point)
        for j,(kernel,h) in enumerate(labs):
            a=X if j==0 else M[:,j];a1=X if j==0 else H[:,0,j];a2=X if j==0 else H[:,1,j]
            mass,A,XY,Y=C.unpack(w@a,k)
            b=G.fit(A,XY);fits[j]=b
            def halfcoef(x):
                m,aa,xy,yy=C.unpack(w[:1]@x,k)
                return G.fit(aa,xy)[0]
            b1,b2=halfcoef(a1),halfcoef(a2);halves[j]=(b1,b2)
            v=w[0]*a[:,0]
            eff=v.sum()**2/(v@v) if v@v>0 else 0.
            sup.append(dict(**meta,kernel=kernel,bandwidth_km=h,effective_taxa=eff,
                            taxa_positive_kernel_mass=int((ix&(a[:,0]>0)).sum()),**rep(mass)))
            for i,axis in enumerate(B.AXES):
                for t,tr in enumerate(traits):
                    slope.append(dict(**meta,kernel=kernel,bandwidth_km=h,axis=axis,trait=tr,
                        half1=b1[i,t],half2=b2[i,t],**rep(b[:,i,t])))
            dy=Y@T
            _,_,_,yy=C.unpack(a,k);yy=yy@T
            for t,tr in enumerate(ends):
                value=np.divide(dy[:,t],mass,out=np.full(len(w),np.nan),where=mass>1e-14)
                dist.append(dict(**meta,kernel=kernel,bandwidth_km=h,trait=tr,metric="squared_distance",**rep(value)))
                den=w@(a[:,0]*good[:,t])
                num=w@np.divide(yy[:,t],base[:,t],out=np.zeros(n),where=good[:,t])
                dist.append(dict(**meta,kernel=kernel,bandwidth_km=h,trait=tr,metric="ratio_to_taxon_whole_range",
                    **rep(np.divide(num,den,out=np.full(len(w),np.nan),where=den>1e-14))))
        for j,h in enumerate(C.BANDWIDTH,start=1):
            far=j+len(C.BANDWIDTH)
            d=fits[far]-fits[j]
            for i,axis in enumerate(B.AXES):
                for t,tr in enumerate(traits):
                    delta.append(dict(**meta,bandwidth_km=h,axis=axis,trait=tr,comparison="complement_minus_smooth_near",
                        half1=halves[far][0][i,t]-halves[j][0][i,t],
                        half2=halves[far][1][i,t]-halves[j][1][i,t],**rep(d[:,i,t])))
        truth=w[0]@X
        for label,a in (("half1",H[:,0,0]),("half2",H[:,1,0]),("combined",M[:,0])):
            estimate=w[0]@a
            check.append(dict(**meta,replicate=label,reference_mass=estimate[0],
                relative_moment_error=np.linalg.norm(estimate[1:]-truth[1:])/max(np.linalg.norm(truth[1:]),1e-12)))
    return slope,dist,sup,delta,check

def main():
    p=argparse.ArgumentParser()
    for name in ("source","receipt","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False);assert len(raw)==313350
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    single,_=trait_cohorts(a.source)
    assert [(len(single[t]),single[t].accepted_key.nunique()) for t in G.TRAITS]==[(170066,244),(186439,244),(176048,243)]
    A=[];D=[];U=[];Q=[];E=[];coverage=[]
    for i,(name,df) in enumerate((("joint",d),*single.items())):
        taxa,traits,lab,all_lab,all_data=S.mapped_data(df,name,mean,sd,raw,mp)
        for section in np.unique(all_lab):
            ix=all_lab==section
            coverage.append(dict(cohort=name,section=section,taxa=int(ix.sum()),
                records=sum(t["n"] for t,b in zip(all_data,ix) if b),
                pair_taxa=sum(t["n"]>=2 for t,b in zip(all_data,ix) if b)))
        s,v,u,q,e=profile(taxa,traits,lab,name,20261208+100000*i)
        A+=s;D+=v;U+=u;Q+=q;E+=e
        print("PASS section continuous profile",name,len(taxa),len(df),flush=True)
    frames={"coverage":pd.DataFrame(coverage),"signed":pd.DataFrame(A),"distance":pd.DataFrame(D),"kernel_support":pd.DataFrame(U),
            "paired_scale_contrast":pd.DataFrame(Q),"integration_check":pd.DataFrame(E)}
    a.out.mkdir(parents=True,exist_ok=True)
    for name,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(name+".csv"),index=False)
        if name in ("signed","paired_scale_contrast"):
            f=f[f.cohort.eq("joint")&(((f.axis=="annual_rain")&(f.trait=="angle"))|
                (f.axis.isin(["annual_rain","radiation","precipitation_seasonality"])&(f.trait=="chroma")))]
        elif name=="distance":f=f[f.cohort.eq("joint")&f.trait.eq("joint3")&~f.scope.str.startswith("section:")]
        elif name in ("kernel_support","integration_check"):f=f[f.cohort.eq("joint")&~f.scope.str.startswith("section:")]
        print(name.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    receipt=dict(status="grid_free_section_C",source=prov,map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),
        no_geographic_cells=True,no_minimum_taxon_size=True,bandwidths_km=C.BANDWIDTH.tolist(),
        every_mapped_record_anchor=True,bootstrap=G.BOOT,conditional_on_historical_sections=True,
        section_equal_weights_normalized_over_pair_supported_taxa=True,section_specific_point_only=True,
        descriptive_only=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS grid-free section continuous scale",flush=True)
if __name__=="__main__":main()
