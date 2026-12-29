"""Pinned R1 dyadic estimator; baseline and same-ID old/new contrast."""
import io,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from axis_join import pair,read_axis
from analysis.v5 import r1_measurement_support_validation as F
A,D,R=F.A,F.D,F.R

def fit(d,raw,reference,comparison,out=None):
    taxa,mu,sd=D.B.prepare(d,"photo_equal")
    z=[(q["z"]-mu)/sd for q in taxa]
    n=np.array([len(v) for v in z])
    keys=list(d.groupby("accepted_key",sort=True).groups)
    k=len(keys)
    lab=D.resolve(raw,keys,reference)
    blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(lab)])
    clim=[v[:,:5] for v in z]
    i,j=np.triu_indices(k,1)
    C,_,_=D.normalized(sum(D.climate_gram(clim,seed) for seed in D.SEEDS[:2])/2)
    G,rms=A.spatial_kernel(taxa)
    K=[np.eye(k),A.norm_kernel(G)]
    section=A.section_kernel(lab)
    if section is not None:K.append(section)
    X,names,_=A.design(n,i,j,C[i,j],rms[i,j],lab)
    Kde=[D.hdr(v[:,5:],.25) for v in z]
    yy=np.array([D.trait_pair(Kde[u],Kde[v])[F.METRICS.index("trait_density_overlap")] for u,v in zip(i,j)])
    cs,ys=float(C[i,j].std()),float(yy.std())
    assert cs>0 and ys>0
    X[:,-1]=(C[i,j]-C[i,j].mean())/cs
    y=(yy-yy.mean())/ys
    o=A.fit(A.compress(X,y,i,j,k),K)
    point=float(o["beta"][-1])
    row=dict(comparison=comparison,taxa=k,records=len(d),pairs=len(i),
             pp_per_point9=90*point*ys/cs,gate=bool(o["gate"]), beta=point, mean_overlap=float(yy.mean()), smaller_hdr_containment=float(np.mean([D.trait_pair(Kde[u],Kde[v])[0] for u,v in zip(i,j)])))
    if comparison=="historical_full":
        print("R1_HISTORICAL_GATE",json.dumps(row),flush=True)
        np.testing.assert_allclose(row["pp_per_point9"],90*0.051758321652732905,atol=.002,rtol=0)
        assert o["gate"], "R1_ARCHIVED_COVARIANCE_NOT_ADMISSIBLE"
    if o["gate"] and comparison!="historical_full":
        vals=R.full_deletion(X,y,i,j,k,names,blocks,K,o)
        row.update(deletion_fits=len(vals),valid_deletion_fits=int(vals.valid.sum()))
        if vals.valid.all() and len(vals)>=A.MIN_BLOCKS:
            lo,hi,_=R.ci(point,vals.beta)
            row.update(lo_pp=90*lo*ys/cs,hi_pp=90*hi*ys/cs,beta_lo=float(lo),beta_hi=float(hi))
    if comparison=="axis_only_matched":
        assert row["gate"] and row["valid_deletion_fits"]==row["deletion_fits"]
        np.testing.assert_allclose([row["pp_per_point9"],row["lo_pp"],row["hi_pp"]],[4.7618079446532,2.772904659750452,6.750711229555948],atol=.003,rtol=0)
        clim=C[i,j]; bb=np.minimum((clim*10).astype(int),9)
        bins=pd.DataFrame([dict(bin=k+1,n=int((bb==k).sum()),climate=float(clim[bb==k].mean()),overlap=float(yy[bb==k].mean())) for k in range(10) if (bb==k).any()])
        assert bins.n.sum()==len(i)
        bins.to_csv(out/"r1_bins.csv",index=False)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import LogNorm
        plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42})
        fig,ax=plt.subplots(figsize=(168/25.4,3.15))
        fig.subplots_adjust(left=.145,right=.87,bottom=.195,top=.84)
        hb=ax.hexbin(clim,yy*100,gridsize=48,extent=(0,1,0,100),mincnt=1,cmap="Greys",norm=LogNorm(vmin=1))
        cb=fig.colorbar(hb,ax=ax,pad=.03);cb.set_label("Pairs per hexagon",fontsize=8.5)
        ax.plot(bins.climate,bins.overlap*100,"o-",color="#284957",ms=4,lw=1.6,label="Observed bin means")
        ax.set(xlim=(0,1),ylim=(0,100),xlabel="Climatic affinity",ylabel="Floral density overlap (%)")
        ax.spines[["top","right"]].set_visible(False);ax.legend(loc="upper left",frameon=False,fontsize=8)
        fig.text(.145,.93,f"{len(i):,} taxon pairs",weight="bold",fontsize=10)
        fig.text(.87,.93,f"Adjusted 0–0.9: +{row['pp_per_point9']:.1f} pp [{row['lo_pp']:.1f}, {row['hi_pp']:.1f}]",ha="right",weight="bold",fontsize=9,color="#284957")
        fig.savefig(out/"Fig2.pdf");fig.savefig(out/"Fig2.png",dpi=450);plt.close(fig)
    print("R1_AXIS",json.dumps(row),flush=True)
    return row

def main():
    root=Path("work/bio18_geo/private")
    source=root/"decoded/observations.csv.gz"; receipt=source.parent/"measurement_receipt.json"
    d,_=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,dtype={"obs_id":str},usecols=["obs_id","accepted_key","taxon_name"],low_memory=False)
    old,new,coverage=pair(d,raw.loc[d.index,"obs_id"],read_axis(root/"axis"))
    print("R1_MATCH",json.dumps(coverage),flush=True)
    table=pd.read_csv(D.S.MAP)
    assert len(table)==174 and table.species.is_unique
    mapping=dict(zip(table.species,table.scheme+":"+table.section))
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for mode,frame in [("axis_only_matched",new)]:
        rows.append(fit(frame,raw,mapping,mode,out))
        pd.DataFrame(rows).to_csv(out/"r1_axis_overlap.csv",index=False)
    (out/"coverage.json").write_text(json.dumps(coverage)+"\n")
    from analysis.v5 import part1_grid_free_all_eligible as V
    for mode,frame in [("historical_full",d),("axis_only_matched",new)]:
        _,mu,sd=V.B.prepare(frame,"photo_equal")
        data,traits=V.prepare(frame,"joint",mu,sd)
        vv,_,_=V.variance_and_signed(data,traits,"joint",V.counts(len(data),202612081))
        tab=pd.DataFrame(vv).query("mode == 'equal_taxon' and level == 'within_taxon'")
        tab.insert(0,"comparison",mode)
        if mode=="historical_full":
            np.testing.assert_allclose(tab[tab.trait=="joint3"].estimate.iloc[0],.705,atol=.001)
            variance=tab
        else:variance=pd.concat([variance,tab],ignore_index=True)
    variance.to_csv(out/"variance.csv",index=False)
    g=new.assign(lat_bin=np.floor((new.latitude+90)/5).clip(0,35).astype(int),lon_bin=np.floor((new.longitude+180)/5).clip(0,71).astype(int)).groupby(["lat_bin","lon_bin"]).size().rename("records").reset_index()
    assert g.records.sum()==157493
    g[g.records>=5].to_csv(out/"native_map.csv",index=False)
    print("VARIANCE",variance.to_csv(index=False),flush=True)
if __name__=="__main__":main()
