"""V18 common242 matched flowering-climate sensitivity; aggregate only."""
import argparse, gc, json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_grid_free_chelsa_month as C
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_hierarchical_multiscale as M
from analysis.v5 import part1_v169_observation_shared_geography as V
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5.part1_section_integration import resolve

EXPECTED_HASHES=json.loads('{"tas:1":"7a5dd952882a19358a9e3c0efa9cbcb4ebf26d534f095a93a28a78da3a7c68b1","pr:1":"1657fe39e8eafee5c29bd7f211e144b1cc8422bf8d51af7d22b5583b615ac642","rsds:1":"f17dd9595b3c6dcfc610efa191d80b057ec039575fba1410b5535efeda6658ec","tas:2":"84278fec453ae609d6e433ecf12bde9b90072142fbe8fe60fb2dd1bcc0345346","pr:2":"3a3006c0d2128b75638cd515f914e1edd2d03b369503e5c96e499631974bd9cc","rsds:2":"abe327936e21bea2b2808108007b06f274c7ad1ff9c7e3baff8655f74e14a313","tas:3":"914f1fd8d52e9a9cf154ffab8cbc91b33c571fa0d7ea63c059875e4e24e6c7a3","pr:3":"9f43a227c3f4a68b812cf717d0d6290682e4bd5b0403fa5807bffb7c4692ea26","rsds:3":"3da1d2a3fb62e199a7cf47af78248d03ad56ce3f971b470c8721b146126327c7","tas:4":"8755ca0683ba53bd0faa07981cf021af53ceec3b4c8a83ed53b2b82e482195f3","pr:4":"d5709f61daed306428af6abf9e3f6e9c263c45e1d1d113ab9a00b36fef84c53e","rsds:4":"bebe3664b2862350732e1d591f54d62f27beca2a90f2ce0d521745f9c4cbb01d","tas:5":"9284a6a6877ba1f0bb1d2dbd6e506bb7c4ac9fa35efac80671736f102e1e2947","pr:5":"37a0fd48d53cfde0d2a76daea650d417fc2a575aeb415469939987b93f4282f5","rsds:5":"831d951b509bc266020e57d6ac8842ff3752596b9c8977219defd538417df050","tas:6":"7ecf2e13334808701479f29c9768c85ac4e2c9ee3011dfd0ca66ff23ad4835d3","pr:6":"5f2fd40e8e03b36faaf8c7e8dca38186a75eb2d48bec6e6de3ed05e01866cc0f","rsds:6":"e22e876d4782c17073e9477317f1d3127f726f0d70f18ef1349d192e04ba0609","tas:7":"0cab109454993eab20034b0c98092407285fd3eefbde15b776b94a2b5feafeea","pr:7":"7cbc319f68db465d7f75409d8f583b0c4c2385c2fc7ccd8deb772884b5ee783f","rsds:7":"a1d24c7a6c2df3ab4755694e95133e0ad7e458c5c1a6829f5aded0439b8410fa","tas:8":"afde4ec086d54d3479e56a8441c33fc17ba28cb1e568f1b0cb8cee9d555e1e11","pr:8":"c0af8e4b7d1ecc122a245428cc794c6404135bc03133f54bbd4d834ae474dec7","rsds:8":"6896f0c8449a599218eeb970eb0ead030fe42e074bfc042d895098cf9a269c31","tas:9":"7884f7049d43ff4dffc8a10f95e5c926f06aa9cd06212ac7cc3b3448120aa005","pr:9":"aa97ca7737c9471d9ecb738b0f4ce7be9760f578f41283502e1204f760088bb2","rsds:9":"f3168229a4a84378a680c649c2d644671d7bad57d678ff745335206be059f132","tas:10":"97824147ed4304555fd07697469bea8797982f6eaaf500d69fa54d53a826fe11","pr:10":"7858ab0e4d2979b0582fef9f37e1ad7c193eabf8f80dd0bec83cb184bd91ba7f","rsds:10":"d35c5627d9610d3d0b18c6b5edead44cb694d1029caf57d8261c9ac5f77182fa","tas:11":"208928ee46bb6a2315cb60900537643e34682f1cd88ad06c409a8fb840a2256e","pr:11":"5ea59a5603fdb9b93cb220c3055fec7c1c22fbfdc6c8ce7d9e6c36b7a0d805ac","rsds:11":"ce3d24c2b78e4f588347b804aafbaf267b0835f62613772011e594382729d40d","tas:12":"d2b9b2724a08b69874872b52f6a8f7b24ba0a7c5dee1473d5e5b2ec716c00c89","pr:12":"a004e17d99eed0523515a33db6a219124b22836c39344fc08e2b5b2e6833dc3c","rsds:12":"36df205e015e1b77d8d43c5d7c54e55c88636f1ac3ef26429e68b1dc759a5384"}')
LOCK=Path("analysis/v5/V18_PART1_RESULTS_AND_R2_LOCK_20261209.md")
SPECS=(*C.SPECS,"chelsa_derived_all_antecedent_window")

def window_design(month, normals, ok, designs):
    """All three mean exposures AND both variability indices refer to same window."""
    p,t,r=(normals[k] for k in ("prec","tavg","srad"))
    m=np.clip(np.where(np.isfinite(month),month-1,0).astype(int),0,11)
    idx=(m[:,None]-np.arange(3)[None,:])%12
    means=np.column_stack([np.take_along_axis(x,idx,axis=1).mean(1) for x in (p,t,r)])
    z=designs[C.SPECS[3]].copy()
    z[:,:3]=means
    z[~ok]=np.nan
    return z

def new_A(t, z, known, seed):
    n=len(z);mu=z[:,:5].mean(0);w=z[:,:5]-mu
    x=np.column_stack([np.ones(n),np.broadcast_to(mu,(n,5)),w,np.full(n,known),z[:,5]])
    order=np.random.default_rng(seed).permutation(n)
    out=x[order]
    np.testing.assert_allclose(out[:,-1],t["A"][:,-1],rtol=0,atol=1e-12)
    return out

def delete_points(bl):
    A=bl.sum(0)
    return np.stack([np.linalg.solve((A-b)[:-1,:-1],(A-b)[:-1,-1]) for b in bl])

def holm(frame,group):
    for _,ix in frame.groupby(group).groups.items():
        assert len(ix)==45
        frame.loc[ix,"holm_p"]=multipletests(frame.loc[ix,"p"],method="holm")[1]
    return frame

def verify_lock(f):
    locked={}
    for line in LOCK.read_text().splitlines():
        cells=[x.strip() for x in line.strip("|").split("|")]
        if len(cells)!=5 or cells[0] not in G.TRAITS:continue
        for level,value in zip(("among_taxa","within_taxon","among_minus_within"),cells[2:]):
            beta,p=map(float,value.split("/"))
            locked[(cells[0],cells[1],level)]=(beta,p)
    assert len(locked)==45
    subset=f[(f.spec==SPECS[0])&(f.uncertainty=="block_score")]
    assert len(subset)==45
    for row in subset.itertuples():
        b,p=locked[(row.trait,row.axis,row.level)]
        assert abs(row.beta-b)<5.1e-7,(row.trait,row.axis,row.level,"V18 beta replay")
        assert np.isclose(row.holm_p,p,rtol=3e-6,atol=2e-10),(row.trait,row.axis,row.level,"V18 Holm replay")
    counts=f[(f.spec==SPECS[0])&(f.holm_p<.05)].groupby("uncertainty").size().to_dict()
    assert counts=={"block_score":8,"delete_modeled_block":5},counts

def selftest():
    V.selftest()
    q=np.arange(12,dtype=float)[None,:]
    n={"prec":q+1,"tavg":q+10,"srad":q+100}
    m=np.array([1.]);ok,des=C.climate_design(m,n)
    w=window_design(m,n,ok,des)
    ix=[0,11,10]
    np.testing.assert_allclose(w[0,:3],[(n[k][0,ix]).mean() for k in ("prec","tavg","srad")])
    np.testing.assert_allclose(w[0,3:],des[C.SPECS[3]][0,3:])
    rng=np.random.default_rng(4);z=rng.normal(size=(20,6))
    t=H.prepare([dict(z=z,geo=rng.uniform(-10,10,size=(20,2)))],np.array(["unmapped"]),8,3)[0]
    np.testing.assert_allclose(new_A(t,z,False,8),t["A"])
    print("PASS source-free window, fixed design and covariance tests",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out","metadata","climate_dir"):ap.add_argument("--"+k,type=Path)
    ap.add_argument("--selftest",action="store_true")
    a=ap.parse_args();selftest()
    if a.selftest:return
    assert all(getattr(a,k) is not None for k in ("source","receipt","out","metadata","climate_dir"))
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=set(d.accepted_key);_,mean,sd=B.prepare(d,"photo_equal")
    cols=["obs_id","accepted_key","taxon_name","latitude","longitude",*G.CLIM,*B.PHENOTYPE,*[x+"__eligible" for x in B.PHENOTYPE]]
    header=pd.read_csv(a.source,nrows=0).columns
    frame=pd.read_csv(a.source,usecols=cols+(["observed_on"] if "observed_on" in header else []),dtype={"obs_id":str},low_memory=False)
    assert len(frame)==313350 and frame.obs_id.is_unique
    masks=C.eligible_masks(frame);joint=np.logical_and.reduce(list(masks.values()));assert joint.sum()==157822
    union=np.logical_or.reduce(list(masks.values()))
    date=pd.to_datetime(C.date_column(frame,a.metadata),format="mixed",errors="coerce",utc=True)
    normals,receipt=C.monthly_normals(frame.loc[union,["latitude","longitude"]],a.climate_dir)
    hashes={str(x["variable"])+":"+str(x["month"]):x["download_sha256"] for x in receipt["layers"]}
    assert hashes==EXPECTED_HASHES,"monthly source differs from verified 47962914515; stop"
    month=date.loc[union].dt.month.to_numpy(float)
    ok,monthly=C.climate_design(month,normals)
    assert ok.all(),"original eligible monthly support changed; stop rather than change graph"
    monthly[SPECS[-1]]=window_design(month,normals,ok,monthly)
    climate={SPECS[0]:frame[list(G.CLIM)].to_numpy(float)}
    for name,v in monthly.items():
        x=np.full((len(frame),5),np.nan);x[union]=v;climate[name]=x
    mu,ss,w=C.fixed_scales(climate[SPECS[1]][joint],frame.loc[joint,"accepted_key"].to_numpy())
    scale_rows=[]
    annual=(climate[SPECS[1]][joint]-mu)/ss
    for name in SPECS:
        cen,scale=(mean[:5],sd[:5]) if name==SPECS[0] else (mu,ss)
        x=(climate[name][joint]-cen)/scale
        xm=w@x;am=w@annual;xsd=np.sqrt(w@((x-xm)**2));asd=np.sqrt(w@((annual-am)**2))
        corr=(w@((x-xm)*(annual-am)))/(xsd*asd)
        for j,axis in enumerate(B.AXES):
            scale_rows.append(dict(spec=name,axis=axis,reference_mean=cen[j],reference_sd=scale[j],
                weighted_mean_z=xm[j],weighted_sd_z=xsd[j],corr_derived_annual=corr[j]))
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    _,old_v=M.reference_tables()
    rows=[];diff=[];diagnostics=[]
    for i,trait in enumerate(G.TRAITS):
        mask=masks[trait];seed=20261208+10000*i
        taxa,keys=C.prepare(frame,mask,climate[SPECS[0]],trait,mean[:5],sd[:5],mean[5+i],sd[5+i])
        lab=resolve(frame,keys,mp)
        T=H.prepare(taxa,lab,seed,H.M)
        keep=np.array([k in roster for k in keys]);sel=[t for t,k in zip(T,keep) if k]
        n=sum(t["n"] for t in sel)
        assert len(sel)==242 and n==[170064,186436,176047][i]
        theta=M.reference_theta(old_v,trait,"vecchia15");ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
        fits={};deletes={}
        for name in SPECS:
            cen,ss0=(mean[:5],sd[:5]) if name==SPECS[0] else (mu,ss)
            z,k2=C.prepare(frame,mask,climate[name],trait,cen,ss0,mean[5+i],sd[5+i]);assert k2==keys
            grams=[]
            for j,(t,q,k) in enumerate(zip(T,z,keep,strict=True)):
                if not k:continue
                assert np.array_equal(q["geo"],taxa[j]["geo"])
                A=new_A(t,q["z"],lab[j]!="unmapped",seed+j)
                if name==SPECS[0]:np.testing.assert_allclose(A,t["A"],rtol=0,atol=1e-12)
                grams.append(V.whiten_gram(t,A,ratio,scale))
            bl,ld=V.blocks(sel,grams,ratios);det=V.fit(bl,ld,n)
            assert det["g"]==152
            fits[name]=det;deletes[name]=delete_points(bl)
            rows+=V.emit(det,trait,name)
            diagnostics.append(dict(trait=trait,spec=name,records=n,taxa=242,clusters=det["g"],condition=det["condition"],
                objective=det["objective"],nugget=det["nugget"],fixed_gp_range_km=scale))
            print("PASS",trait,name,n,det["g"],flush=True)
        base=SPECS[1]
        for name in SPECS[2:]:
            delta=fits[name]["beta"]-fits[base]["beta"]
            jk=deletes[name]-deletes[base];center=jk-jk.mean(0);g=len(jk)
            cov=(g-1)/g*center.T@center
            p=len(delta)
            for j,axis in enumerate(B.AXES):
                for lev,u in (("among_taxa",np.eye(p)[j+1]),("within_taxon",np.eye(p)[j+6]),("among_minus_within",np.eye(p)[j+1]-np.eye(p)[j+6])):
                    val=float(u@delta);se=float(np.sqrt(max(0,u@cov@u)));crit=V.student_t.ppf(.975,g-1)
                    pv=float(2*V.student_t.sf(abs(val/se),g-1)) if se>0 else 1.
                    diff.append(dict(trait=trait,spec=name,reference=base,level=lev,axis=axis,beta_difference=val,
                        lo=val-crit*se,hi=val+crit*se,p=pv,clusters=g,records=n))
        del T,taxa,sel,z,grams;gc.collect()
    f=holm(pd.DataFrame(rows),["spec","uncertainty"]);verify_lock(f)
    delta=holm(pd.DataFrame(diff),["spec"])
    a.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("signed",f),("paired_differences",delta),("scales",pd.DataFrame(scale_rows)),("diagnostics",pd.DataFrame(diagnostics))):
        assert not set(df)&{"obs_id","accepted_key","latitude","longitude","taxon_name"}
        df.to_csv(a.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(source=prov,monthly_source=receipt,verified_V18_45=True,
        fixed_covariance_ratios_and_graph=True,monthly_hashes_match_47962914515=True,common242=True,
        no_observer_or_phylogeny_fit=True,no_raw_exports=True,monthly_normals_not_actual_weather=True,
        fixed_annual_scales_for_derived_specs=True,paired_conditional_delete_block=True),indent=2)+"\n")
    print("PASS V18 45-coefficient, 8/5-support replay and all paired sensitivity outputs",flush=True)

if __name__=="__main__":main()
