"""Grid-free, training-only taxonomic-block holdout of existing mixed GP.
All original eligible observations retained across the five folds. No held-out
response enters parameter estimation. Only aggregate prediction losses exported.
"""
import argparse,hashlib,json
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_integration import resolve

FOLDS=5
MODELS={"null":[0,11],"among_only":[0,*range(1,6),11],
        "within_only":[0,*range(6,11),11],"both":list(range(12))}
COMPARISONS=(("among_only","null","taxon_mean"),
             ("both","within_only","taxon_mean"),
             ("both","among_only","within_taxon"),
             ("both","null","record_prediction"))

def assign(keys,lab,record_counts):
    groups=defaultdict(list)
    for i,(k,s) in enumerate(zip(keys,lab)):
        label=("section",str(s)) if s!="unmapped" else ("unmapped_taxon",str(k))
        groups[label].append(i)
    stable=lambda label:hashlib.sha256(repr(label).encode()).hexdigest()
    order=sorted(groups,key=lambda s:(-len(groups[s]),-sum(record_counts[i] for i in groups[s]),stable(s)))
    sizes=np.zeros(FOLDS,int);records=np.zeros(FOLDS,int);out=np.full(len(keys),-1,int)
    for s in order:
        ix=groups[s]
        j=min(range(FOLDS),key=lambda j:(sizes[j],records[j],j))
        out[ix]=j;sizes[j]+=len(ix);records[j]+=sum(record_counts[i] for i in ix)
    assert (out>=0).all() and len(np.unique(out))==FOLDS
    for s,ix in groups.items():assert len(np.unique(out[ix]))==1
    return dict(zip(keys,out))

def fixed_design(t,s):
    z=t["z"];n=len(z);mu=z[:,:5].mean(0)
    X=np.column_stack([np.ones(n),np.broadcast_to(mu,(n,5)),z[:,:5]-mu,np.full(n,s!="unmapped")])
    np.testing.assert_allclose(X[:,1:6]+X[:,6:11],z[:,:5],atol=1e-10)
    return X,z[:,5]

def nested_gls(blocks):
    A=blocks.sum(0);b=A[:H.P,H.P];A=A[:H.P,:H.P]
    out={}
    for name,ix in MODELS.items():
        z=np.zeros(H.P)
        q=A[np.ix_(ix,ix)]
        if np.linalg.cond(q)>1e10:raise np.linalg.LinAlgError("fixed training design")
        z[ix]=np.linalg.solve(q,b[ix]);out[name]=z
    return out

def losses(taxa,lab,betas):
    sums=defaultdict(lambda:[0.,0])
    for t,s in zip(taxa,lab):
        X,y=fixed_design(t,s);n=len(y)
        for name,beta in betas.items():
            pred=X@beta;err=y-pred
            sums[name,"taxon_mean"][0]+=float(err.mean()**2)
            sums[name,"taxon_mean"][1]+=1
            if n>=2:
                sums[name,"within_taxon"][0]+=float(np.mean((err-err.mean())**2))
                sums[name,"within_taxon"][1]+=1
            sums[name,"record_prediction"][0]+=float(err@err)
            sums[name,"record_prediction"][1]+=n
    return sums

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--fold",type=int,required=True,choices=range(FOLDS))
    a=p.parse_args()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    single,_=trait_cohorts(a.source)
    assert [(len(single[t]),single[t].accepted_key.nunique()) for t in G.TRAITS]==[(170066,244),(186439,244),(176048,243)]
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    mapping=pd.read_csv(S.MAP);assert len(mapping)==174 and mapping.species.is_unique
    mp=dict(zip(mapping.species,mapping.scheme+":"+mapping.section))
    cnt=pd.concat([f.groupby("accepted_key").size() for f in single.values()],axis=1).fillna(0).sum(1).sort_index()
    keys=list(cnt.index);lab=resolve(raw,keys,mp);folds=assign(keys,lab,cnt.to_numpy())
    score=[];diag=[];coverage=[]
    for i,trait in enumerate(G.TRAITS):
        df=single[trait]
        taxa,_=G.prepare(df,trait,mean,sd)
        kk=list(df.groupby("accepted_key",sort=True).groups)
        label=resolve(raw,kk,mp)
        hold=np.array([folds[k]==a.fold for k in kk])
        assert hold.any() and (~hold).any()
        train=[t for t,x in zip(taxa,hold) if not x]
        test=[t for t,x in zip(taxa,hold) if x]
        ltrain=label[~hold];ltest=label[hold]
        assert not ((set(ltrain)-{"unmapped"})&(set(ltest)-{"unmapped"}))
        coverage.append(dict(trait=trait,fold=a.fold,train_taxa=len(train),test_taxa=len(test),
            train_records=sum(t["n"] for t in train),test_records=sum(t["n"] for t in test),
            test_pair_taxa=sum(t["n"]>=2 for t in test),
            train_known_sections=len(set(ltrain)-{"unmapped"}),test_known_sections=len(set(ltest)-{"unmapped"}),
            test_mapped_taxa=int((ltest!="unmapped").sum())))
        T=H.prepare(train,ltrain,20261208+10000*i+100000*a.fold,15)
        start=None
        for spec in ("nonspatial","vecchia15"):
            spatial=spec=="vecchia15"
            try:
                theta,det,info,var,scale=H.estimate(T,spatial,start)
                start=theta
                if not info["converged"]:
                    diag.append(dict(trait=trait,fold=a.fold,spec=spec,status="nonconverged",**info))
                    continue
                ratio,ell=np.exp(theta[4:6]) if spatial else (0.,100.)
                grams=[H.vecchia_gram(t,ratio,ell) for t in T]
                blocks,ld=H.mixed_grams(T,grams,np.exp(theta[:4]))
                betas=nested_gls(blocks)
                np.testing.assert_allclose(betas["both"],det["beta"],rtol=1e-7,atol=1e-8)
                for (name,metric),(ss,n) in losses(test,ltest,betas).items():
                    score.append(dict(trait=trait,fold=a.fold,spec=spec,model=name,metric=metric,
                        sum_loss=ss,denominator=n,mse=ss/n if n else np.nan))
                diag.append(dict(trait=trait,fold=a.fold,spec=spec,status="estimated",**info))
                print("PASS held-out score",trait,a.fold,spec,flush=True)
            except (FloatingPointError,np.linalg.LinAlgError,AssertionError,ValueError) as e:
                diag.append(dict(trait=trait,fold=a.fold,spec=spec,status="numerical_failure",failure_type=type(e).__name__))
                print("UNAVAILABLE held-out score",trait,a.fold,spec,type(e).__name__,flush=True)
        del T
    frames={"coverage":pd.DataFrame(coverage),"scores":pd.DataFrame(score),"diagnostics":pd.DataFrame(diag)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in frames.items():
        assert not set(v)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        v.to_csv(a.out/(k+".csv"),index=False)
        print(k.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="grid_free_taxonomic_holdout_fold",fold=a.fold,folds=FOLDS,source=prov,
        map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),known_sections_held_out_whole=True,
        training_only_covariance=True,conditional_reduced_gls=True,all_records=True,no_geographic_cells=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":main()
