"""R1 frozen V18 distribution-overlap replay and genuine regional nuclear tree audit."""
import argparse,hashlib,io,json,re,urllib.request
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.stats import t as student_t
from analysis.v5 import part1_v18_r1_count_audit as D

NA=("carol-siniscalchi/cirsium","c925d4af86160064448f794a9715f70b917a2786","traits/cirsium.phyluce95p.ultrametric.tre","6417a38793427bc7c8562dc0e2cab59b74d8c316")
JP="zuizui0223/EAzami"
JR="c9870e91604ed1514344ddc8f765eae5237dbf27"
JT=("data/evidence/japan38_comp1061_primary_tree_v1.nwk","051b3e460dff97830c6e73539a6511c198235e4a")
JM=("data/evidence/japan38_comp1061_concept_map_v1.csv","cc093a8e0269b5dfe8086f938c3f29c9e02a9866")
JA=("data/evidence/japan38_comp1061_primary_tree_acceptance_v1.json","0acd6f0ed91eb21012ac699c2cd1bbc62ab4413c")
J_SHA="ba592d3a9f52b5481314ab20e3202048505cdf72a3fc15134d5dca261b9d9b7e"
METRICS=("trait_hdr_jaccard","trait_density_overlap")
MODES=("raw","count_adjusted","count_geography_patristic_adjusted")
REF=np.array([[.1490516391,.05179156],[.1432583419,.05276054]])

def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()

def download(repo,ref,path,sha):
    with urllib.request.urlopen(f"https://raw.githubusercontent.com/{repo}/{ref}/{path}",timeout=90) as r:b=r.read()
    assert blob(b)==sha
    return b

def species(name):
    s=str(name).strip().replace("_"," ")
    if re.search(r"×|\b(?:x|var|subsp|ssp|forma|f)\.?\s",s,re.I):return None
    m=re.match(r"^(Cirsium [a-z][a-z-]+)(?:\s|$)",s)
    if not m:return None
    # Reject an unmarked lowercase third epithet, rather than guessing a synonym.
    rest=s[len(m.group(1)):].strip()
    if rest and re.match(r"^[a-z]{2,}(?:\s|$)",rest):return None
    return m.group(1)

def source_names(raw,keys):
    by=raw.groupby("accepted_key").taxon_name.agg(lambda x:set(x.dropna().astype(str)))
    names=defaultdict(list);bad=0
    for i,k in enumerate(keys):
        ss={species(x) for x in by.get(k,set())}
        explicit=species(k)
        if len(ss)!=1 or None in ss or (explicit is not None and explicit not in ss):
            bad+=1;continue
        # If key itself is explicitly an infraspecific scientific name, don't collapse.
        if str(k).strip().startswith("Cirsium") and explicit is None:
            bad+=1;continue
        names[next(iter(ss))].append(i)
    collision=sum(len(v) for v in names.values() if len(v)>1)
    return {k:v[0] for k,v in names.items() if len(v)==1},dict(ambiguous_keys=bad,collision_keys=collision)

def tree(raw,n):
    t=Phylo.read(io.StringIO(raw.decode()),"newick")
    tips=t.get_terminals()
    assert len(tips)==n and len({x.name for x in tips})==n
    assert all(x.branch_length is not None and np.isfinite(x.branch_length) and x.branch_length>=0 for x in t.find_clades() if x is not t.root)
    return t

def panels(names):
    na=tree(download(*NA),63)
    jraw=download(JP,JR,*JT);assert hashlib.sha256(jraw).hexdigest()==J_SHA
    jt=tree(jraw,40)
    man=json.loads(download(JP,JR,*JA))
    assert man["tree_sha256"]==J_SHA and man["rootable_loci"]==176 and man["root_tip"]=="OUTGROUP_saff"
    jm=pd.read_csv(io.BytesIO(download(JP,JR,*JM)),dtype=str)
    assert len(jm)==38 and jm.paper_japan_member_id.is_unique
    na_map={x.name:species(x.name) for x in na.get_terminals() if x.name!="Cirsium_vulgare" and len(x.name.split("_"))==2}
    jp_map={r.tip_ids:species(r.paper_taxon_concept) for r in jm.itertuples() if r.n_biological_samples=="1" and r.trait_asr_primary_allowed=="true" and "|" not in r.tip_ids}
    out=[]
    for label,t,m in (("NA_published_nuclear",na,na_map),("Japan_176_loci_reconstructed",jt,jp_map)):
        tips={x.name:x for x in t.get_terminals()}
        assert set(m)<=set(tips)
        matched=[(k,names[v]) for k,v in m.items() if v in names]
        counts=defaultdict(int)
        for _,i in matched:counts[i]+=1
        match=sorted((i,k) for k,i in matched if counts[i]==1)
        ix=np.array([i for i,k in match],int)
        k=[k for i,k in match]
        P=np.array([[t.distance(tips[a],tips[b]) for b in k] for a in k],float)
        if len(k):assert P.shape==(len(k),len(k)) and np.isfinite(P).all()
        out.append((label,ix,P,len(tips),len(m),len(matched)-len(ix)))
    return out

def standard(x):
    a=np.asarray(x,float);s=np.std(a,axis=0)
    if np.any(s<=1e-12):raise ValueError("zero nuisance variation")
    return (a-a.mean(0))/s

def nuisance(n,i,j,mode,g=None,p=None):
    A=np.ones((len(i),1))
    if mode=="raw":return A
    lo=standard(np.log(np.minimum(n[i],n[j])))
    hi=standard(np.log(np.maximum(n[i],n[j])))
    A=np.column_stack((A,lo,hi,lo**2,hi**2,lo*hi))
    if mode==MODES[2]:A=np.column_stack((A,standard(g),standard(p)))
    return A

def corrfit(x,y,A):
    if np.linalg.matrix_rank(A)<A.shape[1] or np.linalg.cond(A)>1e8:
        raise ValueError("rank or conditioning gate")
    Z=np.column_stack((x,y));V=Z-A@np.linalg.lstsq(A,Z,rcond=None)[0]
    if np.any(np.std(V,axis=0)<1e-12):raise ValueError("zero residual variation")
    r=D.corr(V[:,0],V[:,1])
    return r,float(np.linalg.cond(A))

def report(x,y,A,ii,jj,k):
    try:
        r,cond=corrfit(x,y,A)
    except ValueError as e:
        return dict(estimate=None,lo=None,hi=None,se=None,condition=None,valid_deletions=0,status=str(e))
    v=[]
    for z in range(k):
        keep=(ii!=z)&(jj!=z)
        try:v.append(corrfit(x[keep],y[keep],A[keep])[0])
        except ValueError:pass
    if len(v)!=k:
        return dict(estimate=r,lo=None,hi=None,se=None,condition=cond,valid_deletions=len(v),status="deletion_support_failed")
    v=np.asarray(v);se=float(np.sqrt((k-1)/k*np.sum((v-v.mean())**2)))
    ci=float(student_t.ppf(.975,k-1)*se)
    return dict(estimate=r,lo=r-ci,hi=r+ci,se=se,condition=cond,valid_deletions=k,status="conditional_descriptive")

def selftest():
    D.selftest()
    assert species("Cirsium_vulgare")=="Cirsium vulgare"
    assert species("Cirsium vulgare (Savi) Ten.")=="Cirsium vulgare"
    assert species("Cirsium nipponicum var. incomptum") is None
    assert species("Cirsium x test") is None
    assert species("Cirsium arizonicum rothrockii") is None
    rng=np.random.default_rng(7);n=30
    a=rng.normal(size=n);b=rng.normal(size=n)
    x=a+2*b;y=a-b
    r,_=corrfit(x,y,np.column_stack((np.ones(n),b)))
    np.testing.assert_allclose(r,1,atol=1e-10)
    print("PASS strict species mapping and nuisance partial correlation",flush=True)

def run(source,receipt,out):
    selftest()
    d,prov=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mean,sd=D.B.prepare(d,"photo_equal")
    keys=list(d.groupby("accepted_key",sort=True).groups)
    z=[(t["z"]-mean)/sd for t in taxa];n=np.array([len(v) for v in z])
    raw=pd.read_csv(source,usecols=["accepted_key","taxon_name"],low_memory=False)
    names,stats=source_names(raw,keys)
    pp=panels(names)
    cov=[]
    for lab,ix,P,nt,ne,ncollision in pp:
        cov.append(dict(panel=lab,tree_tips=nt,eligible_species_tip_concepts=ne,matched_taxa=len(ix),matched_records=int(n[ix].sum()),matched_singletons=int((n[ix]==1).sum()),matched_ge40=int((n[ix]>=40).sum()),matched_pairs=int(len(ix)*(len(ix)-1)//2),tip_collision_exclusions=ncollision))
    print("NUCLEAR_SUPPORT_BEGIN\n"+pd.DataFrame(cov).to_csv(index=False)+"NUCLEAR_SUPPORT_END",flush=True)
    clim=[v[:,:5] for v in z]
    g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2)
    C,_,_=D.normalized((g1+g2)/2)
    i,j=np.triu_indices(242,1);assert len(i)==29161
    qa=D.validate_climate(clim,C);qa["bank_mean_abs"]=float(np.mean(abs(C1[i,j]-C2[i,j])))
    assert qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    X=C[i,j]
    hdr=[D.hdr(v[:,5:],.25) for v in z]
    V=np.array([D.trait_pair(hdr[a],hdr[b])[:2] for a,b in zip(i,j)])
    M=np.zeros((242,242,2));M[i,j]=V;M[j,i]=V
    ref=[]
    for k,metric in enumerate(METRICS):
        a=D.corr(X,V[:,k]);b,_=corrfit(X,V[:,k],nuisance(n,i,j,"count_adjusted"))
        np.testing.assert_allclose([a,b],REF[k],atol=1e-8,rtol=0)
        ref.append(dict(metric=metric,raw=a,count_partial=b))
    print("PASS both frozen global raw and count-adjusted V18 correlations",flush=True)
    # RMS distance of independently sampled observed coordinates, not centroid distance.
    centers=[]
    for t in taxa:
        g=np.radians(t["geo"]);c=np.cos(g[:,0])
        centers.append(np.column_stack((c*np.cos(g[:,1]),c*np.sin(g[:,1]),np.sin(g[:,0]))).mean(0))
    centers=np.stack(centers)
    rms=6371.0088*np.sqrt(2*np.maximum(0,1-centers@centers.T))
    results=[]
    for label,ix,P,_,_,_ in pp:
        k=len(ix);ii,jj=np.triu_indices(k,1)
        a,b=ix[ii],ix[jj]
        for m,metric in enumerate(METRICS):
            for mode in MODES:
                row=dict(panel=label,metric=metric,model=mode,taxa=k,pairs=len(ii))
                if k<10:row.update(status="insufficient_matched_tips",estimate=None)
                else:
                    try:
                        geo=np.log1p(rms[a,b]/100.)
                        dp=P[ii,jj]
                        if not np.any(dp>0):raise ValueError("no positive tree distances")
                        p=np.log1p(dp/np.median(dp[dp>0]))
                        A=nuisance(n[ix],ii,jj,mode,geo,p)
                        row.update(report(C[a,b],M[a,b,m],A,ii,jj,k))
                    except ValueError as e:row.update(status=str(e),estimate=None)
                results.append(row)
    out.mkdir(parents=True,exist_ok=False)
    for tag,rows in (("coverage",cov),("global_replay",ref),("associations",results)):
        f=pd.DataFrame(rows);f.to_csv(out/(tag+".csv"),index=False)
        print(tag.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+tag.upper()+"_END",flush=True)
    r=dict(status="R1_AUTHENTIC_NUCLEAR_AUDIT_COMPLETE",source=prov,global_records=int(n.sum()),global_taxa=242,global_pairs=29161,
           exact_name_support=stats,climate_numerical=qa,panels=2,planned_rows=len(results),no_primary_p_values=True,
           limitations="Separate regional trees, strict source names only; no phylogeny of the global cohort. Pair-distance covariates and delete-tip intervals do not fully account for phylogenetic, spatial or observational dependence. Present-day distribution overlap is not historical convergence.")
    (out/"receipt.json").write_text(json.dumps(r,indent=2)+"\n")
    print("R1_NUCLEAR_RECEIPT",json.dumps(r),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for key in ("source","receipt","out"):p.add_argument("--"+key,type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.receipt,a.out)
