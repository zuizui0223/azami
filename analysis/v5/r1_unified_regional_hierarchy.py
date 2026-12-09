"""One common-unit within/among regional distribution contrast on PR206 support.
Fixed, outcome-blind computational anchor/pair sampling; no threshold search.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import t as student_t
from scipy.spatial.distance import cdist
from analysis.v5 import r1_within_dyadic_distributions as W
A,D,F,J=W.A,W.D,W.F,W.J
CAP=16
CROSS=32
SEED=20261211
FEATURE_NAMES=("climate","climate_sq","geo","geo_sq","climate_geo","min_eff","max_eff","min_h","max_h")
METRICS=W.METRICS

def select_anchors(anchors,r):
    # Fixed geographical maximin among incident anchors. Seed with the most
    # separated eligible within pair, so at least one within pair survives.
    ids=np.unique(np.r_[r["i"],r["j"]])
    xyz=F.unit(np.stack([a["geo"] for a in anchors]))
    ds=((xyz[r["i"]]-xyz[r["j"]])**2).sum(1)
    a=int(np.argmax(ds));picked=[int(r["i"][a]),int(r["j"][a])]
    while len(picked)<min(CAP,len(ids)):
        q=ids[~np.isin(ids,picked)]
        m=cdist(xyz[q],xyz[picked],"sqeuclidean").min(1)
        picked.append(int(q[np.argmax(m)]))
    assert len(set(picked))==len(picked)
    return [anchors[i] for i in picked]

def features(x,W0,omega):
    f=np.zeros((W0.shape[0],2*len(omega)))
    for j in range(0,len(x),256):
        z=x[j:j+256]@omega.T;w=W0[:,j:j+256]
        f[:,:len(omega)]+=w@np.cos(z)
        f[:,len(omega):]+=w@np.sin(z)
    return f/np.sqrt(len(omega))

def collect(d):
    taxa,mu,sd=D.B.prepare(d,"photo_equal")
    fold=F.folds(d[["latitude","longitude"]].to_numpy(float))
    g,_=pd.factorize(d.accepted_key,sort=True)
    omega=W.banks();rng=np.random.default_rng(W.SEED+17)
    eligible=[];graph=[];anchors_count=covered=samefold=0
    counts=dict(candidate=242,one_record=sum(len(t["z"])==1 for t in taxa),
        two_to_39=sum(2<=len(t["z"])<40 for t in taxa),at_least_40=sum(len(t["z"])>=40 for t in taxa),
        fewer_than_40=0,fewer_than_8_anchors=0,fewer_than_40_covered=0,graph_failure=0,rank_df_failure=0)
    for k,t0 in enumerate(taxa):
        if len(t0["z"])<W.MIN_TAXON:counts["fewer_than_40"]+=1;continue
        t=dict(t0,z=(t0["z"]-mu)/sd);x=t["z"][:,:5];y=t["z"][:,5:]
        a=W.anchors_for_taxon(t["geo"],x,y,y,fold[g==k])
        if len(a)<W.MIN_ANCHORS:counts["fewer_than_8_anchors"]+=1;continue
        n=len(np.unique(np.concatenate([v["ix"] for v in a])))
        if n<W.MIN_TAXON:counts["fewer_than_40_covered"]+=1;continue
        eligible.append(k);anchors_count+=len(a);covered+=n;samefold+=sum(v["fold"]>=0 for v in a)
        r=W.region_data(t,a,omega,rng)
        if r is None:counts["graph_failure"]+=1;continue
        graph.append((k,t,a,r))
    assert (len(eligible),anchors_count,covered,samefold)==(81,4898,49028,4568)
    assert len(graph)==79
    def psd(seq):
        m=np.mean([v.mean(0) for v in seq],axis=0)
        return np.sqrt(np.mean([(v*v).mean(0) for v in seq],axis=0)-m*m)
    cx=float(psd([r["C"] for _,_,_,r in graph]));sy=psd([r["Y"] for _,_,_,r in graph])
    ids=[];selected=[]
    for k,t,a,r in graph:
        try:
            X,_,_=A.rank_design(np.column_stack([r["nuisance"],r["C"]/cx]),
                ["intercept","min_eff","max_eff","geo","min_h","max_h","climate"])
            if len(X)-X.shape[1]<W.MIN_DF:raise ValueError("df")
            for m in range(2):
                q=W.compress_graph(X,r["Y"][:,m]/sy[m],r["i"],r["j"],r["k"])
                A.profile(q,[],np.empty(0),True)
            ids.append(k);selected.append((t,select_anchors(a,r)))
        except (ValueError,np.linalg.LinAlgError):counts["rank_df_failure"]+=1
    assert len(ids)==78
    counts.update(eligible=81,graph_supported=79,roster=78,original_anchors=anchors_count,
        original_unique_records=covered,original_pure_fold_anchors=samefold)
    assert sum(counts[x] for x in ("fewer_than_40","fewer_than_8_anchors","fewer_than_40_covered","graph_failure","rank_df_failure"))+len(ids)==242
    print("COVERAGE",json.dumps(counts),flush=True)
    return np.array(ids),selected,counts,omega

def build_regions(selected,omega):
    f=[[],[]];b1=[];b2=[];R=[];hdr=[];xyz=[];eff=[];h=[];g=[];src=[]
    nreg=[];records=0
    for k,(t,anchors) in enumerate(selected):
        x=t["z"][:,:5];y=t["z"][:,5:];geo=t["geo"];w=W.anchor_weights(anchors,len(x))
        for q,o in enumerate(omega):f[q].append(features(x,w,o))
        b1.append((w@F.field(geo)).toarray());b2.append((w@J.fine_field(geo)).toarray())
        z=w.multiply(1/np.sqrt(np.asarray(w.power(2).sum(1)).ravel())[:,None]).tocsr()
        R.append((z@z.T).toarray())
        records+=len(np.unique(np.concatenate([a["ix"] for a in anchors])))
        for a in anchors:
            hdr.append(W.weighted_hdr(y[a["ix"]],a["w"],.25))
            xyz.append(F.unit(a["geo"][None,:])[0]);eff.append(a["eff"]);h.append(a["h"]);g.append(k)
            src.append((x[a["ix"]],a["w"]))
        nreg.append(len(anchors))
    f=[np.vstack(z) for z in f];c=[z@z.T for z in f]
    C1,_,_=D.normalized(c[0]);C2,_,_=D.normalized(c[1]);C,_,_=D.normalized((c[0]+c[1])/2)
    def norm(K):return K/(np.trace(K)/len(K))
    b1=np.vstack(b1);b2=np.vstack(b2)
    sp=.5*norm(b1@b1.T)+.5*norm(b2@b2.T)
    rec=sparse.block_diag(R,format="csr").toarray()
    return dict(C=C,C1=C1,C2=C2,space=sp,record=rec,hdr=hdr,xyz=np.array(xyz),eff=np.array(eff),
        h=np.array(h),g=np.array(g),src=src,nreg=nreg,records=records)

def pair_design(z):
    rng=np.random.default_rng(SEED);g=z["g"];h=z["h"];xyz=z["xyz"];k=len(z["nreg"])
    rows=[];group=0
    for a in range(k):
        u=np.flatnonzero(g==a)
        for b in range(a,k):
            v=np.flatnonzero(g==b)
            if a==b:
                i,j=np.triu_indices(len(u),1);i,j=u[i],u[j]
            else:i,j=np.repeat(u,len(v)),np.tile(v,len(u))
            km=W.arc(np.linalg.norm(xyz[i]-xyz[j],axis=1))
            use=km>h[i]+h[j]+1e-8;i,j,km=i[use],j[use],km[use]
            if not len(i):continue
            if a!=b and len(i)>CROSS:
                q=np.sort(rng.choice(len(i),CROSS,replace=False));i,j,km=i[q],j[q],km[q]
            rows.append(np.column_stack([i,j,np.full(len(i),int(a!=b)),np.full(len(i),group),km]))
            group+=1
    v=np.vstack(rows);i,j,B,group=v[:,:4].astype(int).T;km=v[:,4]
    assert len(np.unique(group[B==0]))==k
    # Give each within taxon and between taxon pair equal initial group mass.
    base=1/np.bincount(group)[group]
    for b in (0,1):base[B==b]*=.5/base[B==b].sum()
    C=z["C"][i,j];geo=np.log1p(km/100)
    ef=z["eff"]
    nuis=np.column_stack([geo,np.log(np.minimum(ef[i],ef[j])),np.log(np.maximum(ef[i],ef[j])),
            np.log(np.minimum(h[i],h[j])),np.log(np.maximum(h[i],h[j]))])
    U=np.column_stack([C,C*C,geo,geo*geo,C*geo,nuis[:,1:]])
    return i,j,B,group,base,C,nuis,U

def weighted_stats(x,w):
    w=w/w.sum();m=w@x
    return m,np.sqrt(np.maximum(w@((x-m)**2),0))

def overlap(B,base,C,nuis,U):
    # Fixed rectangular common C and geography support, then smooth overlap
    # weights from a nuisance-only weighted logistic model. No trait outcomes.
    geo=nuis[:,0]
    mask=np.ones(len(B),bool)
    for a in (C,geo):
        lo=max(a[B==b].min() for b in (0,1));hi=min(a[B==b].max() for b in (0,1))
        mask&=(a>=lo)&(a<=hi)
    retained=[float(base[(B==b)&mask].sum()/.5) for b in (0,1)]
    if min(retained)<=0:return mask,np.zeros(len(B)),dict(gate=False,retained=retained,reason="no_common_range")
    b=B[mask];w=base[mask].copy()
    for a in (0,1):w[b==a]*=.5/w[b==a].sum()
    m,s=weighted_stats(U[mask],w)
    H=np.column_stack([np.ones(len(b)),(U[mask]-m)/np.where(s>1e-12,s,1)])
    # Exclude exactly redundant columns only, preserving intercept.
    keep=[]
    for q in range(H.shape[1]):
        v=H[:,q]
        if keep:v=v-H[:,keep]@np.linalg.lstsq(H[:,keep],v,rcond=None)[0]
        if np.linalg.norm(v)>1e-9*max(np.linalg.norm(H[:,q]),1.):keep.append(q)
    H=H[:,keep]
    def fg(a):
        l=H@a
        return float(w@(np.logaddexp(0,l)-b*l)+.5e-8*(a[1:]@a[1:])),H.T@(w*(expit(l)-b))+1e-8*np.r_[0,a[1:]]
    opt=minimize(fg,np.zeros(H.shape[1]),jac=True,method="L-BFGS-B",
        options=dict(maxiter=1000,gtol=1e-9,ftol=1e-14))
    p=expit(H@opt.x);v=w*np.where(b==0,p,1-p);mass=float(v.sum())
    weights=np.zeros(len(B));weights[mask]=v
    mean=[];ess=[]
    for a in (0,1):
        q=b==a;mean.append(weighted_stats(U[mask][q],v[q])[0]);ess.append(float(v[q].sum()**2/(v[q]@v[q])))
    bal=np.abs((mean[1]-mean[0])/np.where(s>1e-12,s,1))
    diag=dict(gate=bool(opt.success and min(retained)>=.1 and mass>=.05 and max(bal)<=.1 and min(ess)>=100),
        retained=retained,overlap_mass=mass,max_balance=float(max(bal)),balance=bal.tolist(),pair_ess=ess,
        optimizer_success=bool(opt.success))
    return mask,weights,diag

def make_design(z,i,j,B,C,nuis,w,lab):
    mu,_=weighted_stats(C[:,None],w);c=C-float(mu[0])
    m,s=weighted_stats(nuis,w);N0=(nuis-m)/np.where(s>1e-12,s,1.)
    ti,tj=z["g"][i],z["g"][j];known=lab!="unmapped";mapped=known[ti].astype(int)+known[tj].astype(int)
    known_pair=(lab[ti]==lab[tj])&(mapped==2)
    X=np.column_stack([np.ones(len(B)),B,N0,N0*B[:,None],mapped==1,mapped==2,known_pair,c,c*B])
    names=["intercept","among"]+[f"nuis_{a}" for a in range(5)]+[f"among_nuis_{a}" for a in range(5)]+["one_mapped","both_mapped","same_known_section","climate","climate_x_among"]
    X,names,dropped=A.rank_design(X,names)
    assert "climate" in names and "climate_x_among" in names
    m=len(z["g"]);k=len(lab);n=len(i)
    # shared regional endpoint effects and shared taxon climate-slope deviations
    # (two endpoints averaged; within a taxon their coefficients add).
    Z=sparse.csr_matrix((np.r_[np.ones(2*n),.5*c,.5*c],
        (np.tile(np.arange(n),4),np.r_[i,j,m+ti,m+tj])),shape=(n,m+k))
    T=np.eye(k)[z["g"]]
    S=(lab[z["g"]][:,None]==lab[z["g"]][None,:])&(lab[z["g"]][:,None]!="unmapped")
    S=S.astype(float)
    def norm(a):return a/(np.trace(a)/len(a))
    def lift(a):
        v=np.zeros((m+k,m+k));v[:m,:m]=a;return v
    kernels=[lift(np.eye(m)),lift(norm(z["record"])),lift(norm(z["space"])),lift(T@T.T),lift(norm(S))]
    slope=np.zeros((m+k,m+k));slope[m:,m:]=np.eye(k);kernels.append(slope)
    ks=["region","record_share","space","taxon","known_section","taxon_slope"]
    return X,names,dropped,Z,kernels,ks

def compressed(X,Y,Z,w):
    # Weighted working Gaussian likelihood with residual precision proportional
    # to design overlap weight. Exact compressed GLS, no dense edge matrix.
    T=np.column_stack([X,Y]);n,p=X.shape
    G=(Z.T@Z.multiply(w[:,None])).toarray();G=(G+G.T)/2
    eig,U=np.linalg.eigh(G);keep=eig>1e-11*max(1,eig[-1]);U=U[:,keep];r=np.sqrt(eig[keep])
    cross=Z.T@(w[:,None]*T)
    V=(U.T@cross)/r[:,None];outside=T.T@(w[:,None]*T)-V.T@V
    return V,(outside+outside.T)/2,r[:,None]*U.T

def make_dat(v,outside,half,p,m):
    q=np.r_[np.arange(p),p+m]
    return dict(n=NROW,p=p,k=len(v),U=v[:,q],outside=outside[np.ix_(q,q)],half=half)

def details(d,H,log,names):
    o=A.profile(d,H,log,True)
    p=d["p"];cf=cho_factor(np.eye(d["k"])+sum(s*h for s,h in zip(np.exp(log),H,strict=True)),lower=True)
    T=d["outside"]+d["U"].T@cho_solve(cf,d["U"]);T=(T+T.T)/2
    C=cho_solve(cho_factor(T[:p,:p],lower=True),np.eye(p))*o["sigma"]
    u=np.zeros(p);u[names.index("climate")]=1
    v=np.zeros(p);v[names.index("climate_x_among")]=1
    L=np.stack([u,u+v,v])
    return L@o["beta"],np.sqrt(np.einsum("ij,jk,ik->i",L,C,L)),o["sigma"]

def selftest():
    W.selftest()
    rng=np.random.default_rng(71);n=100;k=10
    i=rng.integers(0,k,n);j=(i+1)%k
    Z=sparse.csr_matrix(np.eye(k)[i]+np.eye(k)[j])
    X=np.column_stack([np.ones(n),rng.normal(size=n),rng.normal(size=n)])
    Y=rng.normal(size=(n,2));w=rng.uniform(.3,2,n);v,o,h=compressed(X,Y,Z,w)
    H=[h@h.T];log=np.array([-.7])
    V=np.diag(1/w)+np.exp(log[0])*(Z@Z.T).toarray()
    for m in range(2):
        q=np.r_[0,1,2,3+m];d=dict(n=n,p=3,k=len(v),U=v[:,q],outside=o[np.ix_(q,q)],half=h)
        a=A.profile(d,H,log,True);b=np.linalg.solve(X.T@np.linalg.solve(V,X),X.T@np.linalg.solve(V,Y[:,m]))
        np.testing.assert_allclose(a["beta"],b,atol=1e-9)
        s,_,_=details(d,H,log,["intercept","climate","climate_x_among"])
        np.testing.assert_allclose(s,[b[1],b[1]+b[2],b[2]],atol=1e-9)
    print("PASS weighted arbitrary-graph GLS and common-unit interaction contrast",flush=True)

def run(source,receipt,out):
    global NROW
    selftest()
    d,prov=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    ids,sel,counts,omega=collect(d)
    raw=pd.read_csv(source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(D.S.MAP);keys=list(d.groupby("accepted_key",sort=True).groups)
    lab=D.resolve(raw,keys,dict(zip(table.species,table.scheme+":"+table.section)))[ids]
    z=build_regions(sel,omega);i,j,B,group,base,C,nuis,U=pair_design(z)
    # Numerical audit includes both types, independently of outcomes.
    rng=np.random.default_rng(SEED+1);errors=[];qa=[]
    for b in (0,1):
        s=np.flatnonzero((B==b)&np.array([len(z["src"][a][0])<=64 and len(z["src"][c][0])<=64 for a,c in zip(i,j)]))
        for q in rng.choice(s,min(256,len(s)),replace=False):
            x,u=z["src"][i[q]];y,v=z["src"][j[q]]
            def kg(x,y,u,v):return float(u@np.exp(-cdist(x,y,"sqeuclidean")/(4*W.H**2))@v)
            errors.append(C[q]-kg(x,y,u,v)/np.sqrt(kg(x,x,u,u)*kg(y,y,v,v)))
        qa.append(float(np.abs(z["C1"][i[B==b],j[B==b]]-z["C2"][i[B==b],j[B==b]]).mean()))
    assert len(errors)>=30 and np.sqrt(np.mean(np.square(errors)))<=.03 and max(qa)<=.03
    mask,w,diag=overlap(B,base,C,nuis,U)
    support=[]
    for b in (0,1):
        q=B==b;u=q&mask;ti=z["g"][i[u]];tj=z["g"][j[u]]
        mass=np.bincount(np.r_[ti,tj],weights=np.r_[w[u],w[u]],minlength=len(ids))
        eff=float(mass.sum()**2/(mass@mass)) if mass@mass>0 else 0.
        support.append(dict(level="within" if b==0 else "among",candidate_pairs=int(q.sum()),
            common_pairs=int(u.sum()),candidate_groups=len(np.unique(group[q])),
            common_groups=len(np.unique(group[u])),common_taxa=int((mass>0).sum()),effective_taxa=eff,
            pair_ess=diag.get("pair_ess",[0,0])[b],retained_base_mass=diag["retained"][b]))
    gate=diag["gate"] and min(r["common_taxa"] for r in support)>=20 and min(r["effective_taxa"] for r in support)>=10
    counts.update(selected_anchors=len(z["g"]),selected_unique_records=z["records"],mapped_taxa=int((lab!="unmapped").sum()))
    diag.update(gate=bool(gate),qmc_rmse=float(np.sqrt(np.mean(np.square(errors)))),qmc_exact_pairs=len(errors),bank_mean_abs=qa)
    print("DESIGN",json.dumps(diag),flush=True)
    rows=[];components=[];deletions=[]
    if gate:
        use=mask&(w>0);i,j,B,C,nuis,w=[a[use] for a in (i,j,B,C,nuis,w)]
        NROW=len(i);w=w/w.mean()
        X,names,drop,Z,K,ks=make_design(z,i,j,B,C,nuis,w,lab);p=X.shape[1]
        Y=np.array([D.trait_pair(z["hdr"][a],z["hdr"][b])[:2] for a,b in zip(i,j,strict=True)])
        v,o,h=compressed(X,Y,Z,w);H=[h@a@h.T for a in K]
        fits=[]
        for m,metric in enumerate(METRICS):
            dat=make_dat(v,o,h,p,m)
            log,fd=W.opt(lambda l:A.profile(dat,H,l),len(K));point,se,sig=details(dat,H,log,names)
            fits.append((log,fd,point,se))
            for k0,ratio in zip(ks,np.exp(log)):components.append(dict(metric=metric,component=k0,ratio=ratio,variance=ratio*sig,**fd))
            print("MODEL",metric,point.tolist(),fd,flush=True)
        # Fixed-variance, fixed-support block-deletion sensitivity. Keep original
        # overlap weights, feature scales and kernels; re-estimate fixed effects.
        blocks=np.array(["section:"+a if a!="unmapped" else "taxon:"+str(k) for k,a in enumerate(lab)])
        ti,tj=z["g"][i],z["g"][j];groups=np.unique(blocks)
        for q,s in enumerate(groups):
            keep=(blocks[ti]!=s)&(blocks[tj]!=s)
            try:
                assert len(np.unique(B[keep]))==2
                # A deterministic rank screen on deletions, retaining both focal terms.
                X1,n1,_=A.rank_design(X[keep],names)
                assert "climate" in n1 and "climate_x_among" in n1
                vv,oo,hh=compressed(X1,Y[keep],Z[keep],w[keep]);HH=[hh@a@hh.T for a in K]
                pp=X1.shape[1]
                for m,metric in enumerate(METRICS):
                    q0=np.r_[np.arange(pp),pp+m];dd=dict(n=int(keep.sum()),p=pp,k=len(vv),U=vv[:,q0],outside=oo[np.ix_(q0,q0)],half=hh)
                    value,_,_=details(dd,HH,fits[m][0],n1)
                    deletions.extend(dict(metric=metric,block=q,term=t,estimate=float(b)) for t,b in zip(("within","among","among_minus_within"),value))
            except (ValueError,AssertionError,np.linalg.LinAlgError):pass
            if (q+1)%5==0:print("BLOCK_DELETE",q+1,len(groups),flush=True)
        dt=pd.DataFrame(deletions,columns=["metric","block","term","estimate"])
        for m,metric in enumerate(METRICS):
            log,fd,point,se=fits[m]
            for t,b,s in zip(("within","among","among_minus_within"),point,se):
                q=dt[(dt.metric==metric)&(dt.term==t)].estimate.to_numpy()
                lo=hi=np.nan
                if fd["gate"] and len(q)==len(groups) and len(q)>=8:
                    sd=np.sqrt((len(q)-1)/len(q)*np.sum((q-q.mean())**2))
                    ci=student_t.ppf(.975,len(q)-1)*sd;lo=b-ci;hi=b+ci
                # 0.1 affinity change *100 probability points = 10 * raw slope.
                rows.append(dict(metric=metric,term=t,beta=float(b),pp_per_point1=float(10*b),
                    model_lo=float(b-1.96*s) if fd["gate"] else np.nan,model_hi=float(b+1.96*s) if fd["gate"] else np.nan,
                    block_lo=lo,block_hi=hi,valid_deletions=len(q),planned_deletions=len(groups),**fd))
        diag["fixed_columns"]=names;diag["dropped_nuisance"]=drop
    else:
        for metric in METRICS:
            for term in ("within","among","among_minus_within"):rows.append(dict(metric=metric,term=term,status="common_support_failed"))
    out.mkdir(parents=True,exist_ok=False)
    for name,rr in (("attrition",[counts]),("support",support),("contrasts",rows),("components",components),("deletions",deletions)):
        tab=pd.DataFrame(rr)
        if tab.empty:tab=pd.DataFrame(columns=["status"])
        tab.to_csv(out/(name+".csv"),index=False)
        if name not in ("deletions",):print(name.upper()+"_BEGIN\n"+tab.to_csv(index=False)+name.upper()+"_END",flush=True)
    rec=dict(status="R1_UNIFIED_HIERARCHY_COMPLETE" if gate else "R1_UNIFIED_COMMON_SUPPORT_FAILED",
        records=len(d),candidate_taxa=242,original_roster=78,source=prov,design=diag,
        anchor_cap=CAP,cross_pair_cap=CROSS,aggregate_only=True,
        interpretation="One common-unit regional comparison; weighted Gaussian working covariance; fixed variance and design delete-block sensitivity, not calibrated inference or independent replication. No global molecular tree.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("RECEIPT",json.dumps(rec),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.receipt,a.out)
