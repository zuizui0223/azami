"""Continuous native empirical marks: one fixed sensitivity to PR225 Gaussian.
Only aggregate scores, support and HDR diagnostics leave runner.
"""
import argparse,json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from analysis.v5 import part2_continuous_marked_sdm_hypervolume as P

B,A,W=P.B,P.A,P.W
OUT=P.ROOT/"part2_empirical_marked_sdm_sensitivity"
H=.5
RMS=.9/np.sqrt(3.)
MAX_AXIS=1.
MIN_DONORS=20
MIN_CELLS=3
MIN_USERS=8
MIN_ESS=10.
SEED=20261210
D=P.DOMAINS

class Library:
    def __init__(self,x,y,w,cell,user):
        self.x=np.asarray(x,float);self.y=np.asarray(y,float)
        self.w=P.norm(w);self.lw=np.log(self.w)
        self.cell=np.asarray(cell);self.user=np.asarray(user)
        assert self.x.shape==(len(self.w),5) and self.y.shape==(len(self.w),3)
        assert np.isfinite(self.x).all() and np.isfinite(self.y).all()
        self.tree=cKDTree(self.x)
        self.mean=self.w@self.y
        self.const=3*np.log(H*np.sqrt(2*np.pi))
    def donors(self,q,ix=None):
        if ix is None:ix=self.tree.query_ball_point(q,RMS*np.sqrt(5)+1e-10)
        ix=np.asarray(ix,int)
        if len(ix)<MIN_DONORS:return None
        dx=self.x[ix]-q
        d2=np.sum(dx*dx,axis=1)
        good=(d2<=5*RMS**2+1e-10)&(np.max(np.abs(dx),axis=1)<=MAX_AXIS+1e-10)
        ix=ix[good];d2=d2[good]
        if len(ix)<MIN_DONORS or len(np.unique(self.cell[ix]))<MIN_CELLS or len(np.unique(self.user[ix]))<MIN_USERS:return None
        lw=self.lw[ix]-d2/(2*H**2);lw-=logsumexp(lw)
        w=np.exp(lw)
        if P.ess(w)<MIN_ESS:return None
        assert abs(w.sum()-1)<1e-10
        return ix,lw,w
    def score(self,x,y):
        x=np.asarray(x);y=np.asarray(y)
        # Unconditional score and MSE always defined; conditional missing if unsupported.
        out=np.full((len(x),5),np.nan)
        out[:,1]=np.mean((y-self.mean)**2,axis=1)
        for j in range(0,len(x),96):
            k=min(j+96,len(x))
            z=-cdist(y[j:k],self.y,"sqeuclidean")/(2*H**2)-self.const
            out[j:k,0]=logsumexp(z+self.lw,axis=1)
            near=self.tree.query_ball_point(x[j:k],RMS*np.sqrt(5)+1e-10)
            for t,i0 in enumerate(near):
                i=j+t
                d=self.donors(x[i],i0)
                if d is None:continue
                ix,lw,w=d
                out[i,2]=logsumexp(z[t,ix]+lw)
                out[i,3]=np.mean((y[i]-w@self.y[ix])**2)
                out[i,4]=P.ess(w)
        assert np.isfinite(out[:,:2]).all()
        assert np.all(np.isfinite(out[:,2:]).all(1)==np.isfinite(out[:,2]))
        return out
    def simulate_centers(self,x,rng):
        ind=self.y[rng.choice(len(self.y),size=len(x),p=self.w)]
        con=np.empty_like(ind)
        for j,q in enumerate(x):
            d=self.donors(q);assert d is not None
            i,_,w=d;con[j]=self.y[rng.choice(i,p=w)]
        return ind,con

def target_gate(f):
    return len(f)>=20 and f.user_id.nunique()>=8 and len(np.unique(A.cellid(f.latitude,f.longitude,1)))>=3

def evaluate(sp,occ,marks,bg):
    ob=B.R.block(occ);mb=B.R.block(marks);bb=B.R.block(bg)
    folds=W.folds(occ[["latitude","longitude"]].to_numpy(float))
    mapping={int(k):int(folds[ob==k][0]) for k in np.unique(ob)}
    assert all(len(np.unique(folds[ob==k]))==1 for k in mapping)
    mf=np.array([mapping[int(k)] for k in mb])
    user=marks.user_id.astype(str).to_numpy()
    mh=B.E.obs_fold(user);rg=marks.range_state.to_numpy();brg=bg._range.to_numpy()
    cells=A.cellid(marks.latitude,marks.longitude,1)
    x=marks[P.CLIMATE].to_numpy(float);y=marks[P.TRAITS].to_numpy(float)
    scores=[];support=[];hvs=[];diag=[]
    for k in range(W.NFOLD):
        for half in (0,1):
            tr=np.flatnonzero((rg=="native")&(mf!=k)&(mh!=half))
            assert len(tr)>=100
            w=P.rw(marks.iloc[tr]);xm,xs=P.scale(x[tr],w);ym,ys=P.scale(y[tr],w)
            xz=(x-xm)/xs;yz=(y-ym)/ys
            lib=Library(xz[tr],yz[tr],w,cells[tr],user[tr])
            diag.append(dict(species=sp,fold=k,half=half,training_records=len(tr),training_observers=len(np.unique(user[tr])),
                             training_cells=len(np.unique(cells[tr])),training_ess=P.ess(w)))
            for r in D:
                tar=np.flatnonzero((rg==r)&(mf==k)&(mh==half))
                assert not set(user[tr])&set(user[tar]) and not set(mb[tr])&set(mb[tar])
                s=lib.score(xz[tar],yz[tar]);ok=np.isfinite(s[:,2])
                eligible=post=before=nb=ns=0;mass=[];keep=[]
                def add(block,kind,metric,value):
                    scores.append(dict(species=sp,range=r,kind=kind,metric=metric,block=int(block),value=float(value)))
                for bl in np.unique(mb[tar]):
                    j=np.flatnonzero(mb[tar]==bl);ix=tar[j]
                    if not P.gate(marks.iloc[ix],bg.loc[(brg==r)&(bb==bl)]):continue
                    nb+=1;eligible+=len(j)
                    ww=P.rw(marks.iloc[ix])
                    add(bl,"all_eligible","constant_log_density",ww@s[j,0])
                    q=j[ok[j]];i=tar[q];before+=len(i);mass.append(float(ww@ok[j]))
                    add(bl,"support","supported_mass",mass[-1])
                    if not target_gate(marks.iloc[i]):continue
                    post+=len(i);ns+=1;keep.append(i)
                    wq=P.rw(marks.iloc[i]);v=wq@s[q]
                    for z,name in enumerate(("constant_log_density","constant_mse","conditional_log_density","conditional_mse","donor_ess")):
                        add(bl,"same_support",name,v[z])
                    add(bl,"comparison","log_density_gain",v[2]-v[0])
                    add(bl,"comparison","mse_gain",v[1]-v[3])
                support.append(dict(species=sp,range=r,fold=k,half=half,targets=len(tar),eligible_targets=eligible,
                    supported_before_target_gate=before,supported_after_target_gate=post,eligible_blocks=nb,supported_blocks=ns,
                    mean_pre_gate_support_mass=float(np.mean(mass)) if mass else None))
                if not keep:continue
                i=np.concatenate(keep);ww=P.blockweights(marks.iloc[i],mb[i])
                for rep in (0,1):
                    rng=np.random.default_rng(np.random.SeedSequence([SEED,k,half,D.index(r),rep]))
                    q=i[P.systematic(ww,P.CENTERS,rng)]
                    n,c=lib.simulate_centers(xz[q],rng)
                    assert np.isfinite(n).all() and np.isfinite(c).all()
                    observed=np.column_stack([xz[q],yz[q]])
                    null=np.column_stack([xz[q],n]);cond=np.column_stack([xz[q],c])
                    np.testing.assert_array_equal(null[:,:5],observed[:,:5])
                    np.testing.assert_array_equal(cond[:,:5],observed[:,:5])
                    for space,sl in (("trait",slice(5,8)),("joint",slice(0,8))):
                        for model,a in (("constant",null),("conditional",cond)):
                            v=P.compare_hdr(a[:,sl],observed[:,sl],rng)
                            hvs.append(dict(species=sp,range=r,fold=k,half=half,rep=rep,space=space,model=model,
                                            blocks=ns,records=len(i),**v))
                print(sp,r,k,half,"supported blocks",ns,flush=True)
    d=pd.DataFrame(hvs);diff=[]
    if not d.empty:
        keys=["species","range","fold","half","space","model"]
        for col in ("reference_volume","comparison_volume","intersection_volume","jaccard","density_overlap"):
            g=d.groupby(keys)[col];d[col+"_rep_relative_difference"]=(g.transform("max")-g.transform("min"))/np.maximum(g.transform("mean"),1e-12)
        d["mc_status"]=np.where((d.reference_volume_ess>=100)&(d.comparison_volume_ess>=100)&(d.union_ess>=100)&
            (d.reference_volume_rep_relative_difference<=.2)&(d.comparison_volume_rep_relative_difference<=.2)&
            (d.jaccard_rep_relative_difference<=.2)&(d.density_overlap_rep_relative_difference<=.2)&
            (abs(d.reference_hdr_mass-.95)<=.03)&(abs(d.comparison_hdr_mass-.95)<=.03),"pilot_mc_stable","mc_unstable")
        for key,g in d.groupby(["species","range","fold","half","rep","space"]):
            a=g.set_index("model");assert set(a.index)=={"constant","conditional"}
            diff.append(dict(zip(["species","range","fold","half","rep","space"],key),
                density_overlap_gain=float(a.loc["conditional","density_overlap"]-a.loc["constant","density_overlap"]),
                jaccard_gain=float(a.loc["conditional","jaccard"]-a.loc["constant","jaccard"]),
                both_stable=bool((a.mc_status=="pilot_mc_stable").all())))
    return P.aggregate_scores(scores),support,d,diff,diag

def self_test():
    rng=np.random.default_rng(91)
    x=rng.normal(size=(1600,5));y=x[:,:3]+.15*rng.normal(size=(len(x),3))
    lib=Library(x,y,np.ones(len(x)),np.arange(len(x))%30,np.arange(len(x)))
    q=rng.normal(size=(180,5))*.5;t=q[:,:3]+.15*rng.normal(size=(len(q),3))
    z=lib.score(q,t);ok=np.isfinite(z[:,2]);assert ok.sum()>100
    assert np.mean(z[ok,2]-z[ok,0])>.5
    assert np.mean(z[ok,1]-z[ok,3])>.1
    assert lib.donors(np.full(5,20.)) is None
    y=rng.normal(size=(len(x),3));lib=Library(x,y,np.ones(len(x)),np.arange(len(x))%30,np.arange(len(x)))
    t=rng.normal(size=(len(q),3));z=lib.score(q,t);ok=np.isfinite(z[:,2])
    assert np.mean(z[ok,2]-z[ok,0])<.1
    # Independent brute-force check of KDE weighting and normalized support.
    ix,lw,w=lib.donors(q[0]) or lib.donors(q[np.flatnonzero(ok)[0]])
    np.testing.assert_allclose(np.exp(lw),w);assert abs(w.sum()-1)<1e-12
    q1=q[ok][:40];a,b=lib.simulate_centers(q1,rng)
    assert all(np.any(np.all(y==row,axis=1)) for row in np.vstack([a,b]))
    print("empirical mixture: known signal, independent null, support and observed-center checks passed",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--species",choices=["arvense","vulgare"])
    args=ap.parse_args()
    if args.self_test:self_test();return
    if not args.species:ap.error("--species required")
    sp="Cirsium "+args.species;occ,marks,bg=P.load(sp)
    s,c,h,d,g=evaluate(sp,occ,marks,bg)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,value in (("scores",s),("support",c),("hypervolume",h),("paired_geometry",d),("fit_diagnostics",g)):
        pd.DataFrame(value).to_csv(OUT/(name+".csv"),index=False)
    summary=dict(species=sp,source_marks={r:int((marks.range_state==r).sum()) for r in D},
        score_rows=len(s),support_rows=len(c),hypervolume_rows=len(h),paired_geometry_rows=len(d),
        mc_stable_rows=int((h.mc_status=="pilot_mc_stable").sum()) if not h.empty else 0,
        scope="conditional empirical record-mark density, fixed annual climate support; not fitness or genetic adaptation")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)
if __name__=="__main__":main()
