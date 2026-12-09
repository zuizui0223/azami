"""V18 Part II: same frozen contrasts, separate trait-space geometry from density.
Only authenticated archived numerical inputs; no raw data export or model selection.
"""
import argparse,json,tempfile,subprocess,zipfile
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from statsmodels.stats.multitest import multipletests
from v154_replay_gate import CONFIG,sha,download,py,FROZEN
from analysis.v5 import phenotype_continuous_enrichment as N
from analysis.v5.part2_direct_marginal import resample_block_weights
from analysis.v5.phenotype_redistribution import weighted_quantile
H=.5;Q=.95;STEPS=(.25,.5);B=199;SEED=20261209
SPS=("Cirsium arvense","Cirsium vulgare")
LABELS=("range","native_core95","density_surplus")
PAIRS=((457,30,183),(338,146,316))
CREF="manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv"

def restore(kind,frozen,tmp):
    ident,digest,inner,_,status=CONFIG[kind]
    arc=tmp/(kind+".zip");download(frozen,ident,arc,digest)
    sealed=tmp/(kind+".zip.aesgcm")
    with zipfile.ZipFile(arc) as z:
        assert z.testzip() is None
        names=[p for p in z.namelist() if Path(p).name==sealed.name]
        assert len(names)==1;sealed.write_bytes(z.read(names[0]))
    assert sha(sealed)==inner
    dest=tmp/(kind+"_opened")
    py(frozen,"v143_archive_inputs","open",kind,"--source",sealed,"--output",dest)
    m=json.loads((dest/"MANIFEST.json").read_text());assert m["replay_status"]==status
    return dest

class Grid:
    def __init__(self,z,step):
        assert z.ndim==2 and z.shape[1]==3 and np.isfinite(z).all()
        self.step=step;self.sigma=H/step
        u=z/step;b=np.floor(u).astype(np.int64);f=u-b
        pad=int(np.ceil(4*self.sigma))+1
        lo=b.min(0)-pad;hi=b.max(0)+pad+2
        self.shape=tuple(hi-lo);self.size=int(np.prod(self.shape,dtype=np.int64))
        assert self.size<=30000000
        ix=[];w=[]
        for off in product((0,1),repeat=3):
            o=np.array(off);idx=b+o-lo
            ix.append(np.ravel_multi_index(idx.T,self.shape))
            w.append(np.prod(np.where(o,f,1-f),axis=1))
        self.ix=np.stack(ix);self.w=np.stack(w)
        np.testing.assert_allclose(self.w.sum(0),1.,atol=1e-12)
    def density(self,weights,normalize=True):
        total=float(np.sum(weights))
        assert total>0 and np.isfinite(weights).all() and (weights>=0).all()
        v=np.bincount(self.ix.ravel(),weights=(self.w*weights[None,:]).ravel(),minlength=self.size)
        a=gaussian_filter(v.reshape(self.shape),self.sigma,mode="constant",truncate=4.).ravel()
        np.testing.assert_allclose(a.sum(),total,rtol=1e-10,atol=1e-10)
        return a/total if normalize else a

def hdr(p):
    v=np.sort(p)[::-1]
    th=v[min(np.searchsorted(np.cumsum(v),Q),len(v)-1)]
    assert th>0
    m=p>=th
    assert p[m].sum()>=Q-1e-10
    return m

def metrics(a,b,step):
    ma,mb=hdr(a),hdr(b);both=ma&mb;union=ma|mb
    va=ma.sum();vb=mb.sum();i=both.sum()
    pa=float(a[both].sum());pb=float(b[both].sum())
    d=.5*abs(a-b);tv=float(d.sum());over=float(np.minimum(a,b).sum())
    inner=float(d[both].sum());outer=float(d[ma^mb].sum());tail=float(d[~union].sum())
    np.testing.assert_allclose(tv+over,1,atol=1e-9)
    np.testing.assert_allclose(inner+outer+tail,tv,atol=1e-9)
    return dict(jaccard=float(i/union.sum()),comparison_shared=float(i/vb),
        reference_shared=float(i/va),volume_ratio=float(vb/va),reference_volume=float(va*step**3),
        comparison_volume=float(vb*step**3),density_overlap=over,total_variation=tv,
        reference_mass_in_shared=pa,comparison_mass_in_shared=pb,tv_shared_hdr=inner,
        tv_exclusive_hdr=outer,tv_outside_both=tail,
        shared_fraction_of_tv=inner/tv if tv>1e-12 else np.nan,
        conditional_density_overlap_shared=float(np.minimum(a[both]/pa,b[both]/pb).sum()) if min(pa,pb)>0 else np.nan)

def selftest():
    z=np.array([[0.,0.,0.],[0.,0.,0.],[12.,12.,12.]])
    g=Grid(z,.25);a=g.density(np.array([1.,1.,0.]));b=g.density(np.array([0.,0.,1.]))
    x=metrics(a,a,.25);np.testing.assert_allclose([x["jaccard"],x["density_overlap"],x["total_variation"]],[1,1,0],atol=1e-10)
    x=metrics(a,b,.25);np.testing.assert_allclose([x["jaccard"],x["density_overlap"],x["total_variation"]],[0,0,1],atol=1e-10)
    print("PASS density, HDR and disjoint/identical identities",flush=True)

def read_curve(root,sp,label,npairs):
    p=root/"work/v143_curve_private"/(sp.split()[-1]+"_"+label+".npz")
    with np.load(p,allow_pickle=False) as f:d={k:f[k] for k in f.files}
    required={"f","p","y","w","gn","gi","center","scale","qq"}
    assert set(d)==(required if label=="range" else required|{"old"})
    assert all(np.isfinite(v).all() for v in d.values())
    z=d["f"][:,:3];np.testing.assert_allclose(d["f"][:,3:],z*z,atol=1e-12,rtol=1e-10)
    ix=d["p"].astype(int);y=d["y"].astype(int);w=d["w"]
    assert d["gn"].shape==d["gi"].shape==(npairs,) and set(y)=={0,1}
    assert ix.min()==0 and ix.max()==npairs-1 and (w>0).all()
    for arm in (0,1):
        np.testing.assert_allclose(np.bincount(ix[y==arm],weights=w[y==arm],minlength=npairs),1,atol=1e-10)
    if label!="range":np.testing.assert_array_equal(d["gn"],d["gi"])
    return d,z,ix,y,w

def original_check(d,z,y,w,sp,label,ref):
    j=N.NAMES.index("chroma")
    x=z[:,j]*d["scale"][j]+d["center"][j]
    if label=="range":
        r=ref[(ref.species==sp)&(ref.contrast=="range_width")].iloc[0]
        qs=[weighted_quantile(x[y==a],w[y==a],[.1,.9]) for a in (0,1)]
        expected=np.array([r.reference_q10,r.reference_q90,r.comparison_q10,r.comparison_q90])
        err=float(np.max(abs(np.ravel(qs)-expected)));assert err<1e-8
        return err
    if label=="native_core95":
        r=ref[(ref.species==sp)&(ref.contrast=="novel_low_chroma")].iloc[0]
        # Frozen rank_codes uses searchsorted(side=right), so equality belongs to upper bin.
        # Report any tie-roundtrip issue instead of selecting a favorable boundary.
        threshold=float(r.reference_native_q20)
        tol=1e-10
        near=abs(x-threshold)<=tol
        # If exact ties survive the standardization round-trip, use the original threshold rule.
        x[near]=threshold
        v=[float(np.average(x[y==a]<threshold,weights=w[y==a])) for a in (0,1)]
        err=float(np.max(abs(np.array(v)-[r.reference,r.comparison])))
        assert (int((y==0).sum()),int((y==1).sum()))==(int(r.reference_records),int(r.comparison_records))
        assert err<1e-8,("historical lower tail mismatch",err,int(near.sum()))
        return err
    return None

def perm_tv(g,ix,y,w,blocks,point):
    ids=np.unique(blocks);n=len(ids);d=[]
    for b in ids:
        k=blocks[ix]==b
        aa=g.density(w*k*(y==0),False);bb=g.density(w*k*(y==1),False)
        d.append((aa-bb)/len(blocks))
    D=np.stack(d)
    np.testing.assert_allclose(.5*abs(D.sum(0)).sum(),point,atol=1e-9)
    rng=np.random.default_rng(SEED+19)
    if n<=10:
        signs=np.array(list(product((1.,-1.),repeat=n)));method="exact"
    else:
        signs=np.vstack([np.ones(n),rng.choice([-1.,1.],size=(999,n))]);method="Monte_Carlo_plus_observed"
    hit=0;vals=[]
    for start in range(0,len(signs),8):
        t=.5*np.abs(signs[start:start+8]@D).sum(1)
        hit+=int(np.sum(t>=point-1e-12));vals.extend(t.tolist())
    return dict(p=float(hit/len(signs)),permutations=len(signs),method=method,null_median=float(np.median(vals)),regions=n)

def curve_results(root,ref):
    rows=[];intervals=[];tests=[];support=[]
    for si,sp in enumerate(SPS):
        for li,label in enumerate(LABELS):
            n=PAIRS[si][li]
            d,z,ix,y,w=read_curve(root,sp,label,n)
            err=original_check(d,z,y,w,sp,label,ref)
            support.append(dict(species=sp,design=label,pairs=n,reference_records=int((y==0).sum()),
                 comparison_records=int((y==1).sum()),reference_regions=len(np.unique(d["gn"])),
                 comparison_regions=len(np.unique(d["gi"])),historical_marginal_error=err,
                 native_support_restricted=label!="range"))
            for step in STEPS:
                g=Grid(z,step)
                def calc(pairw):
                    ww=w*pairw[ix]
                    return metrics(g.density(ww*(y==0)),g.density(ww*(y==1)),step)
                m=calc(np.ones(n))
                meta=dict(species=sp,design=label,representation="original_matched_records",step=step)
                rows.append(dict(**meta,**m))
                if step!=.25:continue
                rng=np.random.default_rng(SEED);draws=[]
                for _ in range(B):
                    pw=resample_block_weights(d["gn"],d["gi"],rng)
                    if pw.sum()==0:continue
                    draws.append(calc(pw))
                assert len(draws)>=.95*B
                f=pd.DataFrame(draws)
                for metric,est in m.items():
                    v=f[metric].dropna().to_numpy()
                    q=np.quantile(v,[.0125,.025,.975,.9875]) if len(v)>=.95*B else [np.nan]*4
                    intervals.append(dict(**meta,metric=metric,estimate=est,lo975=q[0],lo95=q[1],
                              hi95=q[2],hi975=q[3],valid=len(v),resamples=B))
                if label!="range":
                    tests.append(dict(**meta,metric="total_variation",estimate=m["total_variation"],
                                      **perm_tv(g,ix,y,w,d["gn"],m["total_variation"])))
            print("PASS matched",sp,label,"pairs",n,"records",len(z),flush=True)
    t=pd.DataFrame(tests);assert len(t)==4;t["holm4"]=multipletests(t.p,method="holm")[1]
    return pd.DataFrame(rows),pd.DataFrame(intervals),t,pd.DataFrame(support)

def cell_results(root):
    # These source arrays have no pair block membership; keep descriptive.
    f=pd.read_csv(root/"work/submission/private/r_hypervolume_inputs.csv",low_memory=False)
    rows=[]
    for sp in SPS:
        for des,labs in (("native_all",("native","introduced")),("native_novel",("native","novel")),
                         ("matched_native_core95",("analogous","novel")),("matched_density_surplus",("analogous","novel"))):
            sub=f[(f.species==sp)&(f.space=="trait")&(f.design==des)]
            a,b=[sub.loc[sub.group==v,["x1","x2","x3"]].to_numpy(float) for v in labs]
            assert len(a)>0 and len(b)>0
            if des.startswith("matched"):assert len(a)==len(b)
            z=np.vstack([a,b]);y=np.r_[np.zeros(len(a)),np.ones(len(b))]
            for step in STEPS:
                g=Grid(z,step);m=metrics(g.density(y==0),g.density(y==1),step)
                rows.append(dict(species=sp,design=des,representation="untruncated_cell_medians",step=step,
                                 reference_cells=len(a),comparison_cells=len(b),**m))
    return pd.DataFrame(rows)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--frozen",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args();frozen=a.frozen.resolve();out=a.out.resolve()
    assert subprocess.check_output(["git","rev-parse","HEAD"],cwd=frozen,text=True).strip()==FROZEN
    selftest();ref=pd.read_csv(frozen/CREF)
    with tempfile.TemporaryDirectory(prefix="azami-v18-part2-") as tmp:
        tmp=Path(tmp);curves=restore("curves",frozen,tmp);hv=restore("hypervolume",frozen,tmp)
        point,intervals,tests,support=curve_results(curves,ref)
        cells=cell_results(hv)
        out.mkdir(parents=True,exist_ok=True)
        for name,df in (("matched_overlap",point),("matched_intervals",intervals),("novelty_tv_tests",tests),("matched_support",support),("untruncated_cell_overlap",cells)):
            df.to_csv(out/(name+".csv"),index=False)
        for name,df in (("SUPPORT",support),("POINT",point[point.step.eq(.25)]),("INTERVALS",intervals[intervals.metric.isin(["jaccard","density_overlap","shared_fraction_of_tv","conditional_density_overlap_shared","comparison_shared"])]),("TESTS",tests),("CELLS",cells[cells.step.eq(.25)])):
            print(name+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name+"_END",flush=True)
        receipt=dict(status="V18_PART2_MATCHED_DISTRIBUTION_EXTENSION",source_commit=FROZEN,original_matrices_authenticated=True,
            no_raw_exports=True,original_matches_unchanged=True,all_original_results_retained=True,
            novel_records_restricted_to_original_native_support=True,untruncated_cell_medians_descriptive_only=True,
            bandwidth=H,hdr_content=Q,feature_steps=STEPS,bootstrap_draws=B,
            uncertainty="original joint endpoint geographic-block bootstrap; original novelty paired block sign swaps; conditional",
            primary_test="novelty total variation Holm4; no pooled-range exchangeability test",
            part1_R2_unchanged=True,third_reference_not_fit=True)
        (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n");print("PASS",json.dumps(receipt),flush=True)
if __name__=="__main__":main()
