"""Annual record-only joint frequency / conditional probability, existing aggregates."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA="a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"
KEY=["species","comparison","scale","region","continent"]
TRAITS=("chroma","angle","outline")
CATS=("low","middle","high")
TOL=1e-9

def close(x,y):np.testing.assert_allclose(x,y,rtol=0,atol=TOL)
def prob(a,b):return float(a/b) if b>TOL else np.nan

def triplet(lo,hi,mass):
    v=np.array([lo,mass-lo-hi,hi],float)
    assert np.isfinite(v).all() and np.min(v)>=-TOL and np.max(v)<=mass+TOL
    return np.maximum(v,0)

def ratio_bounds(sl,su,xl,xu):
    if su+xu<=TOL:return np.nan,np.nan
    # If a zero denominator is attainable, report extrema conditional on positive mass.
    lo=xl/(xl+su) if xl+su>TOL else (1. if xu>TOL and su<=TOL else 0.)
    hi=xu/(xu+sl) if xu+sl>TOL else (0. if su>TOL and xu<=TOL else 1.)
    assert -TOL<=lo<=hi+TOL and hi<=1+TOL
    return lo,hi

def bound3(low,high,total,supported):
    # Binary lower bounds are represented mass; residual mass has unknown class.
    assert -TOL<=supported<=total+TOL
    l=triplet(low,high,supported)
    u=np.minimum(total,l+max(0,total-supported))
    return l,u

def selftest():
    s=triplet(.05,.1,.4);x=triplet(.15,.1,.6)
    close(s.sum(),.4);close(x.sum(),.6)
    close((s+x).sum(),1.)
    close(.6*prob(x[0],.6),x[0])
    close(prob(x[0],s[0]+x[0]),.75)
    l,u=bound3(.1,.15,.6,.5)
    close(l,[.1,.25,.15]);close(u,[.2,.35,.25])
    for sl,su,xl,xu in [(0,.2,.1,.3),(.1,.2,0,0),(0,0,0,.2),(.1,.4,.2,.5)]:
        a,b=ratio_bounds(sl,su,xl,xu)
        for s0 in np.linspace(sl,su,10):
            for x0 in np.linspace(xl,xu,10):
                if s0+x0>TOL:assert a-TOL<=x0/(s0+x0)<=b+TOL
    print("PASS category complements, Bayes identity, unknown-mass bounds and reverse probability ratios",flush=True)

def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None and len(z.namelist())==6
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE" and r["source"]==161089 and r["groups"]==215
        d=pd.read_csv(z.open("effects.csv"),dtype={"region":str,"continent":str})
    assert len(d)==61920
    q=d.loc[d.weight.eq("record")&d.domain.eq("annual3")&d.floor.eq("represented")].copy()
    assert len(q)==215*6*4 and not q.duplicated(KEY+["endpoint","functional"]).any()
    rows=[]
    for key,g in q.groupby(KEY,sort=True):
        meta=dict(zip(KEY,key))
        alpha=float(g.alpha.iloc[0]);close(g.alpha,alpha)
        assert -TOL<=alpha<=1+TOL
        for trait in TRAITS:
            l=g.loc[g.endpoint.eq("low_"+trait)].set_index("functional")
            h=g.loc[g.endpoint.eq("high_"+trait)].set_index("functional")
            assert len(l)==len(h)==4
            def f(k):return l.at["full",k],h.at["full",k]
            nt=triplet(*f("reference_full"),1)
            ns=triplet(*f("reference_shared_mass"),alpha)
            nx=nt-ns
            it=triplet(*f("target_full"),1)
            ss=triplet(*f("target_shared_mass"),alpha)
            xx=triplet(*f("target_excess_mass"),1-alpha)
            close(ss+xx,it);close(nx.sum(),1-alpha)
            assert np.min(nx)>=-TOL
            nx=np.maximum(nx,0)
            # Native-conditional transport on recipient climates: derive middle
            # exactly from supported component mass and the two represented tails.
            bl={}
            for func,component,mass in (("shared_mass","shared",alpha),("excess_mass","excess",1-alpha)):
                supp="supported_"+component+"_mass"
                covered=float(l.at[func,supp]);close(covered,h.at[func,supp])
                lo,hi=bound3(float(l.at[func,"predicted_lower"]),float(h.at[func,"predicted_lower"]),mass,covered)
                close(hi[[0,2]],[l.at[func,"predicted_upper"],h.at[func,"predicted_upper"]])
                bl[component]=(lo,hi)
            for j,cat in enumerate(CATS):
                row=dict(**meta,trait=trait,category=cat,shared_climate_mass=alpha)
                for arm,total,s,x in (("native",nt,ns,nx),("introduced",it,ss,xx)):
                    a,b,c=map(float,(total[j],s[j],x[j]))
                    close(a,b+c)
                    p=prob(c,a)
                    if a>TOL and 1-alpha>TOL:
                        close(p,prob(c,1-alpha)*(1-alpha)/a)
                    row.update({arm+"_frequency":a,arm+"_joint_shared":b,arm+"_joint_excess":c,
                      arm+"_frequency_given_shared":prob(b,alpha),arm+"_frequency_given_excess":prob(c,1-alpha),
                      arm+"_excess_given_trait":p,arm+"_excess_enrichment":prob(p,1-alpha) if np.isfinite(p) else np.nan})
                delta=float(it[j]-nt[j]);ds=float(ss[j]-ns[j]);dx=float(xx[j]-nx[j])
                close(delta,ds+dx)
                sl,su=bl["shared"][0][j],bl["shared"][1][j];xl,xu=bl["excess"][0][j],bl["excess"][1][j]
                rlo,rhi=ratio_bounds(sl,su,xl,xu)
                row.update(frequency_delta=delta,shared_contribution=ds,excess_contribution=dx,
                   shared_conditional_delta=prob(ds,alpha),excess_conditional_delta=prob(dx,1-alpha),
                   introduced_excess_minus_shared=prob(xx[j],1-alpha)-prob(ss[j],alpha),
                   transported_frequency_lower=sl+xl,transported_frequency_upper=su+xu,
                   transported_excess_given_trait_lower=rlo,transported_excess_given_trait_upper=rhi)
                rows.append(row)
    a=pd.DataFrame(rows)
    assert len(a)==215*9 and not a.duplicated(KEY+["trait","category"]).any()
    for _,g in a.groupby(KEY+["trait"]):
        close(g.native_frequency.sum(),1);close(g.introduced_frequency.sum(),1)
        close(g.frequency_delta.sum(),0)
        close(g.shared_contribution.sum(),0);close(g.excess_contribution.sum(),0)
    sums=[]
    for k,g in a.groupby(["species","comparison","scale","trait","category"],sort=True):
        row=dict(zip(["species","comparison","scale","trait","category"],k),groups=len(g))
        for c in a.select_dtypes(include=np.number):
            row[c]=float(g[c].mean()) if g[c].notna().any() else None
            if g[c].isna().any():row[c+"_valid_groups"]=int(g[c].notna().sum())
        row.update(frequency_increases=int((g.frequency_delta>TOL).sum()),frequency_decreases=int((g.frequency_delta<-TOL).sum()),
                   excess_enrichment_count=int((g.introduced_excess_enrichment>1+TOL).sum()),
                   excess_depletion_count=int((g.introduced_excess_enrichment<1-TOL).sum()))
        sums.append(row)
    b=pd.DataFrame(sums)
    out.mkdir(parents=True,exist_ok=False)
    a.to_csv(out/"probabilities.csv",index=False);b.to_csv(out/"summary.csv",index=False)
    rec=dict(status="COMPLETE",source_sha256=SHA,source_records=161089,groups=215,rows=len(a),summary_rows=len(b),
       annual_only=True,record_only=True,aggregate_only=True,no_new_fit=True,no_sampling_intervals=True,
       source_eligibility_inherited=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("FREQ_PROB_RECEIPT",json.dumps(rec),flush=True)
    cols=["species","comparison","scale","trait","category","groups","shared_climate_mass","native_frequency","introduced_frequency",
          "native_frequency_given_shared","native_frequency_given_excess","introduced_frequency_given_shared","introduced_frequency_given_excess",
          "native_excess_given_trait","introduced_excess_given_trait","introduced_excess_enrichment","frequency_delta",
          "shared_contribution","excess_contribution","shared_conditional_delta","excess_conditional_delta",
          "introduced_excess_minus_shared","frequency_increases","frequency_decreases","excess_enrichment_count","excess_depletion_count",
          "transported_frequency_lower","transported_frequency_upper","transported_excess_given_trait_lower","transported_excess_given_trait_upper"]
    for _,row in b.loc[(b.scale.eq("all")&b.comparison.eq("introduced_vs_native"))|b.scale.eq("TDWG3"),cols].iterrows():
        print("FREQ_PROB_SUMMARY",row.to_json(),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--archive",type=Path);p.add_argument("--out",type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:main(a.archive,a.out)
