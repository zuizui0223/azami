"""Direct six-explanatory-variable extension of the adopted V14.3 R2."""
import argparse
import gc
import hashlib
import io
import json
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

from analysis.v5 import part1_v143_v18_regional_covariance as C

H, S, B, h = C.H, C.S, C.B, C.h
AXES=tuple(B.AXES)+("rain_x_seasonality",)
TRAITS=C.TRAITS
P=tuple(B.AXES).index("annual_rain")
Q=tuple(B.AXES).index("precipitation_seasonality")
DIAG_CSV="degrees,trait,regional_cells,fitted_gp_scale_km,estimated_nugget,taxon_intercept_variance,taxon_slope_variance,section_intercept_variance,section_slope_variance,spatial_gp_nominal_variance,converged,objective,iterations,evaluations,covariance_evaluations,clusters,start_objective_gap,both_starts_converged,boundaries\n1,angle,7117,156.0881881,0.7592053388,0.1108070837,0.002446401438,7.156753859e-06,0.00113414569,0.03713778664,True,5678.268735,43,574,246,19,0.0009164166301,True,0\n1,chroma,7117,171.2088535,0.588028293,0.3063415506,0.01113625059,7.463033263e-05,8.483571689e-07,0.1004370172,True,4513.695716,24,364,157,19,0.0001849487125,True,0\n1,outline,7117,338.9446713,0.8320583837,0.04438420066,0.0008799443531,0.03777725928,0.0001996530229,0.0133192109,True,6075.023922,17,266,115,19,0.000379748928,True,0\n5,angle,814,46.71543617,0.00474278119,0.2490588043,0.01080163593,3.906439914e-06,7.422156863e-07,0.6587904825,True,597.8035035,32,791,337,9,1.96079669,True,0\n5,chroma,814,610.0422724,0.3520899339,0.3708340433,0.01910657042,8.01237724e-07,0.0008242416447,0.07008701304,True,237.8036082,39,672,289,9,1.098695172e-06,True,0\n5,outline,814,1494.951738,0.9043803827,0.07697087376,0.0302324968,2.510592808e-06,7.520182612e-07,0.06437272756,True,868.326753,21,294,126,9,1.96843505,True,1\n"
COEF_CSV="degrees,trait,axis,beta,original_bootstrap_lo,original_bootstrap_hi,conditional_model_se,conditional_model_lo,conditional_model_hi,residual_spatial_variance,taxon_slope_variance,section_slope_variance,converged\n1,angle,annual_rain,0.1170647486,0.01544384513,0.2202128636,0.05734067629,0.004679088238,0.229450409,0.002844841959,0.000236750658,0.0002063605398,True\n1,angle,mean_temperature,-0.1083018314,-0.3120120667,0.1008593441,0.08005825211,-0.2652131222,0.0486094594,0.005914347967,0.0001971767987,0.0002977989643,True\n1,angle,radiation,-0.1900355819,-0.3178297705,-0.08687222282,0.07806527965,-0.3430407184,-0.03703044531,0.005571970258,0.0002057680564,0.0003164495728,True\n1,angle,temperature_seasonality,-0.06674213455,-0.1929439891,0.05405878461,0.07378046965,-0.2113491978,0.07786492873,0.004957247107,0.0002737252142,0.0002125853807,True\n1,angle,precipitation_seasonality,-0.04716956724,-0.1701427122,0.08901656942,0.05605197151,-0.1570294127,0.06269027818,0.002615109973,0.0002287212593,0.0002979922777,True\n1,chroma,annual_rain,0.02697822499,-0.04067152219,0.1233250261,0.06074478011,-0.09207935627,0.1460358062,0.002612062576,0.001077711373,1.5436063e-07,True\n1,chroma,mean_temperature,-0.0481009772,-0.1832206139,0.1005045088,0.07930689595,-0.203539637,0.1073376826,0.005391793562,0.0008975674256,2.227578771e-07,True\n1,chroma,radiation,-0.09062426421,-0.2416336123,0.01745567,0.07955177388,-0.2465428759,0.0652943475,0.005391572376,0.0009366756427,2.367087985e-07,True\n1,chroma,temperature_seasonality,0.1095706457,-0.05410822774,0.2407120635,0.07680768811,-0.0409696567,0.2601109482,0.004653238888,0.001246023048,1.590168999e-07,True\n1,chroma,precipitation_seasonality,0.2059427094,0.06697797249,0.3476449419,0.05923230491,0.08984952505,0.3220358937,0.002467082251,0.001041160792,2.229024782e-07,True\n1,outline,annual_rain,0.0631162162,-0.02090244476,0.1589752932,0.05550050684,-0.04566277832,0.1718952107,0.002958822239,8.515667189e-05,3.632734835e-05,True\n1,outline,mean_temperature,0.04935466439,-0.08180303826,0.1767589677,0.07957279593,-0.1066051498,0.2053144786,0.006208483465,7.092237926e-05,5.242400862e-05,True\n1,outline,radiation,-0.04643466653,-0.2286851936,0.1216817539,0.0767606777,-0.1968828302,0.1040134972,0.005762481849,7.401256249e-05,5.570722911e-05,True\n1,outline,temperature_seasonality,0.1218246531,-0.03848976865,0.2541236503,0.07284914261,-0.02095704269,0.264606349,0.005171118398,9.845602312e-05,3.742315846e-05,True\n1,outline,precipitation_seasonality,0.04860552935,-0.04224857378,0.1711939179,0.05344370665,-0.05614221087,0.1533532696,0.002721503158,8.226858332e-05,5.245803917e-05,True\n5,angle,annual_rain,0.1828596217,0.02163825298,0.3392622468,0.09294450321,0.000691742818,0.3650275005,0.007090858086,0.001547616293,2.062982067e-07,True\n5,angle,mean_temperature,0.1196655607,-0.09185736874,0.2738473358,0.1263427167,-0.1279616138,0.3672927352,0.01279601095,0.003166157495,3.136218793e-07,True\n5,angle,radiation,-0.04503363381,-0.1773468,0.1131722211,0.1125101517,-0.2655494791,0.1754822114,0.01091278878,0.001745496573,2.48885303e-07,True\n5,angle,temperature_seasonality,0.1759818049,0.04233492565,0.2940784287,0.1046797217,-0.02918667966,0.3811502894,0.008882275469,0.002075384977,1.836986321e-07,True\n5,angle,precipitation_seasonality,-0.01049429647,-0.1689850493,0.2423517154,0.08046006713,-0.1681931302,0.1472045373,0.00454007198,0.001933522581,2.278410093e-07,True\n5,chroma,annual_rain,0.08276464203,-0.01330988092,0.2043510534,0.08714537507,-0.08803715453,0.2535664386,0.004627704209,0.002737514937,0.0002290972507,True\n5,chroma,mean_temperature,-0.158315231,-0.4143658335,0.02699000673,0.1210478921,-0.3955647398,0.07893427786,0.008703824341,0.005600486034,0.0003482817978,True\n5,chroma,radiation,-0.1228547745,-0.3130511531,0.07108679586,0.1039267032,-0.3265473697,0.08083782076,0.007436831529,0.003087537242,0.0002763908596,True\n5,chroma,temperature_seasonality,-0.08910779977,-0.2234815419,0.05728290176,0.09935699139,-0.2838439245,0.105628325,0.005996748354,0.003671063299,0.0002040000844,True\n5,chroma,precipitation_seasonality,0.2262874982,0.04637724452,0.3746836219,0.08315788409,0.06330104032,0.389273956,0.0032420841,0.00342012873,0.0002530208559,True\n5,outline,annual_rain,0.09533229501,-0.129452317,0.2319990477,0.1215774866,-0.1429552001,0.3336197901,0.01044928193,0.004331594301,2.090228239e-07,True\n5,outline,mean_temperature,0.01761135071,-0.2532320086,0.1479238299,0.1645601156,-0.3049205492,0.3401432506,0.01821801488,0.008861699003,3.177639394e-07,True\n5,outline,radiation,-0.05440766341,-0.2514015906,0.1992015187,0.1423180752,-0.3333459651,0.2245306383,0.01536874463,0.004885437716,2.521723756e-07,True\n5,outline,temperature_seasonality,-0.04479778037,-0.395620546,0.1111488682,0.1369358782,-0.3131871697,0.223591609,0.0129424924,0.005808756201,1.861247726e-07,True\n5,outline,precipitation_seasonality,0.1477695154,-0.1055052576,0.3397842912,0.1107550037,-0.06930630301,0.3648453337,0.006854739801,0.005411700195,2.308501461e-07,True\n"
PR263_SHA="c796344983072a297576ba3eaba261b6985cb90fe8fd020c69a8a066b34faf6a"


def augment(x):
    return np.column_stack((x,x[:,P]*x[:,Q]))


def projection6(taxa,check_direct=False):
    rng=np.random.default_rng(20261109)
    sector=np.array([t["sector"] for t in taxa])
    z=[augment(t["x"]) for t in taxa]
    L=[np.zeros((6,len(x))) for x in z]
    directxx=np.zeros((6,6));directxy=np.zeros((6,3))
    success=0;counts=[];represented=set()
    for _ in range(24):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        x=np.stack([v[p] for v,p in zip(z,ix,strict=True)])
        y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
        # Eligibility graph is intentionally still based on the original five axes.
        pairs,support=h.matched_pairs(x0,y,sector,C.THRESH)
        if support["status"]!="qualified":continue
        i,j=pairs["i"],pairs["j"];count=len(i)
        degree=np.bincount(np.r_[i,j],minlength=len(taxa))
        success+=1;counts.append(count);represented.update(np.flatnonzero(degree).tolist())
        for k,p in enumerate(ix):
            L[k][:,p]+=(x[k]-x[k].mean(0)).T*(degree[k]/(8*count))
        if check_direct:
            dx=(x[i,:,None,:]-x[j,None,:,:]).reshape(count,64,6)
            dy=(y[i,:,None,:]-y[j,None,:,:]).reshape(count,64,3)
            dx-=dx.mean(1,keepdims=True);dy-=dy.mean(1,keepdims=True)
            directxx+=np.einsum("nki,nkj->ij",dx,dx)/(64*count)
            directxy+=np.einsum("nki,nkj->ij",dx,dy)/(64*count)
    assert success>=h.MIN_SUCCESSFUL_DRAWS
    A=sum(s@v for s,v in zip(L,z,strict=True))/success;A=(A+A.T)/2
    condition=float(np.linalg.cond(A));assert condition<1e8
    L=[np.linalg.solve(A,s/success) for s in L]
    np.testing.assert_allclose(sum(s@v for s,v in zip(L,z,strict=True)),np.eye(6),atol=1e-10)
    for s in L:np.testing.assert_allclose(s.sum(1),0,atol=1e-10)
    beta=sum(s@t["y"] for s,t in zip(L,taxa,strict=True))
    if check_direct:
        np.testing.assert_allclose(beta,np.linalg.solve(directxx,directxy),atol=1e-10,rtol=1e-9)
    return beta,L,dict(qualified_draws=success,mean_pairs_per_draw=float(np.mean(counts)),
        represented_taxa=len(represented),design_condition=condition)


def covariance(T,L,theta,nugget,seed):
    width=L[0].shape[0]
    ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
    resid=np.zeros((width,width));taxon=np.zeros_like(resid)
    sections=defaultdict(lambda:np.zeros((width,5)))
    for i,(t,s) in enumerate(zip(T,L,strict=True)):
        order=np.random.default_rng(seed+i).permutation(t["n"])
        so=s[:,order];np.testing.assert_allclose(so.sum(1),0,atol=1e-10)
        f=so@t["A"][:,6:11]
        resid+=C.projected_gp(t,so,ratio,scale)
        taxon+=ratios[1]*f@f.T
        if t["group"][0]=="known":sections[t["group"]]+=f
    section=sum((ratios[3]*f@f.T for f in sections.values()),np.zeros_like(resid))
    mats=[nugget*a for a in (resid,taxon,section)]
    cv=sum(mats);cv=(cv+cv.T)/2
    assert np.linalg.eigvalsh(cv).min()>-1e-10
    return cv,mats


def selftest():
    C.selftest()
    rng=np.random.default_rng(411)
    taxa=[dict(x=rng.normal(0,.1,(12,5)),y=rng.normal(size=(12,3)),sector=i%3) for i in range(12)]
    b,L,s=projection6(taxa,True)
    b0,L0,s0=C.projection(taxa,True)
    for k in s0:assert s[k]==s0[k]
    truth=np.arange(18).reshape(6,3)/10
    for t in taxa:t["y"]=augment(t["x"])@truth+rng.normal(size=(1,3))
    np.testing.assert_allclose(projection6(taxa,True)[0],truth,atol=1e-9)
    raw=dict(z=rng.normal(size=(14,6)),geo=rng.uniform([-12,-50],[12,50],(14,2)))
    seed=29;T=H.prepare([raw],np.array(["known"]),seed,13)[0]
    order=np.random.default_rng(seed).permutation(14);p=B.xyz(raw["geo"])[order]
    d=np.linalg.norm(p[:,None,:]-p[None,:,:],axis=2)*H.EARTH
    L=rng.normal(size=(11,14));L-=L.mean(1,keepdims=True)
    cov=np.eye(14)+.7*H.matern(d,800.)
    np.testing.assert_allclose(C.projected_gp(T,L,.7,800.),L@cov@L.T,atol=1e-9)
    print("PASS direct six-column projection, original graph, coefficient recovery, joint 11-row covariance",flush=True)


def interval(b,var,crit):
    se=float(np.sqrt(max(float(var),0)))
    return se,float(b-crit*se),float(b+crit*se)


def load_pr263(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PR263_SHA
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open("coefficients.csv"))
        rec=json.loads(z.read("receipt.json"))
    assert rec["status"]=="PART1_INTERACTION_COMPLETE" and len(d)==156
    d=d[d.model.isin(["M0_additive","M1_product"])].copy()
    assert len(d)==66
    return d.set_index(["degrees","model","axis","trait"])


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","prior","out"):ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert all(x is not None for x in (a.source,a.receipt,a.prior,a.out))
    prior=load_pr263(a.prior)
    diag=pd.read_csv(io.StringIO(DIAG_CSV)).set_index(["degrees","trait"])
    coef=pd.read_csv(io.StringIO(COEF_CSV)).set_index(["degrees","trait","axis"])
    assert len(diag)==6 and len(coef)==30
    d,prov=C.load_source(a.source,a.receipt,C.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    rows=[];changes=[];support=[];covrows=[]
    crit=norm.ppf(.975);family=norm.ppf(1-.05/12)
    for deg in (1,5):
        c,_=C.geo_aggregate(d,deg,C.EXTRA);z,_=C.standardise_cells(c,C.EXTRA)
        taxa=h.eligible_taxa(z);keys=[]
        for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
            assert t["taxon"]==str(k);keys.append(k)
            t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
            t["geo"]=g[["latitude","longitude"]].to_numpy()
        assert (len(taxa),len(z),int(c.n_photos.sum()))==C.EXPECTED[deg]
        b0,L0,s0=C.projection(taxa,check_direct=True)
        b1,L1,s1=projection6(taxa,check_direct=True)
        for key in s0:assert s0[key]==s1[key]
        assert s1["qualified_draws"]==24
        lab=C.resolve(raw,keys,mp);assert int((lab!="unmapped").sum())=={1:53,5:29}[deg]
        support.append(dict(degrees=deg,taxa=len(taxa),cells=len(z),records=int(c.n_photos.sum()),**s1))
        joint=[np.vstack((u,v)) for u,v in zip(L0,L1,strict=True)]
        for k,trait in enumerate(TRAITS):
            q=diag.loc[(deg,trait)];assert bool(q.converged)
            nug=float(q.estimated_nugget)
            vv=q[["taxon_intercept_variance","taxon_slope_variance","section_intercept_variance","section_slope_variance","spatial_gp_nominal_variance"]].to_numpy(float)
            theta=np.log(np.r_[vv/nug,float(q.fitted_gp_scale_km)])
            seed=20261208+10000*k
            fit_taxa=[dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa]
            T=H.prepare(fit_taxa,lab,seed,H.M)
            cv,parts=covariance(T,joint,theta,nug,seed)
            # Independent original 5-row covariance path.
            cv0,p0=C.projection_cov(T,L0,theta,nug,seed)
            np.testing.assert_allclose(cv[:5,:5],cv0,atol=1e-10,rtol=1e-8)
            for a0,bp in zip(p0,parts,strict=True):
                np.testing.assert_allclose(bp[:5,:5],a0,atol=1e-10,rtol=1e-8)
            for model,bb,start,axes in (("M0_additive",b0,0,AXES[:5]),("M1_product",b1,5,AXES)):
                for j,axis in enumerate(axes):
                    idx=start+j;b=float(bb[j,k]);pr=prior.loc[(deg,model,axis,trait)]
                    np.testing.assert_allclose(b,float(pr.beta),atol=1e-8,rtol=1e-8)
                    se,lo,hi=interval(b,cv[idx,idx],crit)
                    components=[float(p[idx,idx]) for p in parts]
                    if model=="M0_additive":
                        f=coef.loc[(deg,trait,axis)]
                        np.testing.assert_allclose([b,se,lo,hi,*components],
                            f[["beta","conditional_model_se","conditional_model_lo","conditional_model_hi","residual_spatial_variance","taxon_slope_variance","section_slope_variance"]].to_numpy(float),atol=1e-6,rtol=0)
                    flo,fhi=(b-family*se,b+family*se) if axis=="rain_x_seasonality" else (np.nan,np.nan)
                    rows.append(dict(degrees=deg,trait=trait,model=model,axis=axis,beta=b,
                        conditional_model_se=se,conditional_model_lo=lo,conditional_model_hi=hi,
                        residual_spatial_variance=components[0],taxon_slope_variance=components[1],section_slope_variance=components[2],
                        prior_taxon_lo=float(pr.taxon_lo),prior_taxon_hi=float(pr.taxon_hi),
                        prior_crossed_lo=float(pr.crossed_lo),prior_crossed_hi=float(pr.crossed_hi),
                        interaction_family_lo=flo,interaction_family_hi=fhi))
            for j,axis in enumerate(AXES[:5]):
                u=np.zeros(11);u[j]=-1;u[5+j]=1
                delta=float(b1[j,k]-b0[j,k]);se,lo,hi=interval(delta,u@cv@u,crit)
                changes.append(dict(degrees=deg,trait=trait,axis=axis,beta_change=delta,se=se,lo=lo,hi=hi))
            for i in range(11):
                for j in range(11):
                    covrows.append(dict(degrees=deg,trait=trait,i=i,j=j,cov=float(cv[i,j])))
            print("PASS adopted and extended regional coefficients/covariance",deg,trait,flush=True)
            del T,fit_taxa;gc.collect()
    assert len(rows)==66 and len(changes)==30 and len(support)==2 and len(covrows)==726
    a.out.mkdir(parents=True,exist_ok=False)
    for name,table in (("coefficients",rows),("paired_changes",changes),("support",support),("joint_covariance",covrows)):
        pd.DataFrame(table).to_csv(a.out/(name+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V143_R2_SIX_PREDICTOR_COMPLETE",
        source=prov,adopted_replay=30,prior_m1_replay=36,prior_sha256=PR263_SHA,
        limitations="Same fixed historical regional covariance; new sixth fixed projection column, no new random interaction slope or covariance refit. Conditional pointwise and nominal family normal intervals; no new confirmatory inference. All prior crossed block intervals and historic Holm30 retained. R1/R3/R4 unchanged."),indent=2)+"\n")
    print(pd.DataFrame(rows).query("model=='M1_product'").to_csv(index=False),flush=True)

if __name__=="__main__":main()
