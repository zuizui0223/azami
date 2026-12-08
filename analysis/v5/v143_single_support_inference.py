"""Conditional uncertainty on the frozen, metadata-selected 8 km support.

Replicate the 92 PR187 points. Keep draw eligibility, analogue masks, sectors,
summaries, scale and section-node weights fixed. Compare whole-taxon bootstrap
with shared geographic-block endpoint multipliers; no new primary tests.
"""
import argparse
import numpy as np
from analysis.v5 import v143_equalarea_taxonomy as old
from analysis.v5.v143_part1_refined_workflow import endpoint_moments, geographic_blocks, fit, pool, node_weights

B=1999
CHUNK=128
SEED=20261209
SCOPES=("replicated_all","replicated_supported_taxon","replicated_supported_section","all_occupied_same_taxa")
FROZEN=np.array([
.0353223310212071,.0103951930992053,.0262646016106385,.0174787161035195,.0193828422534208,.0126630786205319,.0248571461736481,-.0156622988999675,.0436701808050175,-.051840994963626,-.0207430501196517,-.1164114232507915,-.1965257993755183,.097701986145676,.0887302455581066,-.0061536925161732,.0560609095185299,.0114756733242031,-.0516685915973538,.0533534041209757,.049216968225748,.1498449391083729,-.1046362612237189,
.0257876066995307,.0026041157791413,.0238702349158197,.0113164607979953,.014884163879191,-.0022133217420755,.0298941786117715,-.0215116716406072,.0230429753604126,-.106335432011589,-.0127271083275189,-.1417772415906664,-.1983139926277378,.1608182149881745,.1905125295973268,.0180787351900801,-.0294621215862696,.0513899577788873,-.0664310122442956,.0837918037686016,-.0233462024131602,.1588993022050304,-.0514663733388969,
.0546995095772286,.0096859114388528,.0452829308895759,.0236752300534674,-.0365412129757493,-.0115795695217778,-.0002082809956682,-.0604241952813326,.0867798122115316,-.1323996366652628,-.0096125962339251,.1759514582914036,-.1297590637431001,.2117178392150315,.3395974506010657,-.0148196137218858,.1070602930225775,.2935813402324805,-.016188791075131,.1610082785252818,-.0418706105958646,.0462411075093597,-.1172170264427786,
.0211116724669603,-.0005331465828363,.0236477266227173,.0074101954315976,-.003863682499596,.0123800132059487,-.0035314968268713,-.0093478295009574,.0930464574089262,.0267399805702961,.0400245864515393,-.0701531707995308,-.0468145585777953,.0436730849511268,-.0404488443744817,.0225896444977076,-.126130957107643,.1103107163334361,.0367109832646832,.07659311636254,-.0649263126493163,.1212445019818827,.062299548375793])

def verify_points(rows):
    assert len(rows)==92 and all(r["status"]=="estimated" for r in rows)
    assert [r["scope"] for r in rows]==[s for s in SCOPES for _ in range(23)]
    expected=[(c,"",t) for c in ("within","among") for t in old.METRICS]
    expected += [("cross_sector",a,t) for a in old.CLIM for t in old.TRAITS]
    assert [(r["comparison"],r["axis"],r["trait"]) for r in rows]==expected*4
    np.testing.assert_allclose([r["estimate"] for r in rows],FROZEN,rtol=1e-8,atol=1e-10)
    print("All 92 independent archived PR187 point values reproduced.",flush=True)

def aligned_blocks(taxa,table):
    groups={k:g for k,g in table.groupby("accepted_key",sort=True)}
    out=[]
    for t in taxa:
        g=groups[t["key"]]
        assert len(g)==len(t["x"])
        out.append(geographic_blocks(g[["latitude","longitude"]].to_numpy()))
    return out

def pair_contrast(d,mask,pw):
    # d G x P x 4, mask G x P, pw B x G x P.
    # Recompute both all-pair and analogue-pair means within each group.
    aw=pw*mask[None,:,:]
    allmean=np.einsum("bgp,gpm->bgm",pw,d)/pw.sum(2)[...,None]
    anmean=np.einsum("bgp,gpm->bgm",aw,d)/aw.sum(2)[...,None]
    return allmean-anmean

def weighted_groups(values,w):
    den=w.sum(1)
    ok=den>0
    norm=w/np.where(ok,den,1)[:,None]
    if values.ndim==2:
        return norm@values,ok
    return np.einsum("bg,bgm->bm",norm,values),ok

def prep_draws(taxa,scopes,blocks):
    k=len(taxa)
    sec=np.array([t["sector"] for t in taxa])
    rng=np.random.default_rng(20261109)
    u,v=np.triu_indices(8,1)
    ds=[]
    for _ in range(old.DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,picks,strict=True)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,picks,strict=True)])
        b=np.stack([g[a] for g,a in zip(blocks,picks,strict=True)])
        near=np.linalg.norm(x[:,u]-x[:,v],axis=-1)<=old.THRESH
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u))
        p,_=old.h.matched_pairs(x,y,sec,old.THRESH)
        wgroups={}
        for s,w in scopes.items():
            iw=np.flatnonzero(ok&(w>0))
            wd=old.metrics(y[iw][:,u]-y[iw][:,v])
            wm=near[iw]
            within=(iw,wd,wm) if len(iw) else None
            among=None
            if p is not None:
                mask=(w[p["i"]]>0)&(w[p["j"]]>0)
                i,j=p["i"][mask],p["j"][mask]
                types={tuple(sorted((sec[a],sec[c]))) for a,c in zip(i,j,strict=True)}
                if len(i)>=old.h.MIN_ELIGIBLE_TAXON_PAIRS and len(types)>=old.h.MIN_SECTOR_PAIR_TYPES:
                    d=old.metrics(y[i,:,None,:]-y[j,None,:,:]).reshape(len(i),64,4)
                    among=(i,j,d,p["mask"][mask].reshape(len(i),64))
            wgroups[s]=(within,among)
        ds.append((x,y,b,wgroups))
    return ds

def empty(n):
    return dict(within=np.zeros((n,4)),among=np.zeros((n,4)),
        xx=np.zeros((n,5,5)),xy=np.zeros((n,5,3)),
        valid_within=np.ones(n,bool),valid_among=np.ones(n,bool),nw=0,na=0)

def calculate(ds,scopes,mult,blockmult):
    # A single block and node multiplier is shared across every draw and scope.
    n,k=mult.shape
    result={s:empty(n) for s in scopes}
    u,v=np.triu_indices(8,1)
    for x,y,b,groups in ds:
        weights=blockmult[:,b] if blockmult is not None else np.ones((1,k,8))
        xx,xy=endpoint_moments(x,y,weights)
        for s,w in scopes.items():
            a=result[s]
            node=mult*w[None,:]
            within,among=groups[s]
            if within is not None:
                i,d,m=within
                val=old.contrast(d,m) if blockmult is None else pair_contrast(d,m,weights[:,i][:,:,u]*weights[:,i][:,:,v])
                c,ok=weighted_groups(val,node[:,i])
                a["within"]+=c
                a["valid_within"] &= ok
                a["nw"]+=1
            if among is not None:
                i,j,d,m=among
                val=old.contrast(d,m) if blockmult is None else pair_contrast(d,m,(weights[:,i,:,None]*weights[:,j,None,:]).reshape(n,len(i),64))
                c,ok=weighted_groups(val,node[:,i]*node[:,j])
                a["among"]+=c
                nw,ok2=node_weights(node,i,j,k)
                a["xx"]+=pool(nw,xx)
                a["xy"]+=pool(nw,xy)
                a["valid_among"] &= ok&ok2
                a["na"]+=1
    out={}
    for s,a in result.items():
        within=np.full((n,4),np.nan)
        among=np.full((n,4),np.nan)
        beta=np.full((n,5,3),np.nan)
        if a["nw"]>=12:
            within[a["valid_within"]]=a["within"][a["valid_within"]]/a["nw"]
        if a["na"]>=12:
            among[a["valid_among"]]=a["among"][a["valid_among"]]/a["na"]
            beta=fit(a["xx"]/a["na"],a["xy"]/a["na"],a["valid_among"])
        out[s]=np.concatenate([within,among,beta.reshape(n,15)],axis=1)
    return out

def infer(taxa,scopes,blocks,points):
    k=len(taxa)
    ds=prep_draws(taxa,scopes,blocks)
    mult=np.random.default_rng(SEED).multinomial(k,np.full(k,1/k),size=B)
    bm=np.random.default_rng(SEED+1).exponential(size=(B,162))
    point=calculate(ds,scopes,np.ones((1,k)),None)
    point2=calculate(ds,scopes,np.ones((1,k)),np.ones((1,162)))
    for s in scopes:
        q=[r["estimate"] for r in points if r["scope"]==s]
        np.testing.assert_allclose(point[s][0],q,atol=1e-10,rtol=1e-8)
        np.testing.assert_allclose(point2[s],point[s],atol=1e-10,rtol=1e-8)
    boot={m:{s:[] for s in scopes} for m in ("taxon_only","crossed")}
    for start in range(0,B,CHUNK):
        end=min(start+CHUNK,B)
        for m,weights in (("taxon_only",None),("crossed",bm[start:end])):
            z=calculate(ds,scopes,mult[start:end],weights)
            for s in scopes:boot[m][s].append(z[s])
    rows=[]
    for s in scopes:
        z={m:np.concatenate(boot[m][s],axis=0) for m in boot}
        for j,p in enumerate(r for r in points if r["scope"]==s):
            row=dict(p)
            for m,v in z.items():
                # All endpoints in each R1 comparison / R2 family jointly valid.
                f=slice(0,4) if j<4 else slice(4,8) if j<8 else slice(8,23)
                good=np.isfinite(v[:,f]).all(1)
                n=int(good.sum())
                lo,hi=np.quantile(v[good,j],[.025,.975]) if n>=.95*B else (np.nan,np.nan)
                row.update({m+"_lo":lo,m+"_hi":hi,m+"_valid":n})
            rows.append(row)
    print("Conditional intervals complete for "+",".join(scopes),flush=True)
    return rows

def selftest():
    rng=np.random.default_rng(18)
    d=rng.uniform(size=(3,8,4))
    m=np.zeros((3,8),bool);m[:,[0,2,3]]=True
    q=pair_contrast(d,m,np.ones((2,3,8)))
    np.testing.assert_allclose(q,np.broadcast_to(old.contrast(d,m),(2,3,4)),atol=1e-12)
    w=rng.uniform(.2,2,size=(2,3,8))
    q=pair_contrast(d,m,w)
    for a in range(2):
        for j in range(3):
            np.testing.assert_allclose(q[a,j],np.average(d[j],axis=0,weights=w[a,j])-np.average(d[j,m[j]],axis=0,weights=w[a,j,m[j]]),atol=1e-12)
    z,ok=weighted_groups(np.ones((3,4)),np.array([[1,2,3],[0,0,0]]))
    assert ok.tolist()==[True,False]
    np.testing.assert_allclose(z[0],np.ones(4))
    print("Weighted pair and group contrast checks passed.",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args()
    selftest()
