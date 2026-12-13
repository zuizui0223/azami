"""Checksum-verified Ecological Archives C006-017-S1 stage audit.
Public sources only. No execution of downloaded R code, no original record export."""
import hashlib,json,sys,re
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urljoin,urlparse,unquote,quote
import numpy as np
import pandas as pd
import requests

URL="https://esapubs.org/archive/ecos/C006/017/suppl-1.php"
ROOT=Path("work/submission")
OUT=ROOT/"part2_tenhumberg_factorial_stage"
FILES={
"Establishment.and.survival.csv":"a2d7c17a4976be7762b43a815126fdbe",
"Reproduction 2006&2007.csv":"54ce76bd982cb1e15162c40ea7276aed",
"July 2007 census and biomass2 edited.csv":"38a41af122fb6b90dfb723b3b740a6e0",
"Tall Thistle 2006 Updated Dec 2010.csv":"5dd859826ace0e751cd51c10bc4d4c0f",
"Tall Thistle 2007 Updated Dec 2010.csv":"0de9c392b393e594a49c65a3f3118235",
"IPM statistics bolting.R":"dc8c3868f1e24ad0446c0266a529c361",
"IPM Statistics growth.R":"21260c8b65c0606e110207c2060800d9",
"IPM statistics recruitment.R":"6914a0c0c892f76c0977c24a9a649eea",
"IPM statistics initial size.R":"cff5c4ee3d3c58ff056d3e8aa390f7c1",
"IPM statistics seed production.R":"1de9453716f25b3d8f5ae4b276237050",
"IPM statistics survival.R":"4b93fdf09019f572f0e88715fba0482d",
"IPM.Parameters.csv":"d3ab447e0c4ddc1ae12d89af3fb5d5d9",
"IPM model and bootstrap.R":"5e92d9d9072b67f4ca9e1e20538f99b9"
}
SPECIES={"bt":"Cirsium vulgare","tt":"Cirsium altissimum"}
COMP={"low":"low","medium":"medium","high":"high"}
HERB={"ambient":"ambient","reduced":"reduced"}
# Numeric mappings only for the CV reproduction dataset, as explicitly documented.
NCOMP={"0":"low","1":"medium","2":"high"}
NHERB={"0":"reduced","1":"ambient"}

class Links(HTMLParser):
    def __init__(self):super().__init__(convert_charrefs=True);self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag.lower()=="a":
            v=dict(attrs).get("href")
            if v:self.links.append(v)

def key(s):return unquote(str(s)).strip().casefold()

def parse_links(html,base):
    p=Links();p.feed(html)
    found={}
    for href in p.links:
        url=urljoin(base,href);q=urlparse(url)
        name=unquote(q.path.rsplit("/",1)[-1])
        if name not in FILES:continue
        if q.hostname not in ("esapubs.org","www.esapubs.org"):
            raise ValueError("UNEXPECTED_ARCHIVE_HOST")
        # Use HTTPS for links served by this same official archive.
        url=q._replace(scheme="https",path=quote(unquote(q.path),safe="/")).geturl()
        if name in found and found[name]!=url:raise ValueError("AMBIGUOUS_FILE_LINK")
        found[name]=url
    if set(found)!=set(FILES):
        raise ValueError("ARCHIVE_LINKS_NOT_VERIFIED:"+str(sorted(set(FILES)-set(found))))
    return found

def acquire(folder,receipt):
    folder.mkdir(parents=True,exist_ok=True)
    r=requests.get(URL,timeout=(15,45));r.raise_for_status()
    receipt["archive_url"]=r.url
    urls=parse_links(r.text,r.url)
    receipt["files"]=[]
    for name,md5 in FILES.items():
        r=requests.get(urls[name],stream=True,timeout=(15,60))
        r.raise_for_status()
        h=hashlib.md5();s=hashlib.sha256();n=0;dest=folder/name
        with dest.open("wb") as f:
            for b in r.iter_content(1024*1024):
                n+=len(b);assert n<=50_000_000,"FILE_SIZE_GATE"
                f.write(b);h.update(b);s.update(b)
        assert h.hexdigest()==md5,("MD5_MISMATCH",name,h.hexdigest())
        row=dict(name=name,url=r.url,bytes=n,md5=h.hexdigest(),sha256=s.hexdigest())
        receipt["files"].append(row);print(json.dumps(row),flush=True)
    assert len(receipt["files"])==13

def read_csv(path):
    for enc in ("utf-8-sig","cp1252","latin-1"):
        try:
            d=pd.read_csv(path,encoding=enc,dtype=str,keep_default_na=False)
            d.columns=d.columns.str.strip()
            assert d.columns.is_unique and len(d.columns)>1
            d=d.apply(lambda s:s.str.strip().replace({"":pd.NA,"NA":pd.NA,"NaN":pd.NA}))
            return d,enc
        except UnicodeDecodeError:continue
    raise ValueError("CSV_DECODE_FAILED")

def required(d,cols):
    if not set(cols)<=set(d):
        raise ValueError("DOCUMENTED_FIELDS_MISSING:"+str(sorted(set(cols)-set(d))))

def category(s,mapping):
    x=s.astype("string").str.strip().str.casefold()
    y=x.map(mapping)
    unknown=x.notna()&y.isna()
    if unknown.any():
        raise ValueError("UNDOCUMENTED_TREATMENT_TOKEN:"+str(sorted(x[unknown].unique())))
    return y

def num(s,lo=0.,hi=np.inf,binary=False):
    v=pd.to_numeric(s,errors="coerce").to_numpy(float)
    valid=np.isfinite(v)&(v>=lo)&(v<=hi)
    if binary:valid&=(v==0)|(v==1)
    return np.where(valid,v,np.nan)

def identity(d,cols,name,quality):
    required(d,cols)
    ok=d[cols].notna().all(axis=1)
    dup=d.loc[ok,cols].duplicated(keep=False)
    quality.append(dict(dataset=name,identity_key="+".join(cols),rows=len(d),
        missing_key_rows=int((~ok).sum()),duplicate_key_rows=int(dup.sum())))
    if not ok.all() or dup.any():raise ValueError("UNVERIFIED_ANALYSIS_UNIT:"+name)

def labels(d,sp,comp,herb):
    return pd.DataFrame(dict(species=category(d[sp],SPECIES),
        competition=category(d[comp],COMP),herbivory=category(d[herb],HERB)),index=d.index)

def add_panel(out,name,meta,x,eligible,unit=None,unit_name="none",scale=1.):
    x=np.asarray(x,float);eligible=np.asarray(eligible,bool)
    assert len(meta)==len(x)==len(eligible) and scale>0
    valid=eligible&np.isfinite(x)
    # Only treatment metadata are exported. Keep rows with missing outcomes in denominator audit.
    d=meta.copy();d["eligible"]=eligible;d["valid"]=valid;d["value"]=np.where(valid,x,0.)
    d["unit"]=np.asarray(unit) if unit is not None else "ALL"
    for scope in ("pooled",unit_name) if unit is not None else ("pooled",):
        g=d.copy()
        if scope=="pooled":g["unit"]="ALL"
        for (sp,c,h,u),a in g.groupby(["species","competition","herbivory","unit"],dropna=False,sort=True):
            if pd.isna(sp) or pd.isna(c) or pd.isna(h):continue
            n=int(a.valid.sum());den=n*scale;s=float(a.value.sum())
            out.append(dict(dataset=name[0],metric=name[1],scope=scope,unit=str(u),
                species=sp,competition=c,herbivory=h,source_rows=len(a),
                eligible=int(a.eligible.sum()),known=n,missing_or_invalid=int(a.eligible.sum())-n,
                numerator=s,denominator=den,estimate=s/den if den else np.nan))

def stage(d,raw,quality):
    # Explicit denominators from publisher's metadata.
    est=d["Establishment.and.survival.csv"]
    required(est,["ID","Block","SPECIES","COMP","HERB","Total.emerged.07.08"])
    identity(est,["ID"],"establishment",quality)
    m=labels(est,"SPECIES","COMP","HERB");allrows=np.ones(len(est),bool)
    assert m.notna().all().all()
    add_panel(raw,("establishment","emergence_per_sown_seed"),m,
        num(est["Total.emerged.07.08"],hi=400),allrows,est.Block,"block",400.)
    grow=d["July 2007 census and biomass2 edited.csv"]
    required(grow,["ID","block","plot","Species","Comp","Herb","survived08","bolt08","ave.diam07","total biomass 08"])
    identity(grow,["block","plot","ID"],"rosette_followup",quality)
    m=labels(grow,"Species","Comp","Herb");assert m.notna().all().all()
    alive=num(grow.survived08,binary=True);bolt=num(grow.bolt08,binary=True)
    yes=alive==1;allrows=np.ones(len(grow),bool)
    joint=np.where(alive==0,0.,np.where(yes,bolt,np.nan))
    quality.append(dict(dataset="rosette_followup",metric="dead_with_recorded_bolt_positive",
        rows=int(((alive==0)&(bolt==1)).sum())))
    add_panel(raw,("rosette_followup","survival_2008"),m,alive,allrows,grow.block,"block")
    add_panel(raw,("rosette_followup","bolting_among_survivors"),m,bolt,yes,grow.block,"block")
    add_panel(raw,("rosette_followup","alive_and_bolted_2008"),m,joint,allrows,grow.block,"block")
    add_panel(raw,("rosette_followup","initial_rosette_diameter_cm"),m,
        num(grow["ave.diam07"]),allrows,grow.block,"block")
    add_panel(raw,("rosette_followup","final_aboveground_biomass_g_survivors"),m,
        num(grow["total biomass 08"]),yes,grow.block,"block")
    rep=d["Reproduction 2006&2007.csv"]
    required(rep,["year","id","site","comp","herb","seedproducedyesno","flowerhds","noseeds","initialrosettediam","biomass"])
    identity(rep,["year","site","id"],"CV_reproduction",quality)
    m=pd.DataFrame(dict(species="Cirsium vulgare",competition=category(rep.comp,NCOMP),
        herbivory=category(rep.herb,NHERB)),index=rep.index)
    assert m.notna().all().all() and set(m.competition.unique())<=set(("high","medium"))
    allrows=np.ones(len(rep),bool);prod=num(rep.seedproducedyesno,binary=True)
    seeds=num(rep.noseeds);heads=num(rep.flowerhds)
    quality.append(dict(dataset="CV_reproduction",metric="nonproducer_with_positive_recorded_seeds",
        rows=int(((prod==0)&(seeds>0)).sum())))
    for label,x,eligible in [
        ("seed_producer_probability",prod,allrows),
        ("mature_heads_per_plant",heads,allrows),
        ("seeds_per_plant_known",seeds,allrows),
        ("seeds_per_recorded_positive_producer",seeds,prod==1),
        ("initial_rosette_diameter_cm",num(rep.initialrosettediam),allrows),
        ("final_aboveground_biomass_g",num(rep.biomass),allrows)]:
        add_panel(raw,("CV_reproduction",label),m,x,eligible,rep.year,"year")

def comparisons(df):
    # Same source block or year across the contrasted treatments, no independent study inference.
    results=[]
    for (dataset,metric,species,scope),g in df.groupby(["dataset","metric","species","scope"],sort=True):
        levels=set(zip(g.competition,g.herbivory))
        tests=[("herbivory_release",c,"ambient","reduced",c,c) for c in ("low","medium","high")]
        tests += [("competition_release",h,h,h,"high",c) for h in ("ambient","reduced") for c in ("medium","low")]
        for kind,condition,h0,h1,c0,c1 in tests:
            if (c0,h0) not in levels or (c1,h1) not in levels:continue
            a=g[(g.competition==c0)&(g.herbivory==h0)].set_index("unit")
            b=g[(g.competition==c1)&(g.herbivory==h1)].set_index("unit")
            assert a.index.is_unique and b.index.is_unique
            use=a.index.intersection(b.index)
            z=pd.concat([a.loc[use,"estimate"],b.loc[use,"estimate"]],axis=1).dropna()
            if not len(z):continue
            x,y=z.iloc[:,0].to_numpy(),z.iloc[:,1].to_numpy()
            m0,m1=float(x.mean()),float(y.mean())
            results.append(dict(dataset=dataset,metric=metric,species=species,scope=scope,
                contrast=kind,condition=condition,competition_reference=c0,competition_target=c1,
                herbivory_reference=h0,herbivory_target=h1,common_units=len(z),
                reference=m0,target=m1,difference=m1-m0,ratio=m1/m0 if m0>0 else np.nan))
    return pd.DataFrame(results)

def published():
    rows=[]
    for sp,h,competition in [("Cirsium vulgare",[3.28,1.64,.53],[4.27,1.52]),
                              ("Cirsium altissimum",[2.,2.12,.07],[2.41,.48])]:
        diff=h[0]-h[2];other=competition[0]-competition[1]
        np.testing.assert_allclose(diff,other,atol=1e-12)
        rows.append(dict(species=sp,herb_release_low_comp=h[0],herb_release_medium_comp=h[1],
            herb_release_high_comp=h[2],competition_release_reduced_herb=competition[0],
            competition_release_ambient_herb=competition[1],difference_in_differences=diff,
            source="Tenhumberg et al.2015 Results, published medians"))
    return pd.DataFrame(rows)

def self_test():
    p=Links();p.feed('<a href="Reproduction%202006%262007.csv">source</a>');assert len(p.links)==1
    h=pd.DataFrame(dict(species=["Cirsium vulgare"]*4,competition=["low"]*4,
        herbivory=["ambient","ambient","reduced","reduced"]))
    out=[];add_panel(out,("test","survival"),h,[0,1,1,1],[True]*4,[1,2,1,2],"block")
    d=pd.DataFrame(out);r=comparisons(d);assert len(r)==2
    np.testing.assert_allclose(r.difference,[.5,.5])
    out=[];add_panel(out,("test","emergence"),h,[40,80,0,np.nan],[True]*4,scale=400.)
    assert out[0]["denominator"]==800 and out[1]["known"]==1
    np.testing.assert_allclose(published().difference_in_differences,[2.75,1.93])
    print("PASS source-denominator, missing-value and paired summary contracts",flush=True)

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=True)
    published().to_csv(OUT/"published_factorial_contrasts.csv",index=False)
    rec=dict(status="STARTED",doi="10.1890/ES14-00389.1",source="Ecological Archives C006-017-S1",
        private_data_used=False,raw_export=False,original_R_executed=False,colour_measured=False)
    folder=ROOT/"tenhumberg_source"
    try:
        acquire(folder,rec)
        data={};inventory=[];quality=[];raw=[]
        for name in FILES:
            if name.endswith(".csv"):
                df,enc=read_csv(folder/name);data[name]=df
                for c in df:
                    inventory.append(dict(file=name,encoding=enc,rows=len(df),field=c,
                        nonmissing=int(df[c].notna().sum()),distinct=int(df[c].nunique())))
        pd.DataFrame(inventory).to_csv(OUT/"field_inventory.csv",index=False)
        # Preserve only the inventory of original scripts, not execute or export them.
        inv=[]
        for name in FILES:
            if name.lower().endswith(".r"):
                b=(folder/name).read_bytes()
                inv.append(dict(file=name,bytes=len(b),lines=len(b.splitlines()),
                    reads_parameters=b"IPM.Parameters.csv" in b))
        pd.DataFrame(inv).to_csv(OUT/"code_inventory.csv",index=False)
        try:stage(data,raw,quality)
        finally:
            pd.DataFrame(quality).to_csv(OUT/"unit_audit.csv",index=False)
        df=pd.DataFrame(raw);assert len(df)>0
        df.to_csv(OUT/"stage_metrics.csv",index=False)
        r=comparisons(df);r.to_csv(OUT/"stage_contrasts.csv",index=False)
        rec.update(status="COMPLETE_STAGE_AUDIT",stage_rows=len(df),contrast_rows=len(r),
            table_counts={k:len(v) for k,v in data.items()})
    except Exception as e:
        rec.update(status="BLOCKED_OR_FAILED",error_type=type(e).__name__,error=str(e)[:600])
        (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False)+"\n")
        raise
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False)+"\n")
    print(json.dumps(rec,indent=2,ensure_ascii=False),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
