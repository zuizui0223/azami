"""Public-source inventory for the historical invasion evidence.
No protected data, model fits, arrival-date substitutions or ancestry inference.
"""
import csv,hashlib,io,json,re,posixpath,zipfile
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET

OUT=Path("work/public_invasion_history_benchmark")
FOCAL=re.compile(r"(?<![A-Za-z])(?:Cirsium[ _]+(?:arvense|vulgare)|Ascalea[ _]+vulgare)(?![A-Za-z])",re.I)
URL="https://raw.githubusercontent.com/UP-macroecology/Roennfeldt_PacificPlantInvaders_NicheAnalysis_2023/4f337f47a4e6804dd0d8b3028329d6a7c13bb3ea/supplementary_data.xlsx"
BLOB="6966e3891b83b7d61b8692cb2f497227c7f2d30a"
NS={"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
REL="{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
LIMIT=25_000_000

def get(url,limit=LIMIT):
    req=Request(url,headers={"User-Agent":"Cirsium-history-source-audit/1.0"})
    with urlopen(req,timeout=45) as f:
        data=f.read(limit+1)
    if len(data)>limit:raise ValueError("source exceeds bounded inventory byte limit")
    return data

def workbook(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert z.testzip() is None
        shared=[]
        if "xl/sharedStrings.xml" in z.namelist():
            x=ET.fromstring(z.read("xl/sharedStrings.xml"))
            shared=["".join(t.text or "" for t in row.findall(".//m:t",NS)) for row in x]
        rel=ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        paths={r.attrib["Id"]:r.attrib["Target"] for r in rel}
        x=ET.fromstring(z.read("xl/workbook.xml"))
        summary=[];hits=[]
        for sh in x.findall("m:sheets/m:sheet",NS):
            target=paths[sh.attrib[REL]]
            path=target.lstrip("/") if target.startswith("/") else posixpath.normpath("xl/"+target)
            root=ET.fromstring(z.read(path))
            n=0;first=[];nm=0
            for row in root.findall("m:sheetData/m:row",NS):
                cells={}
                for c in row.findall("m:c",NS):
                    t=c.attrib.get("t");v=c.findtext("m:v",default="",namespaces=NS)
                    if t=="s":v=shared[int(v)] if v else ""
                    elif t=="inlineStr":v="".join(a.text or "" for a in c.findall(".//m:t",NS))
                    if v:cells[re.sub(r"[0-9]+$","",c.attrib["r"])]=v
                if not cells:continue
                n+=1
                if n<=5:first.append(dict(row=row.attrib.get("r"),cells=cells))
                if any(FOCAL.search(v) for v in cells.values()):
                    hits.append(dict(sheet=sh.attrib["name"],row=row.attrib.get("r"),cells=cells))
                    nm+=1
            summary.append(dict(sheet=sh.attrib["name"],nonempty_rows=n,focal_matching_rows=nm,header_context=first))
        return summary,hits

def tabular(data,filename):
    for enc in ("utf-8-sig","latin-1"):
        try:
            txt=data.decode(enc);break
        except UnicodeDecodeError:pass
    first=txt.splitlines()[0] if txt.splitlines() else ""
    try:dialect=csv.Sniffer().sniff(first,delimiters=",;\t")
    except csv.Error:dialect=csv.excel_tab if filename.lower().endswith(".tsv") else csv.excel
    n=0;heads=[];hits=[]
    for row in csv.reader(io.StringIO(txt),dialect):
        n+=1
        if n<=3:heads.append(row)
        if any(FOCAL.search(v) for v in row):
            hits.append(dict(row=n,values=row))
    return dict(encoding=enc,rows=n,header_context=heads,focal_matching_rows=len(hits),hits=hits)

def save(name,v):
    (OUT/name).write_text(json.dumps(v,ensure_ascii=False,indent=2)+"\n")

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    status={}
    try:
        raw=get(URL)
        assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==BLOB
        sheets,hits=workbook(raw)
        save("roennfeldt_workbook_inventory.json",dict(doi="10.1038/s41467-025-68023-6",
            git_blob=BLOB,sha256=hashlib.sha256(raw).hexdigest(),sheets=sheets,focal_rows=hits,
            note="Row inventory from published supplementary workbook; no inferred historical source or arrival year."))
        status["roennfeldt"]=dict(status="COMPLETE",sheets=len(sheets),focal_rows=len(hits))
    except Exception as e:
        status["roennfeldt"]=dict(status="UNAVAILABLE",error=type(e).__name__+": "+str(e))
    try:
        meta=json.loads(get("https://api.figshare.com/v2/articles/24782898"))
        assert str(meta.get("doi","")).lower()=="10.26188/24782898"
        files=[];matches=[]
        for f in meta.get("files",[]):
            r={k:f.get(k) for k in ("id","name","size","computed_md5","supplied_md5","downloadUrl")}
            r["status"]="METADATA_ONLY"
            name=str(r["name"]);ext=Path(name).suffix.lower()
            if ext in (".csv",".tsv",".xlsx") and 0<int(r["size"] or 0)<=LIMIT and r["computed_md5"]:
                try:
                    raw=get(r["downloadUrl"])
                    assert len(raw)==r["size"] and hashlib.md5(raw).hexdigest()==r["computed_md5"]
                    if ext==".xlsx":
                        sheets,hits=workbook(raw)
                        d=dict(sheets=sheets,focal_rows=hits)
                        r["focal_matching_rows"]=len(hits)
                    else:
                        d=tabular(raw,name);r["focal_matching_rows"]=d["focal_matching_rows"]
                    matches.append(dict(file=name,data=d));r["status"]="CHECKSUMMED_TABULAR_INVENTORY"
                except Exception as e:r["status"]="TABULAR_UNAVAILABLE";r["error"]=type(e).__name__+": "+str(e)
            files.append(r)
        save("robeck_deposit_inventory.json",dict(doi=meta["doi"],title=meta.get("title"),license=meta.get("license"),
             description=meta.get("description"),files=files,tabular_focal_matches=matches,
             note="Source inventory; published minimum dataset may contain species lists only, not lag estimates."))
        status["robeck"]=dict(status="METADATA_VERIFIED",files=len(files),tables=len(matches))
    except Exception as e:status["robeck"]=dict(status="UNAVAILABLE",error=type(e).__name__+": "+str(e))
    save("receipt.json",dict(public_only=True,phenotype_model=False,arrival_date_inferred=False,sources=status))
    print(json.dumps(status,ensure_ascii=False))
if __name__=="__main__":main()
