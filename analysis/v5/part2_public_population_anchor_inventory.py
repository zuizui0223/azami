"""Bounded public-only acquisition of published CA population-location supplement.
No photo source, no genetic assignment, no inferred site coordinates.
Candidate table pages require human/visual verification before a new analysis.
"""
import hashlib,io,json,re
from pathlib import Path
from zipfile import ZipFile
import requests
import fitz

PMCID="PMC7748015"
DOI="10.1016/j.xplc.2020.100116"
URL="https://www.ebi.ac.uk/europepmc/webservices/rest/"+PMCID+"/supplementaryFiles"
OUT=Path("work/public_population_anchor_inventory")
CAP=60_000_000

def run():
    OUT.mkdir(parents=True,exist_ok=True)
    rec={"pmcid":PMCID,"doi":DOI,"url":URL,"expected_document":"Document S1, mmc1.pdf; Supplemental Table 1",
         "expected_sampling_roster":{"native":22,"introduced":20,"collection_year":2008},
         "status":"unverified","no_private_data":True,"ancestry_assignment":False}
    try:
        with requests.get(URL,stream=True,timeout=(20,90),headers={"User-Agent":"Cirsium-literature-research/1.0"}) as r:
            rec["http_status"]=r.status_code;rec["final_url"]=r.url
            r.raise_for_status()
            a=bytearray()
            for q in r.iter_content(1024*1024):
                a.extend(q)
                if len(a)>CAP:raise ValueError("archive exceeds fixed public retrieval budget")
        rec["archive_sha256"]=hashlib.sha256(a).hexdigest()
        rec["archive_bytes"]=len(a)
        with ZipFile(io.BytesIO(a)) as z:
            assert sum(x.file_size for x in z.infolist())<4*CAP,"expanded archive cap"
            assert z.testzip() is None
            names=[n for n in z.namelist() if Path(n).name.lower()=="mmc1.pdf"]
            rec["matching_members"]=len(names)
            if len(names)!=1:raise ValueError("exact Document S1 member absent or ambiguous")
            pdf=z.read(names[0])
        assert pdf.startswith(b"%PDF") and len(pdf)<CAP
        rec["member"]=names[0];rec["pdf_sha256"]=hashlib.sha256(pdf).hexdigest()
        with fitz.open(stream=pdf,filetype="pdf") as doc:
            rec["page_count"]=len(doc)
            texts=[p.get_text() for p in doc]
            # Locate the table, not the article's text discussing it.
            candidates=[]
            for i,t in enumerate(texts):
                if re.search(r"Supplement(?:al|ary)?\s*Table\s*S?1\b",t,re.I) and re.search(r"population|localit|latitude|longitude",t,re.I):
                    candidates.append(i)
            rec["table_candidate_pages_1based"]=[i+1 for i in candidates]
            if not candidates:
                rec["status"]="source_retrieved_table_not_located"
            else:
                # Limited candidate table pages for visual verification; no full-document export.
                chosen=sorted(set(i for j in candidates for i in (j,j+1) if i<len(doc)))[:4]
                for i in chosen:
                    page=doc[i];page.get_pixmap(matrix=fitz.Matrix(1.7,1.7),alpha=False).save(OUT/f"table_candidate_page_{i+1:02d}.png")
                rec["rendered_pages_1based"]=[i+1 for i in chosen]
                rec["status"]="candidate_pages_retrieved_unverified"
    except (requests.RequestException,ValueError,AssertionError,OSError) as exc:
        rec["status"]="source_unavailable_or_validation_failed"
        rec["reason"]=f"{type(exc).__name__}: {str(exc)[:300]}"
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(json.dumps(rec,indent=2),flush=True)

if __name__=="__main__":run()
