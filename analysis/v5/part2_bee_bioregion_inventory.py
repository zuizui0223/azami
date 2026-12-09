"""Inventory authenticated published bee-biogeography assets, not 21 GB SDMs."""
import json,hashlib,zipfile
from pathlib import Path
import requests

ROOT=Path("work/bee_bioregions")
OUT=ROOT/"aggregate"
RECORD="https://zenodo.org/api/records/20525240"
EXPECTED={
    "data.zip":("4bfd250a66d21c791d0a55db08b5ada6",126014850),
    "output.zip":("9783395ded8d8e3b8ffdbac3ae8d78ad",216327067),
    "Hexgon_shapefile.zip":("999c8c9eb6688628588d0d794ac390e1",13239571),
    "readme.txt":("5bc019789f321b6a94d8baad24f585c2",2653),
    "3_Bee_generate_PA_mat.r":("a0e6fa162bc89f983b5c278352661abb",4536),
    "4_Bee_bioregion_analysis_data_export.r":("9dd9d647685c8ce684b429dd650fcb8c",14671),
    "5_Bee_plots.r":("00037139ad9b26d39b93585a8095cab3",6268),
}
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    r=requests.get(RECORD,timeout=(30,120));r.raise_for_status();j=r.json()
    assert "bee bioregions" in j["metadata"]["title"].lower()
    by={f["key"]:f for f in j["files"]}
    receipt=dict(doi=j["doi"],title=j["metadata"]["title"],assets=[],status="INCOMPLETE")
    for name,(md5,size) in EXPECTED.items():
        f=by[name];assert f["checksum"]=="md5:"+md5 and f["size"]==size
        p=ROOT/name
        h=hashlib.md5()
        with requests.get(f["links"]["self"],stream=True,timeout=(30,180)) as r:
            r.raise_for_status()
            with p.open("wb") as o:
                for b in r.iter_content(1024*1024):h.update(b);o.write(b)
        assert p.stat().st_size==size and h.hexdigest()==md5
        item=dict(name=name,md5=md5,bytes=size,status="VERIFIED")
        if name.endswith(".zip"):
            with zipfile.ZipFile(p) as z:
                assert z.testzip() is None
                item["members"]=[dict(name=i.filename,bytes=i.file_size,crc=i.CRC) for i in z.infolist() if not i.is_dir()]
        else:
            # Public deposited code/README only, exact original bytes.
            (OUT/name).write_bytes(p.read_bytes())
        receipt["assets"].append(item)
        (OUT/"asset_inventory.json").write_text(json.dumps(receipt,indent=2)+"\n")
        print(name,"verified",flush=True)
    receipt["status"]="COMPLETE"
    receipt["excluded"]="sdm.zip (21.65 GB), not necessary for source inventory"
    (OUT/"asset_inventory.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":main()
