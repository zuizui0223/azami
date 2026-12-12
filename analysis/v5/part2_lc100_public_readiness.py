"""Public-only LC100 source readiness; bounded HTTP range reads, no focal coordinates."""
import json, re, io
from pathlib import Path
import requests
import numpy as np
import tifffile

OUT=Path("work/submission/lc100_readiness")
FILE="PROBAV_LC100_global_v3.0.1_2019-nrt_Grass-CoverFraction-layer_EPSG-4326.tif"
MD5="md5:129da8d091706d52e98e4d253a49a1ba"
BUDGET=32*1024*1024
class Remote(io.RawIOBase):
    def __init__(self,url,size):
        self.url=url;self.size=size;self.pos=0;self.used=0;self.session=requests.Session();self.name=FILE
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,n,whence=0):
        self.pos=(0,self.pos,self.size)[whence]+n
        if self.pos<0:raise ValueError("negative offset")
        return self.pos
    def read(self,n=-1):
        if n<0:n=self.size-self.pos
        n=min(n,max(0,self.size-self.pos))
        if not n:return b""
        assert self.used+n<=BUDGET,"READ_BUDGET_EXCEEDED"
        end=self.pos+n-1
        with self.session.get(self.url,headers={"Range":f"bytes={self.pos}-{end}","Accept-Encoding":"identity"},stream=True,timeout=(20,40)) as r:
            assert r.status_code==206,("RANGE_NOT_SUPPORTED",r.status_code)
            m=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",r.headers.get("Content-Range",""))
            assert m and tuple(map(int,m.groups()))==(self.pos,end,self.size),"BAD_CONTENT_RANGE"
            chunks=[];total=0
            for v in r.iter_content(65536):
                total+=len(v);assert total<=n;chunks.append(v)
            assert total==n
        self.pos+=n;self.used+=n
        return b"".join(chunks)
    def readinto(self,b):
        a=self.read(len(b));b[:len(a)]=a;return len(a)
    def close(self):
        self.session.close();super().close()
def main():
    OUT.mkdir(parents=True,exist_ok=False)
    rec={"status":"STARTED","private_data_used":False,"full_md5_verified":False}
    try:
        r=requests.get("https://zenodo.org/api/records/3939050",timeout=(20,30));r.raise_for_status();d=r.json()
        assert str(d["id"])=="3939050"
        f=[v for v in d["files"] if v["key"]==FILE];assert len(f)==1;f=f[0]
        assert f["checksum"]==MD5 and 6_000_000_000<f["size"]<9_000_000_000
        url=f["links"]["self"];size=int(f["size"])
        rec.update(filename=FILE,metadata_md5=MD5,size=size,url=url)
        with Remote(url,size) as source:
            with tifffile.TiffFile(source) as tf:
                p=tf.pages[0];assert p.is_tiled,"NOT_TILED";assert p.samplesperpixel==1
                tags=p.tags
                scale=list(tags[33550].value);tie=list(tags[33922].value);keys=list(tags[34735].value)
                crs={keys[i]:keys[i+3] for i in range(4,len(keys),4) if keys[i+1]==0}
                assert crs.get(2048)==4326 or crs.get(3072)==4326,"UNEXPECTED_CRS"
                x0=tie[3]-tie[0]*scale[0];y0=tie[4]+tie[1]*scale[1]
                width,height=int(p.imagewidth),int(p.imagelength)
                assert scale[0]>0 and scale[1]>0 and width>300000 and height>100000
                rec["raster"]=dict(width=width,height=height,dtype=str(p.dtype),tilewidth=int(p.tilewidth),tileheight=int(p.tilelength),
                    transform=[scale[0],0,x0,0,-scale[1],y0],geokeys=crs,nodata=str(tags[42113].value) if 42113 in tags else None)
                # Exact tile decode for only 3 predeclared, publicly chosen, illustrative coordinates.
                tw,th=int(p.tilewidth),int(p.tilelength);nt=(width+tw-1)//tw
                samples=[]
                for lon,lat in [(15.5,48.5),(-100.5,40.5),(147.5,-35.5)]:
                    c=int((lon-x0)/scale[0]);rr=int((y0-lat)/scale[1])
                    assert 0<=c<width and 0<=rr<height
                    k=(rr//th)*nt+c//tw
                    off=int(p.dataoffsets[k]);n=int(p.databytecounts[k]);assert 0<n<=BUDGET
                    source.seek(off);tile,index,shape=p.decode(source.read(n),k)
                    assert tile is not None
                    val=int(np.asarray(tile).reshape(th,tw)[rr%th,c%tw])
                    assert 0<=val<=100,("INVALID_DEMO_VALUE",val)
                    samples.append(dict(public_lon=lon,public_lat=lat,herbaceous_fraction=val))
                rec["samples"]=samples
            rec["bytes_read"]=source.used
        rec["status"]="COMPLETE_PUBLIC_READINESS"
    except Exception as e:
        rec.update(status="BLOCKED_OR_FAILED",failure_type=type(e).__name__,failure=str(e)[:500])
        (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
        raise
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(json.dumps(rec,indent=2))
if __name__=="__main__":main()
