"""Public-only NCEP R1 monthly source preparation. No observation inputs."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from netCDF4 import Dataset, num2date

FILES=(
 ("tmax","tmax.2m.mon.mean.nc","degK",1.,-273.15),
 ("dswrf","dswrf.sfc.mon.mean.nc","W/m^2",1.,0.),
 ("prate","prate.mon.mean.nc","Kg/m^2/s",86400.,0.),
)
BASE="https://psl.noaa.gov/thredds/fileServer/Datasets/ncep.reanalysis.derived/surface_gauss/"
def sha(p):
 h=hashlib.sha256()
 with open(p,"rb") as f:
  for b in iter(lambda:f.read(2**20),b""):h.update(b)
 return h.hexdigest()
def prepare(src,out):
 out.mkdir(parents=True,exist_ok=False)
 reference=[y*100+m for y in range(1991,2021) for m in range(1,13)]
 actual=[201712]+[y*100+m for y in range(2018,2026) for m in range(1,13)]
 arrays=[];meta=[];lat0=lon0=None
 for name,filename,unit,scale,offset in FILES:
  p=src/filename
  with Dataset(p) as d:
   v=d.variables[name];t=d.variables["time"]
   lat=np.asarray(d.variables["lat"][:],float);lon=np.asarray(d.variables["lon"][:],float)
   assert lat.shape==(94,) and lon.shape==(192,) and np.all(np.diff(lat)<0) and np.all(np.diff(lon)>0)
   assert np.allclose(np.diff(lon),1.875,atol=1e-6)
   if lat0 is None:lat0,lon0=lat,lon
   else:assert np.array_equal(lat0,lat) and np.array_equal(lon0,lon)
   assert tuple(v.dimensions)==("time","lat","lon"),v.dimensions
   assert v.units.lower()==unit.lower(),(name,v.units)
   dates=num2date(t[:],t.units,getattr(t,"calendar","standard"))
   keys=[int(z.year*100+z.month) for z in dates]
   assert len(set(keys))==len(keys)
   lut={k:i for i,k in enumerate(keys)}
   assert all(k in lut for k in reference+actual),(name,min(keys),max(keys))
   def read(k):
    a=np.ma.asarray(v[[lut[x] for x in k],:,:],dtype=np.float64).filled(np.nan)
    a[abs(a)>1e30]=np.nan
    return a*scale+offset
   base=read(reference).reshape(30,12,94,192)
   normals=np.mean(base,axis=0)
   vals=read(actual)
   anomaly=vals-normals[np.asarray(actual)%100-1]
   assert anomaly.shape==(97,94,192)
   arrays.append(anomaly)
   meta.append(dict(variable=name,file=filename,url=BASE+filename,sha256=sha(p),bytes=p.stat().st_size,original_units=v.units,
                    long_name=getattr(v,"long_name",""),first_month=min(keys),last_month=max(keys),
                    baseline_missing=int(np.sum(~np.isfinite(base))),actual_missing=int(np.sum(~np.isfinite(vals))),
                    anomaly_missing=int(np.sum(~np.isfinite(anomaly))),min_anomaly=float(np.nanmin(anomaly)),max_anomaly=float(np.nanmax(anomaly))))
 a=np.stack(arrays,axis=-1);assert a.shape==(97,94,192,3)
 p=out/"ncep_r1_anomalies.npz"
 np.savez_compressed(p,months=np.asarray(actual),lat=lat0,lon=lon0,anomaly=a)
 r=dict(source="NOAA PSL NCEP/NCAR Reanalysis 1 derived monthly Gaussian grid",baseline="1991-2020",actual="2017-12 to 2025-12",shape=list(a.shape),units=["degC","W/m2","mm/day"],variables=meta,artifact_sha256=sha(p),public_only=True)
 (out/"receipt.json").write_text(json.dumps(r,indent=2)+"\n")
 print(json.dumps(r,indent=2))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();prepare(a.source,a.out)
