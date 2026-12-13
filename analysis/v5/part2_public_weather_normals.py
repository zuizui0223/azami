"""Recover same-source NCEP monthly normals and reproduce frozen anomaly arrays."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from netCDF4 import Dataset, num2date
from analysis.v5.part2_public_actual_weather import FILES, BASE, sha
PINS={
 "tmax.2m.mon.mean.nc":"711ab32c337119736e67100c70cbe47b7cdca2093d5ce3b6a2cfc96b6aa2be60",
 "dswrf.sfc.mon.mean.nc":"a288249faddac10f23d3340319c5718365bed43533030d66aa573a67c719f318",
 "prate.mon.mean.nc":"0dd5bf2985db448c47b73df2fe0c8000fd75638a9b4c9a91f6a8d905c2517780"}
def array_hash(a):
 return hashlib.sha256(np.ascontiguousarray(a,dtype="<f8").tobytes()).hexdigest()
def run(src,out):
 ref=[y*100+m for y in range(1991,2021) for m in range(1,13)]
 actual=[201712]+[y*100+m for y in range(2018,2026) for m in range(1,13)]
 out.mkdir(parents=True,exist_ok=False)
 norms=[]; anomalies=[]; receipts=[]; lat0=lon0=None
 for name,filename,unit,scale,offset in FILES:
  p=src/filename; h=sha(p); assert h==PINS[filename], "PUBLIC_SOURCE_BYTE_MISMATCH: "+filename
  with Dataset(p) as d:
   v=d.variables[name]; t=d.variables["time"]
   assert tuple(v.dimensions)==("time","lat","lon") and v.units.lower()==unit.lower()
   lat=np.asarray(d.variables["lat"][:],float); lon=np.asarray(d.variables["lon"][:],float)
   assert lat.shape==(94,) and lon.shape==(192,) and np.all(np.diff(lat)<0) and np.all(np.diff(lon)>0)
   if lat0 is None:lat0,lon0=lat,lon
   else:assert np.array_equal(lat,lat0) and np.array_equal(lon,lon0)
   keys=[int(z.year*100+z.month) for z in num2date(t[:],t.units,getattr(t,"calendar","standard"))]
   assert len(set(keys))==len(keys)
   lut={k:i for i,k in enumerate(keys)}
   assert all(k in lut for k in ref+actual)
   def read(k):
    a=np.ma.asarray(v[[lut[x] for x in k],:,:],dtype=np.float64).filled(np.nan)
    a[abs(a)>1e30]=np.nan
    return a*scale+offset
   n=read(ref).reshape(30,12,94,192).mean(0); a=read(actual)-n[np.asarray(actual)%100-1]
   assert np.isfinite(n).all() and np.isfinite(a).all()
   norms.append(n);anomalies.append(a)
   receipts.append(dict(file=filename,sha256=h,units=v.units))
 n=np.stack(norms,axis=-1);a=np.stack(anomalies,axis=-1)
 assert n.shape==(12,94,192,3) and a.shape==(97,94,192,3)
 path=out/"normals.npz"; np.savez_compressed(path,normals=n,lat=lat0,lon=lon0,months=np.arange(1,13))
 receipt=dict(status="PUBLIC_NORMALS_COMPLETE",baseline="1991-2020",source_files=receipts,
              normal_shape=list(n.shape),anomaly_shape=list(a.shape),anomaly_array_sha256=array_hash(a),
              normal_array_sha256=array_hash(n),artifact_sha256=sha(path),public_only=True,
              units=["degC","W/m2","mm/day"])
 (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n");print(json.dumps(receipt,indent=2))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.source,a.out)
