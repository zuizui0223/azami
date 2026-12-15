"""Five annual climatic predictors derived from WorldClim 2.1, 10 arc minutes."""
import numpy as np
if __name__=='__main__':
    import rasterio,hashlib,requests,zipfile
    HASHES={'tavg':'5e567dcfe94379b94229492849ce91078b1c6e5210aaf435fba449fae6b95405','prec':'1090f578f6402672a2b6438e252156f6cf867a25002a8ad6ffcbfa19e516ddc6','srad':'c72ee7f4f9a0eb4b5f6cd7a003eddc05bda22a2e5666d968ed4e817fd36b9026'}
    frames=[]
    for axis in ['tavg','prec','srad']:
        raw=requests.get('https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_'+axis+'.zip',timeout=240).content
        assert hashlib.sha256(raw).hexdigest()==HASHES[axis]
        from io import BytesIO
        with zipfile.ZipFile(BytesIO(raw)) as ar:
            ims=[]
            for path in sorted(k for k in ar.namelist() if k.endswith('.tif')):
                with rasterio.MemoryFile(ar.read(path)) as mem,mem.open() as ds:
                    assert ds.shape==(1080,2160)
                    ims.append(ds.read(1,masked=True).astype(float).filled(np.nan))
            assert len(ims)==12
            data=np.array(ims)
            frames.append(data.mean(0))
            if axis=='tavg':frames.append(data.std(0))
            if axis=='prec':frames.append(data.std(0)/(data.mean(0)+1))
    grid=np.stack(frames,axis=-1)
    valid=np.isfinite(grid).all(2)
    np.savez_compressed('annual.npz',valid=valid,x=grid[valid].astype('float32'))
