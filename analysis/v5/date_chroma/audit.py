"""Check aggregate resamples and point estimates before upload."""
from pathlib import Path
import numpy as np
import pandas as pd
from .analyze import SP

def audit(boot, primary, reps=499):
    scores=pd.read_csv(primary/"scores.csv")
    shifts=pd.read_csv(primary/"shifts.csv")
    joined=scores.merge(shifts,on=["species","test","model","sample","subset"],validate="one_to_one")
    for sp in SP:
        folder=boot/sp.split()[-1]
        r=pd.read_csv(folder/"refits.csv")
        z=pd.read_csv(folder/"refit_draws.csv")
        assert set(r.species)==set(z.species)=={sp}
        assert len(z)==z.draw.nunique()==reps and len(r)==36
        assert r.replicates.eq(reps).all()
        assert np.isfinite(z.drop(columns="species").to_numpy()).all()
        a=joined[(joined.species==sp)&(joined["sample"]=="joint")&(joined.subset=="all")]
        for row in r.itertuples():
            boot_col=z[row.model+"_"+row.metric]
            np.testing.assert_allclose([row.low,row.high],np.quantile(boot_col,[.025,.975]),atol=1.e-7)
            if not row.model.startswith("drop_"):
                expected=a.loc[a.model==row.model,row.metric].item()
                np.testing.assert_allclose(row.estimate,expected,atol=1.e-7)
        print(sp, "refit checks passed",reps,flush=True)
if __name__=="__main__":
    audit(Path("date_boot"),Path("date_full_aggregates"))
