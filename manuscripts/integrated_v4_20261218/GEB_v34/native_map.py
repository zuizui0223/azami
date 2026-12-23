"""Aggregate native cohort geographic cells exactly as R1; no IDs or coordinates exported."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_v143_v18_regional_covariance as M
a=argparse.ArgumentParser()
for k in ['source','receipt','out']:a.add_argument('--'+k,type=Path,required=True)
a=a.parse_args();d,_=M.load_source(a.source,a.receipt,M.EXTRA)
assert (len(d),d.accepted_key.nunique())==(157822,242)
g=d.assign(lat_bin=np.clip(np.floor((d.latitude+90)/5),0,35).astype(int),lon_bin=np.clip(np.floor((d.longitude+180)/5),0,71).astype(int)).groupby(['lat_bin','lon_bin']).size().rename('records').reset_index()
assert int(g.records.sum())==157822
a.out.mkdir(parents=True,exist_ok=True)
g[g.records>=5].to_csv(a.out/'native_map.csv',index=False)
print('native observation count',len(d),'taxa',d.accepted_key.nunique(),'displayed',g.loc[g.records>=5,'records'].sum(),flush=True)
