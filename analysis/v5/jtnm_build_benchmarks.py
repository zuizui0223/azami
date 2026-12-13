"""Build only permitted aggregate replay targets from the two pinned archives."""
import hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from itertools import product
from jtnm_fixed_bin_handoff import close,margins
KEY259=['species','comparison','scale','region','continent','background','weight','resolution','measure','representation']
KEY310=['species','comparison','scale','region','continent','background','weight','adjustment','panel']
STATES=['joint:'+':'.join(z) for z in product(('low','middle','high'),repeat=3)]
TRAITS=['chroma','angle','outline']

def load(p,sha):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    z=zipfile.ZipFile(p);assert z.testzip() is None
    assert json.load(z.open('receipt.json'))['source']==161089
    return z

def build259(z):
    s=pd.read_csv(z.open('support.csv'),float_precision='round_trip');t=pd.read_csv(z.open('transport.csv'),float_precision='round_trip')
    assert len(s)==480 and len(t)==138240
    s=s[s.representation.isin(['original5','PC3'])].set_index(KEY259);assert len(s)==192
    t=t[t.representation.isin(['original5','PC3']) & t.endpoint.isin(STATES)]
    out=[]
    for key,g in t.groupby(KEY259,sort=True):
        r=s.loc[key]; assert r.status=='complete'
        q=g.set_index(['floor','functional','endpoint']).sort_index();assert q.index.is_unique
        def get(floor,fun,col):return q.loc[(floor,fun),col].reindex(STATES).to_numpy(float)
        d=dict(alpha=float(r.alpha),climate_bins=int(r.climate_bins),native_occupied_bins=int(r.native_occupied_bins),target_occupied_bins=int(r.target_occupied_bins),represented_native_bins=int(r.represented_native_bins),
           reference_full=get('positive','full','reference_frequency'),target_full=get('positive','full','actual'),reference_shared=get('positive','shared','predicted_lower'),target_shared=get('positive','shared','actual'),
           reference_represented_shared=get('represented','shared','predicted_lower'),
           supported_target_mass=float(q.loc[('represented','shared',STATES[0]),'supported_target_mass']))
        close([d['reference_full'].sum(),d['target_full'].sum(),d['reference_shared'].sum(),d['target_shared'].sum()],[1,1,r.alpha,r.alpha]);close(d['reference_shared'],get('positive','shared','predicted_upper'))
        assert (d['reference_represented_shared']<=d['reference_shared']+1e-8).all()
        out.append(dict(meta=dict(zip(KEY259,key)),expected={k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in d.items()}))
    assert len(out)==192;return out

def build310(z):
    t=pd.read_csv(z.open('cells.csv'),float_precision='round_trip');s=pd.read_csv(z.open('scores.csv'),float_precision='round_trip')
    assert len(t)==423102 and len(s)==288
    t=t[t.context=='soil_habitat_3x3_pc3'].copy()
    t['bin']=t.cell.str.extract(r'(pc-?\d+,-?\d+,-?\d+)$',expand=False);assert t.bin.notna().all()
    out=[]
    for key,g in t.groupby(KEY310,sort=True):
        blocks=[]
        for arm in ('N001','I001'):
            p=[];m=[];l=[];u=[]
            for trait in TRAITS:
                q=g[g.outcome==trait].groupby('bin',sort=True)
                p.append(q[arm+'_mass'].sum());l.append(q[arm+'_observers'].max());u.append(q[arm+'_observers'].sum());m.append(q[[arm+f'_joint_{j}' for j in range(3)]].sum().to_numpy(float))
            for j in [1,2]:close(p[0].values,p[j].values);close(l[0].values,l[j].values);close(u[0].values,u[j].values)
            # Remove bins present only in the third arm from the benchmark pair, later jointly.
            P=p[0].to_numpy(float);J=np.stack(m,axis=1);close(J.sum(2),np.repeat(P[:,None],3,axis=1));close(P.sum(),1)
            blocks.append((p[0].index.to_numpy(str),P,J,l[0].to_numpy(int),u[0].to_numpy(int)))
        np.testing.assert_array_equal(blocks[0][0],blocks[1][0]);keep=(blocks[0][1]+blocks[1][1])>0
        d=dict(bins=blocks[0][0][keep].tolist(),mass=[a[1][keep].tolist() for a in blocks],margins=[a[2][keep].tolist() for a in blocks],observer_lower=[a[3][keep].tolist() for a in blocks],observer_upper=[a[4][keep].tolist() for a in blocks])
        out.append(dict(meta=dict(zip(KEY310,key)),expected=d))
    assert len(out)==24;return out

if __name__=='__main__':
    src=Path(sys.argv[1]);dst=Path(sys.argv[2]);dst.mkdir(exist_ok=False)
    with load(src/'azami-16422442150.zip','d0ab6fc740760cad55b0b826bd965eeb6d6b78e0fd06842572e61e6de199db2a') as z:a=build259(z)
    with load(src/'azami-16653607883.zip','20a2546cda7c1f659d25a403b8240f6ccb9382d0cca882f7ce949746a94ec7e5') as z:b=build310(z)
    for name,rows in [('pr259',a),('pr310',b)]: (dst/(name+'.json')).write_text(json.dumps(rows,sort_keys=True,allow_nan=False,separators=(',',':'))+'\n')
    print('PASS',len(a),'PR259 cases,',len(b),'PR310 cases')
