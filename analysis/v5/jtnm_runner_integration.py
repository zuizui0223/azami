"""Pinned-source JTNM integration, no source acquisition or workflow dispatch."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
try:
    from . import jtnm_chroma_pairwise as P
    from . import jtnm_high_chroma_quantiles as Q
except ImportError:
    import jtnm_chroma_pairwise as P
    import jtnm_high_chroma_quantiles as Q
try:
    from . import jtnm_fixed_bin_handoff as H
except ImportError:
    import jtnm_fixed_bin_handoff as H

SPECS = {
    'pr259': dict(sha='a9cc936d4921422e28dc23b85dfdd8e2a472ed5be5907e260b348abb4346dfbd', cases=192, rows=480,
                  status='COMPLETE', original_rows={'support':480,'transport':138240}),
    'pr310': dict(sha='cb8e2fbe734facf344d7bfd4301b1f570877b9a986d657c0e66fd7ac44af0f4a', cases=24, rows=96,
                  status='COMPLETE_CV_REGIONAL_STANDARDIZATION', original_rows={'scores':288,'cells':423102,'joint_replay':128}),
}
BASE_KEYS=('species','comparison','scale','region','continent','background','weight')
KEYS={'pr259':BASE_KEYS+('resolution','measure','representation'), 'pr310':BASE_KEYS+('adjustment','panel')}
STANDARD={('bilateral_full','all'),('four_way','all'),('four_way','0'),('four_way','1')}
NATIVE={('bilateral_full','native_split_0_vs_1')}
FIELDS={'status','common_mass','eligible_cells','reference_retained','target_retained','forward_conditional_TV','pooled_joint_TV',
        'reverse_standardized_TV','reverse_common_trait_mass','reverse_own_TV','reverse_own_common_trait_mass'}
FIELDS |= {a+'_'+b for a in ('reference','target','delta') for b in ('mean','within','between','pooled','f')}

class Session:
    """Only consumes prebuilt, checksum-pinned aggregate benchmarks. No network."""
    def __init__(self, kind, folder):
        self.kind=kind;self.spec=SPECS[kind];self.keys=KEYS[kind]
        data=(Path(folder)/(kind+'.json')).read_bytes()
        self.sha=hashlib.sha256(data).hexdigest()
        if self.sha!=self.spec['sha']:raise ValueError('benchmark checksum mismatch')
        records=json.loads(data);self.expected={};self.result={}
        for r in records:
            if set(r['meta'])!=set(self.keys):raise ValueError('benchmark metadata schema')
            key=self.key(r['meta'])
            if key in self.expected:raise ValueError('duplicate benchmark case')
            self.expected[key]=r['expected']
        if len(self.expected)!=self.spec['cases']:raise ValueError('benchmark roster mismatch')

    @classmethod
    def from_env(cls,kind):
        folder=os.environ.get('JTNM_BENCHMARK_DIR')
        if not folder:raise ValueError('JTNM_BENCHMARK_DIR must identify permitted aggregate benchmarks')
        return cls(kind,folder)

    def key(self,meta):
        return tuple(meta[k] for k in self.keys)

    def start(self,meta):
        key=self.key(meta)
        if key in self.result:raise ValueError('duplicate JTNM case')
        if key not in self.expected:raise ValueError('unexpected JTNM case')
        return key,self.expected[key]

    def collect(self,key,meta,rows):
        expected=NATIVE if self.kind=='pr259' and meta['comparison']=='native_split_observer' else STANDARD
        actual={(r['support'],r['panel']) for r in rows}
        if actual!=expected or len(rows)!=len(expected):raise ValueError('summary panel roster mismatch')
        output=[]
        for r in rows:
            # The adapter's panel key is the observer panel; the original PR310
            # date panel is preserved independently in the benchmark case metadata.
            for k in self.keys:
                if k!='panel' and r[k]!=meta[k]:raise ValueError('summary metadata mismatch')
            summary={k:r[k] for k in FIELDS if k in r}
            summary.update(support=r['support'],observer_panel=r['panel'])
            if summary['status'] not in ('descriptive','no_common_support'):raise ValueError('unknown support status')
            if summary['status']=='descriptive':
                if not (0<summary['common_mass']<=1+H.ATOL):raise ValueError('invalid common mass')
                for a in ('reference','target'):
                    f=np.asarray(summary[a+'_f']);H.close(f.sum(),1.)
                    if f.shape!=(27,) or (f<-H.ATOL).any():raise ValueError('invalid joint probabilities')
                    H.close(np.asarray(summary[a+'_within'])+np.asarray(summary[a+'_between']),summary[a+'_pooled'])
            elif summary['common_mass']!=0:raise ValueError('unsupported case has nonzero mass')
            # The new variance decomposition is a closed aggregate-only schema.
            # Never silently drop it at the serialization boundary.
            if summary['status']=='descriptive':
                d=r.get('chroma_variance')
                if not isinstance(d,dict) or set(d)!={'all_climate_support','positive','strict','high_quantiles'}:
                    raise ValueError('missing or invalid chroma variance decomposition')
                base={'common_mass','support_fraction','eligible_cells','reference_within_state','target_within_state',
                      'reference_between_state','target_between_state','delta_within_state','delta_between_state',
                      'reference_total','target_total','delta_total','reference_state_mass','target_state_mass'}
                extra={'status','frequency_within','frequency_between','conditional_variance','conditional_mean',
                       'frequency_total','conditional_moment_total','pairwise'}
                for tag in ('all_climate_support','positive','strict'):
                    v=d[tag]
                    if tag=='all_climate_support':
                        if set(v)!=base:raise ValueError('invalid full-support variance schema')
                    elif v.get('status')=='no_state_support':
                        if set(v)!={'status','common_mass','support_fraction','eligible_cells'}:raise ValueError('invalid unsupported variance schema')
                    elif v.get('status')!='descriptive' or set(v)!=base|extra:
                        raise ValueError('invalid state-support variance schema')
                    if v.get('status')!='no_state_support':
                        for a in ('reference','target'):
                            if np.asarray(v[a+'_state_mass']).shape!=(3,):raise ValueError('invalid state masses')
                            H.close(sum(v[a+'_state_mass']),1.)
                            H.close(v[a+'_within_state']+v[a+'_between_state'],v[a+'_total'])
                        H.close(v['delta_total'],v['target_total']-v['reference_total'])
                    if tag!='all_climate_support' and v.get('status')=='descriptive':
                        H.close(v['frequency_total']+v['conditional_moment_total'],v['delta_total'])
                        P.validate(v)
                full=d['all_climate_support']
                H.close(full['reference_total'],summary['reference_within'][0][0])
                H.close(full['target_total'],summary['target_within'][0][0])
                Q.validate(d['high_quantiles'],full['common_mass'],d['strict']['common_mass'])
                summary['chroma_variance']=d
            elif 'chroma_variance' in r:
                raise ValueError('unsupported climate case contains variance decomposition')
            # Reject nonfinite values before completion. JSON contains aggregates only.
            json.dumps(summary,allow_nan=False)
            output.append(summary)
        case=dict(zip(self.keys,key))
        if self.kind=='pr310':case['date_panel']=case.pop('panel')
        self.result[key]=dict(case=case,summaries=output)

    def add259(self,meta,codes,weights,y,lab,uid,fold,k,cut):
        if self.kind!='pr259':raise ValueError('incorrect session')
        key,expected=self.start(meta)
        rows=H.run259(meta,codes,weights,y,lab,uid,fold,k,cut,expected)
        self.collect(key,meta,rows)

    def add310(self,meta,pc,weights,y,lab,uid,fold,component,years,cut):
        if self.kind!='pr310':raise ValueError('incorrect session')
        key,expected=self.start(meta)
        rows=H.run310(meta,pc,weights,y,lab,uid,fold,component,years,cut,expected)
        self.collect(key,meta,rows)

    def finish(self,out):
        out=Path(out)
        receipt_bytes=(out/'receipt.json').read_bytes();old=json.loads(receipt_bytes)
        if old.get('status')!=self.spec['status'] or old.get('source')!=161089 or old.get('aggregate_only') is not True:
            raise ValueError('original receipt not complete')
        if any(old['rows'].get(k)!=v for k,v in self.spec['original_rows'].items()):raise ValueError('original output counts differ')
        if set(self.result)!=set(self.expected):raise ValueError('incomplete JTNM case roster')
        cases=[self.result[k] for k in sorted(self.result)]
        n=sum(len(x['summaries']) for x in cases)
        if n!=self.spec['rows']:raise ValueError('JTNM summary count mismatch')
        payload=dict(status='COMPLETE_JTNM_DIRECT',source=161089,runner=self.kind,aggregate_only=True,
                     benchmark_sha256=self.sha,original_receipt_sha256=hashlib.sha256(receipt_bytes).hexdigest(),
                     cases=len(cases),summary_rows=n,descriptive_rows=sum(r['status']=='descriptive' for x in cases for r in x['summaries']),
                     results=cases)
        # No COMPLETE marker on partial writes; never replace a prior output.
        dest=out/'jtnm_direct.json';tmp=out/'jtnm_direct.json.tmp'
        if dest.exists():raise FileExistsError(dest)
        with tmp.open('x') as f:json.dump(payload,f,allow_nan=False,sort_keys=True);f.write('\n')
        try:
            os.link(tmp,dest)
        finally:tmp.unlink()

def folds_from_frames(frames, users, fold_fn):
    """PR310 passes integer observer codes. Hash original names, never codes."""
    if len(frames)!=2 or len(users)!=2:raise ValueError('two arms required')
    names=[np.asarray(f.user_id.astype(str).to_numpy(),str) for f in frames]
    codes=[np.asarray(v,str) for v in users]
    if any(a.shape!=b.shape for a,b in zip(names,codes)):raise ValueError('observer alignment shape')
    a=np.concatenate(names);b=np.concatenate(codes)
    if len(np.unique(np.column_stack((a,b)),axis=0))!=len(np.unique(a)) or len(np.unique(a))!=len(np.unique(b)):
        raise ValueError('observer code/name grouping mismatch')
    v,ix=np.unique(a,return_inverse=True)
    z=np.asarray([fold_fn(s) for s in v])
    if not np.isin(z,[0,1]).all():raise ValueError('original observer fold must be binary')
    z=z[ix]
    return names,[z[:len(names[0])],z[len(names[0]):]]
