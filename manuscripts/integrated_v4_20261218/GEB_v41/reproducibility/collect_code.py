"""Collect exact entrypoints and static analysis imports from pinned source checkouts."""
import ast, hashlib, json, shutil, sys, zipfile
from pathlib import Path
base=Path(sys.argv[1]); out=Path(sys.argv[2])
roots={
 'r1': ['analysis/v5/part1_grid_free_all_eligible.py','analysis/v5/r1_measurement_support_validation.py','analysis/v4/decode_environment.py'],
 'r2': ['analysis/v5/part1_v143_v18_regional_covariance.py','analysis/v5/verify_v143_r2_real_replay.py','analysis/v4/decode_environment.py'],
 'cross': ['analysis/v5/part1_grid_free_all_eligible.py','analysis/v4/decode_environment.py'],
 'r3': ['analysis/v5/azami_five_kde.py','analysis/v5/part2_availability_standardized_niche.py','analysis/v5/part2_conditional_climate_hypervolume.py','analysis/v5/native_pca_env_fullcoverage.py','analysis/v4/native_introduced_opportunity.py'],
}
pinned={'r1':'a1272dbebde1335b8b9f268603347fe8e5983d40','r2':'d485c24ce0ed63835d46ffd0b7ea735dfc88a6d0','cross':'df84905686ba6201011a7189a9c3c8f9629bbab4','r3':'c1b3048c78a9a89331f1f9fc604695e099c780b5'}
files={}; manifest=[]
for tag, seeds in roots.items():
    src=base/tag
    todo=list(seeds); seen=set()
    while todo:
        name=todo.pop()
        if name in seen: continue
        seen.add(name)
        p=src/name
        if not p.is_file(): raise FileNotFoundError(p)
        b=p.read_bytes(); key=tag+'/'+name; files[key]=b
        manifest.append(dict(path=key,commit=pinned[tag],sha256=hashlib.sha256(b).hexdigest()))
        for node in ast.walk(ast.parse(b)):
            mods=[]
            if isinstance(node,ast.Import): mods=[i.name for i in node.names]
            elif isinstance(node,ast.ImportFrom) and node.module:
                mods=[node.module]+[node.module+'.'+i.name for i in node.names]
            for mod in mods:
                if mod.startswith('analysis.'):
                    candidate=mod.replace('.','/')+'.py'
                    if (src/candidate).is_file() and candidate not in seen: todo.append(candidate)
    if tag=='r2':
        name='analysis/v5/r2_covariance_reference_20261209.csv'
        b=(src/name).read_bytes(); files[tag+'/'+name]=b
        manifest.append(dict(path=tag+'/'+name,commit=pinned[tag],sha256=hashlib.sha256(b).hexdigest()))
# Current figure and helper scripts; paths are explicit, no repository-wide archive.
current=Path(__file__).resolve().parent
for name in ['replay_r3.py','replay_r2_projection.py','validate_aggregates.py','build_aggregate_candidate.py','collect_code.py','source_manifest.json']:
    files['v41/'+name]=(current/name).read_bytes()
for p in [current.parent/'recompose_fig2.py', current.parent/'revise_v41.py', current.parent.parent/'GEB_v33/r1_cross_continent.py',current.parent.parent/'GEB_v33/r2_taxon_replay.py',current.parent.parent/'GEB_v36/overlap_reference_climate.py',current.parent.parent/'GEB_v29/part2_marginal_grids.py']:
    files['v41/'+p.parent.name+'/'+p.name]=p.read_bytes()
for key,b in files.items():
    if key.startswith('v41/'):manifest.append(dict(path=key,commit='v41 submission candidate branch',sha256=hashlib.sha256(b).hexdigest()))
files['source_checksums.json']=(json.dumps(sorted(manifest,key=lambda x:x['path']),indent=2)+'\n').encode()
files['README.txt']=b'Exact entrypoints and static import closure; not a complete executable offline environment. Dynamic dependencies and input metadata require the pinned source checkout. See reproducibility README for restricted source inputs and scope. Not approved for public deposition.\n'
with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED) as z:
    for name,b in sorted(files.items()):
        i=zipfile.ZipInfo(name,date_time=(2026,12,23,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b)
print('Archived',len(manifest),'checksummed code and model-input files')
