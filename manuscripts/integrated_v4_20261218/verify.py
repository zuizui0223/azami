from pathlib import Path
import csv, hashlib, math
root = Path(__file__).resolve().parent
for line in (root/'SHA256SUMS').read_text().splitlines():
    digest, filename = line.split('  ',1)
    assert hashlib.sha256((root/filename).read_bytes()).hexdigest()==digest, filename

def read(name):
    with (root/name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

pairs = read('pairwise.csv')
assert len(pairs)==54
for row in pairs:
    assert math.isclose(float(row['intro'])-float(row['native']),float(row['delta']),abs_tol=1e-10)
    assert (float(row['p05'])<.05)==(float(row['edge'])<.05)
for joint in read('joint.csv'):
    group = [r for r in pairs if all(r[k]==joint[k] for k in ('mode','cluster','species'))]
    assert len(group)==3
    for k in ('edge','p02','p03','p05'):
        assert max(float(r[k]) for r in group)==float(joint[k])
for mode,n in [('primary',0),('equal_1deg',3),('climate3',2),('climate4',2)]:
    sub=[r for r in pairs if r['mode']==mode and r['cluster']=='5deg']
    assert len(sub)==6 and sum(float(r['p05'])>=.05 for r in sub)==n
    assert all(abs(float(r['delta']))<.05 for r in sub)
print('Checksums and all 54 pairwise comparisons verified.')
