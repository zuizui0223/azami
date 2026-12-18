from docx import Document
import csv,math
a=Document('Cirsium_integrated_v6.docx')
d=Document('Cirsium_integrated_v11.docx')
text=' '.join(p.text for p in d.paragraphs)
def contents(t):return [[c.text for c in row.cells] for row in t.rows]
for i in range(2):assert contents(a.tables[i])==contents(d.tables[i])
for p in a.paragraphs:
 if p.text.startswith(('Across 242 thistle','The size of the association','Geographical isolation','Variation in local pollinator','We found no precise','The tendency towards','The association with radiation','Exposure can also','Several mechanisms','Over longer periods','Two biological routes','At broader scales','A test of the stress')):assert p.text in text
for phrase in ['−0.155','sixfold','6.84','6.44','11.96%','six times','−0.041','1.20 (1.05','−1.11%','R_METHOD','R_RESULT','R_GAIN','R_TABLE','99.39–99.66%']:
 assert phrase not in text+str([contents(t) for t in d.tables]),phrase
for value in ['83.8%','89.2%','68.5%','93.8%','95.5%','97.4%','97.8%','70.5%','95% probability']: assert value in text,value
main=text.split('References   /')[0]
assert 'equivalence' not in main and 'covariance matrix differed' not in main
assert len(d.inline_shapes)==5
rows=list(csv.DictReader(open('r_hv_summary.csv')))
assert len(rows)==8
for r in rows:
 if r['scope']=='conditional':
  assert int(r['n']) in range(120,129)
  assert f"{float(r['mean_ratio']):.3f}" in str(contents(d.tables[3]))
print('PASS R1/R2 tables, retained discussions, exclusions, supplement split, five figures and all R conditional ratios')
assert all(r['package']=='3.1.7' for r in rows)
for r in rows:
 n=int(r['n'])
 assert abs(float(r['fraction_above_one'])*n-round(float(r['fraction_above_one'])*n))<1e-7
 assert min(float(r['rep0']),float(r['rep1']))-1e-7 <= float(r['mean_ratio']) <= max(float(r['rep0']),float(r['rep1']))+1e-7
 assert r['scope']!='marginal' or n==8
 if r['species']=='CV' and r['scope']=='conditional':
  assert float(r['gain'])>1 and float(r['loss'])>1
assert 'layoutcheck' not in text
print('Checked R version, quadrature counts, replication bounds and CV density direction.')
old=Document('Cirsium_integrated_v8.docx')
assert [contents(t) for t in d.tables if not t.cell(0,0).text.startswith("Species, split")]==[contents(t) for t in old.tables]
assert len(old.inline_shapes)==len(d.inline_shapes)
assert all(any(p.text==q.text for q in d.paragraphs) for p in old.paragraphs if p.text.startswith(('The tendency towards','Two biological routes','Across regions within taxa, the image')))
for t in ('0.903 and 0.855','14 and 6 of 128','84 of 126','86 of 126','74% to about 5%','over evolutionary time','over ecological time','may therefore underestimate'): assert t in text
print('All pre-existing tables unchanged, both time scales and adjusted estimates present.')
x=list(csv.DictReader(open('holdouts10.csv')))
for target,bounds,n in [('random',(0.12,1.10),5),('far',(-0.36,0.07),8),('introduced',(-0.70,-0.16),5)]:
 rows=[r for r in x if r['target']==target and r['method']=='500']
 assert len(rows)==8 and sum(float(r['lo'])<=0<=float(r['hi']) for r in rows)==n
 assert tuple(round(f(float(r['pct']) for r in rows),2) for f in [min,max])==bounds
y=list(csv.DictReader(open('matches10.csv')))
assert len(y)==10 and all(float(r['delta_hi500'])>0 for r in y)
assert [(r['species'],r['split'],r['clim']) for r in y if float(r['delta_lo500'])>0]==[('vulgare','W','False')]

v10=Document('Cirsium_integrated_v10.docx')
assert [contents(t) for t in v10.tables]==[contents(t) for t in d.tables]
def section(doc,start,end):
 lines=[p.text for p in doc.paragraphs]
 return lines[lines.index(start):lines.index(end)]
for start,end in [('Species boundaries capture only part of floral diversity','Discussion   /   Expansion within species'), ('Methods   /   Comparing distributions','Geographic control   /   Weak transfer within native ranges'),('References   /   Author review','Author map   /   The two spaces')]:
 assert section(v10,start,end)==section(d,start,end)
assert [s.image.sha1 for s in v10.part.package.image_parts]==[s.image.sha1 for s in d.part.package.image_parts]
assert 'One hypothesis is' in main and 'may accumulate over evolutionary time' not in main
print('Verified all v10 tables and images, R1/R2 discussion, methods, results and supplements.')
