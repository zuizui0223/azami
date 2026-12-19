import csv, re, fitz
from docx import Document
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from pathlib import Path
def get(v):return Document('Cirsium_integrated_v%d.docx'%v)
a,b=get(12),get(13)
def tables(x):return [[[c.text for c in row.cells] for row in t.rows] for t in x.tables]
assert tables(a)==tables(b)
assert [i.image.sha1 for i in a.part.package.image_parts]==[i.image.sha1 for i in b.part.package.image_parts]
def section(d,start,end):
 lines=[p.text for p in d.paragraphs]
 return lines[next(i for i,l in enumerate(lines) if l.startswith(start)):next(i for i,l in enumerate(lines) if l.startswith(end))]
for x,y in [('Part I   /','Discussion   /'),('Discussion   /   Protection','Discussion   /   Expansion'),('Conclusion','References   /')]:
 assert section(a,x,y)==section(b,x,y)
refs=list(csv.reader(open('references12.psv'),delimiter='|'))
links={r.target_ref for r in b.part.rels.values() if r.reltype==RT.HYPERLINK}
assert len(refs)==len(links)==32
source=' '.join(section(b,'From radiation','References   /')+section(b,'Supplement S0   /','Author map   /'))
source=source.replace('Mogford 1974a, 1974b','Mogford 1974a, Mogford 1974b').replace('Carmona et al. 2016, 2019','Carmona et al. 2016, Carmona et al. 2019')
for key,title,journal,url in refs:
 assert key.replace('(','').replace(')','') in source,key
 assert (url if url.startswith('https') else 'https://doi.org/'+url) in links
pdf=fitz.open('Cirsium_integrated_v13.pdf')
assert len(pdf)==33
assert {l['uri'] for p in pdf for l in p.get_links()}==links
assert all(p.get_text().strip() and '�' not in p.get_text() for p in pdf)
print('Verified 32 cited works and 32 matching Word/PDF links, unchanged tables, images, results, R2 discussion and conclusion.')
import json
r=json.load(open('audit13.json'))
assert r['weight_sha256'] in source
for x in r['traits'].values():
 assert x['count_or_median_mismatches']==0
 for k in ['obs_with_multiple_usable_photos','different_from_median_of_photo_medians','obs_checked_including_missing']:
  assert f'{x[k]:,}' in source
assert sum(r['summary'][k] for k in ['n_detected_photos','n_no_detection_photos','n_failed_screening_photos'])==r['summary']['n_queue_photos']
print('Checkpoint and aggregation receipt verified.')
