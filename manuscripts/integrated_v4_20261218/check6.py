from docx import Document
import csv
d=Document('Cirsium_integrated_v6.docx')
a=Document('Cirsium_integrated_v5.docx')
txt=' '.join(p.text for p in d.paragraphs)
for p in a.paragraphs:
 if p.text.startswith(('Across 242 thistle','The size of the association','Geographical isolation','Variation in local pollinator','We found no precise','The tendency towards','The association with radiation','Exposure can also','Several mechanisms','Over longer periods')):
  assert p.text in txt
for value in ['70.5%', '99.98%', '98.58%', '99.39–99.66%', '−11.96%' if '−11.96%' in txt else '11.96% lower', '−1.11%', '−0.041','−0.155','0.001, −0.063','6.86 percentage points']:
 assert value in txt,value
for j in range(5):
 assert d.tables[j].cell(0,0).text.startswith('Table '+str(j+1))
r2=open('r2.txt').read()
for row in d.tables[1].rows[1:]:
 for x in row.cells[1:]:
  for num in x.text.replace('(','').replace(')','').replace(',','').split():
   assert num in r2,num
for r in csv.DictReader(open('transfer.csv')):
 j=1+2*int(r['model']=='ridge')+int('vulgare' in r['species'])
 for k in (['estimate','low','high'] if r['metric']=='gap' else ['estimate']):
  assert ('%.2f'%float(r[k])).replace('-','−') in d.tables[4].cell(j,2 if r['metric']=='gap' else 1).text
assert len(d.inline_shapes)==5
print('PASS: Part I discussion, range metrics, table order, R2 estimates and endpoints, transfer table and five images.')
