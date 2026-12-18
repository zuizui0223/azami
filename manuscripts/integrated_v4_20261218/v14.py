from docx import Document
from docx.shared import Pt
import json
r=json.load(open('detector14.json'))
assert r['template_rows']==0 and r['images']==1000 and r['double']==250
d=Document('Cirsium_integrated_v13.docx')
def find(t):return next(p for p in d.paragraphs if p.text.startswith(t))
a=find('Table S1   /')
h=a.insert_paragraph_before(style='Heading 2')
b=h.add_run('Independent image audit awaiting human labels')
b.bold=True;b.font.name='Liberation Sans';b.font.size=Pt(13);b.font.color.rgb=find('Training and checkpoint identity').runs[0].font.color.rgb
a.insert_paragraph_before('A separate audit reserved 1,000 images across 323 species and 85 spatial blocks before screening, including 250 assigned to a second reader. We verified image dimensions, identifiers and checkpoint identity. The archived packet contained no adjudicated boxes. The planned comparison uses confidence ≥ 0.25 and one-to-one matching at intersection over union ≥ 0.50. Images with no visible head remain eligible for counting false positives. Only unassessable images are excluded. Detection precision and recall remain unknown.')
a=find('Detection determines which heads')
a.text=a.text.replace('The detector learned from machine-generated boxes.', 'The detector learned from machine-generated boxes. The separate audit lacks adjudicated human labels, so we could not quantify errors against an independent reference.')
a=find('The checkpoint and observation summaries')
a.text='Checkpoint identity, aggregation and audit inputs have been verified. Human labels and adjudication are pending. Keep predictions hidden from readers. The inference package version remains unverified. Confirm data accessions, author lists, declarations and figure permissions before submission.'
d.save('Cirsium_integrated_v14.docx')
