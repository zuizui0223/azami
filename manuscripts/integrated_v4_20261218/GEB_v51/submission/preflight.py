"""Non-mutating check of manuscript lock and author-side draft materials."""
import hashlib,json,re
from pathlib import Path
from docx import Document
from pypdf import PdfReader
P=Path(__file__).resolve().parent
D=P.parent
TITLE='Climate and floral diversity in thistles: evidence for convergence across species and conservatism after introduction'
def norm(s):return ' '.join(s.split())
for line in (D/'SHA256SUMS').read_text().splitlines():
 sha,name=line.split(maxsplit=1); f=D/name
 assert hashlib.sha256(f.read_bytes()).hexdigest()==sha,name
main=Document(D/'Cirsium_GEB_v51_Main.docx')
si=Document(D/'Cirsium_GEB_v51_Supporting.docx')
p=[norm(x.text) for x in main.paragraphs]
assert norm(' '.join(p[:2]))==TITLE
assert norm(si.paragraphs[1].text)==TITLE
run=next(x.split(':',1)[1].strip() for x in p if x.lower().startswith('running title:'))
assert len(run)<40
labels=['Aim','Location','Time period','Major taxa studied','Methods','Results','Main conclusions']
abstract=[]
for label in labels:
 hits=[x for x in p[:15] if x.lower().startswith(label.lower()+':')]
 assert len(hits)==1,label
 abstract.append(hits[0].split(':',1)[1])
words=len(' '.join(abstract).split());assert words<=300
assert len([x for x in D.glob('Fig[1-5].pdf')])==5
cover=Document(P/'Cirsium_GEB_v51_Cover_letter_DRAFT.docx')
assert TITLE in cover.paragraphs[1].text and len(cover.paragraphs[1].text.split())<250
tp=Document(P/'Cirsium_GEB_v51_Title_page_TEMPLATE.docx');assert norm(tp.paragraphs[0].text)==TITLE
for name in ['Cover_letter_DRAFT','Title_page_TEMPLATE']:
 assert len(PdfReader(P/f'Cirsium_GEB_v51_{name}.pdf').pages)==1
# Report metadata without exporting author values. Do not claim anonymization solely from core property presence.
def metadata(d):
 c=d.core_properties
 generic={'','python-docx','author','anonymous'}
 return {'author_field_requires_review':str(c.author).strip().lower() not in generic,'last_modified_by_requires_review':str(c.last_modified_by).strip().lower() not in generic}
availability=[x for x in p if 'data availability' in x.lower() or 'data and code availability' in x.lower() or 'reviewer link' in x.lower() or 'dryad' in x.lower()]
receipt={'scientific_lock_checksums':'PASS','abstract_words':words,'running_title_length':len(run),'five_figures':True,'main_metadata':metadata(main),'si_metadata':metadata(si),'availability_text_detected':bool(availability),'cover_pitch_words':len(cover.paragraphs[1].text.split()),'cover_pdf_pages':1,'title_page_pdf_pages':1,'submission_ready':False,'pending':['confirmed authors and declarations','permissions and material AI disclosure as applicable','actual anonymized reviewer-access data/code and DOI','manual anonymous review of submission files']}
print(json.dumps(receipt,indent=2))
