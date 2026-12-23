from pathlib import Path
from docx import Document
root=Path(__file__).resolve().parent
prior=root.parent/('v29' if (root.parent/'v29').exists() else 'GEB_v29')
src=prior/'inputs'/'Cirsium_GEB_v28_Supporting.docx'
if not src.exists():src=prior.parent/'GEB_v28'/'Cirsium_GEB_v28_Supporting.docx'
d=Document(src)
for sec in d.sections:
 for hdr in [sec.header,sec.first_page_header,sec.even_page_header]:
  for para in hdr.paragraphs:
   if 'FLORAL BIOGEOGRAPHY' in para.text.upper():para.clear()
 for foot in [sec.footer,sec.first_page_footer,sec.even_page_footer]:
  for para in foot.paragraphs:
   for run in para.runs:
    if 'FLORAL VARIATION IN THISTLES' in run.text.upper():run.text=run.text.replace('FLORAL VARIATION IN THISTLES','').replace('Floral variation in thistles','')
d.save(root/'output'/'Cirsium_GEB_v30_Supporting.docx')
