"""Adopt the approved one-panel R1 figure; no other scientific content changes."""
from pathlib import Path
from shutil import copyfile
from docx import Document
from docx.shared import Inches
from docx.oxml.ns import qn
h=Path(__file__).resolve().parent
src=h.parent/'GEB_v40'
if not src.exists():src=h.parent/'v40'
d=Document(src/'Cirsium_GEB_v40_Main.docx')
i=next(i for i,p in enumerate(d.paragraphs) if p.text=='Figure 2')
p=d.paragraphs[i+1]
for r in list(p.runs):
    if r._r.xpath('.//w:drawing'):
        for b in r._r.xpath('.//a:blip'):
            rid=b.get(qn('r:embed'))
            if rid:d.part.drop_rel(rid)
        r._r.getparent().remove(r._r)
p.add_run().add_picture(str(h/'Fig2.png'),width=Inches(6.52))
p=d.paragraphs[i+2]
assert p.text.startswith('Figure 2. Climatic affinity') and len(p.runs)==3 and p.runs[1].text=='Cirsium'
p.runs[0].text='Figure 2. Climatic affinity and shared floral variation among 29,161 native '
p.runs[2].text=' taxon pairs worldwide. Hexagons show pair counts on a logarithmic colour scale, and points show unadjusted mean three-dimensional floral-density overlap within bins of five-dimensional climatic affinity. Pair numbers vary from 23,716 in the lowest-affinity bin to 29 in the highest-affinity bin. The adjusted contrast is the model-derived change in floral overlap in percentage points (pp) from climatic affinity 0 to 0.9 at fixed covariates, with its 95% deletion interval.'
d.save(h/'Cirsium_GEB_v41_Main.docx')
for name in ('Supporting','Cover_letter_DRAFT'):
    for ext in ('docx','pdf'):
        copyfile(src/f'Cirsium_GEB_v40_{name}.{ext}',h/f'Cirsium_GEB_v41_{name}.{ext}')
