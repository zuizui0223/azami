"""Assemble the completed v39 only after the focal-map replay returns."""
from pathlib import Path
from copy import deepcopy
from docx import Document
from docx.shared import Inches,Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
h=Path(__file__).resolve().parent
src=h.parent/'GEB_v38'
if not src.exists():src=h.parent/'v38'
def sub(p,old,new):
    for r in p.runs:
        if old in r.text:
            r.text=r.text.replace(old,new);return True
    if old not in p.text:return False
    raise ValueError((old,p.text))
def paragraph(d,prefix):
    return next(x for x in d.paragraphs if x.text.startswith(prefix))
def replace_image(d,n,file):
    a=d.paragraphs
    p=a[a.index(next(x for x in a if x.text==f'Figure {n}'))+1] if False else a[next(i for i,x in enumerate(a) if x.text==f'Figure {n}')+1]
    for r in list(p.runs):
        if r._r.xpath('.//w:drawing'):
            for b in r._r.xpath('.//a:blip'):
                rid=b.get(qn('r:embed'))
                if rid:d.part.drop_rel(rid)
            r._r.getparent().remove(r._r)
    p.add_run().add_picture(str(file),width=Inches(6.52))
def replace(p,s):
    fmt=deepcopy(p.runs[0]._r.rPr) if p.runs else None
    for r in p.runs:r._r.getparent().remove(r._r)
    r=p.add_run(s)
    if fmt is not None:r._r.insert(0,fmt)
d=Document(src/'Cirsium_GEB_v38_Main.docx')
if not any(p.text.startswith('Running title:') for p in d.paragraphs):
    p=paragraph(d,'Abstract').insert_paragraph_before('Running title: Floral diversity in thistles')
    p.alignment=WD_ALIGN_PARAGRAPH.CENTER;p.paragraph_format.space_after=Pt(4);p.runs[0].font.size=Pt(10)
sub(paragraph(d,'We averaged usable'),'Appendix S1.','Appendix S1 in Supporting Information.')
sub(paragraph(d,'We partitioned the trace'),'Appendix S1.','Appendix S1 (Fig. S1.1; Table S1.1).')
sub(paragraph(d,'From 777,766'),'777,766 field photographs','777,766 queued field photographs')
sub(paragraph(d,'Across 29,161'),'Appendix S3).','Appendix S3; Table S3.1).')
p=paragraph(d,'We calculated taxon-by-cell medians')
sub(p,' and 5° (31 taxa, 814 combinations from 132,998 observations)','')
sub(p,'The original Holm assessment across 30 tests is retained in Appendix S3, alongside a retrospective three-contrast Holm sensitivity analysis focused on ecological predictions.','We report all 15 pointwise intervals at 1°; multiplicity assessments are described in Appendix S3.')
p=paragraph(d,'Within taxa, heads faced')
sub(p,' at 1°. Both retained their directions at 5°, although the radiation interval included zero and spatial checks weakened the rainfall association.','; spatial checks weakened the rainfall association.')
p=paragraph(d,'Chroma increased with precipitation')
sub(p,'At 1°, the three focal pointwise intervals excluded zero (Fig. 3d).','The three focal pointwise intervals excluded zero (Fig. 3d).')
p=paragraph(d,'Figure 3. Regional climatic')
sub(p,'positive chroma','higher chroma')
old='(d) All 15 standardized partial coefficients at 1°. Outlines identify the three focal contrasts; these alone have pointwise 95% intervals excluding zero. Estimates and intervals at both resolutions, including the original multiplicity assessment, are in Table S3.2 and Appendix S3.'
new='(d) Standardized partial coefficients for all 15 combinations of traits and climatic axes at 1°, with pointwise 95% intervals and a zero reference line. Filled points identify the three focal associations. The multiplicity assessments are in Appendix S3.'
sub(p,old,new)
replace_image(d,3,h/'Fig3.png')
# Map panels use the exact R3 cohorts and 5-degree cells for display only.
p=paragraph(d,'Figure 1. Photographic')
sub(p,'arrow is the image reference.','arrow is the image reference; example crop not to physical scale.')
p.add_run(' (c,d) Native and introduced observations of the two focal species used in R3, respectively for ')
r=p.add_run('C. arvense');r.italic=True
p.add_run(' and ');r=p.add_run('C. vulgare');r.italic=True
p.add_run('. Cells containing at least five records per range are displayed; cells containing records in both range classes are split diagonally. Grid size is for visualization only.')
replace_image(d,1,h/'Fig1.png')
p=paragraph(d,'Native and introduced floral distributions overlapped')
p.add_run(' The geographical coverage of these cohorts is shown in Fig. 1c,d.')
d.save(h/'Cirsium_GEB_v39_Main.docx')
si=Document(src/'Cirsium_GEB_v38_Supporting.docx')
for p in si.paragraphs:
    for r in p.runs:
        new=r.text.replace('Fig. S1a','Fig. S1.1a').replace('Fig. S1;','Fig. S1.1;').replace('Figure S1. Independent','Figure S1.1. Independent')
        if new!=r.text:r.text=new
p=paragraph(si,'Focal climatic contrasts.')
p.add_run(' With the 1° family fixed to all 15 combinations, two-sided conditional-normal Holm-adjusted P values were 0.536, 0.209 and 0.00761 for the three focal contrasts, respectively. The previously reported 5° model is archived with v38; it is not a second primary resolution.')
# All 15 current intervals appear in Fig. 3d, so a duplicate three-row table is unnecessary.
p=paragraph(si,'Table S3.2.')
p._element.getparent().remove(p._element)
t=si.tables[-1];assert 'Regional gradient' in t.rows[0].cells[0].text
t._element.getparent().remove(t._element)
si.save(h/'Cirsium_GEB_v39_Supporting.docx')
