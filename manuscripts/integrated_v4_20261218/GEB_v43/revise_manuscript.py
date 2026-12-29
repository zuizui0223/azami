"""Layout-only revision of verified v42: five main figures and relabelled references."""
import argparse, re, shutil
from pathlib import Path
from copy import deepcopy
from docx import Document
from docx.shared import Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.text.paragraph import Paragraph

def replace_run(p,old,new):
    hits=0
    for r in p.runs:
        if old in r.text:
            hits+=r.text.count(old);r.text=r.text.replace(old,new)
    assert hits==1,(p.text,old,hits)

def split_cap1(p):
    # Existing first caption's italic taxon name is retained.
    replace_run(p,'Figure 1. Photographic phenotyping at global scale. (a) Archived ',
                'Figure 1. Photographic measurement of continuous flower-head traits. Archived ')
    tail=p.runs[-1]
    assert ' (b) Native cohort' in tail.text
    tail.text=tail.text.split(' (b) Native cohort',1)[0]

def insert_before(ref,prototype):
    element=deepcopy(prototype._p)
    ref._p.addprevious(element)
    return Paragraph(element,ref._parent)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--prior',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    d=Document(a.prior/'Cirsium_GEB_v42_Main.docx')
    ps=list(d.paragraphs)
    orig=[p.text for p in ps]
    assert len(ps)==130 and [ps[i].text for i in (118,121,124,127)]==['Figure 1','Figure 2','Figure 3','Figure 4']
    edits={25:[('Fig. 1a','Fig. 1')],28:[('Fig. 1b','Fig. 2a')],
           42:[('Fig. 1a,b','Figs. 1 and 2a')],44:[('Fig. 2','Fig. 3')],
           46:[('Fig. 3a,b','Fig. 4a,b')],47:[('Fig. 3c','Fig. 4c'),('Fig. 3d','Fig. 4d')],
           50:[('Fig. 4','Fig. 5'),('Fig. 1c,d','Fig. 2b,c')],68:[('Fig. 4','Fig. 5')]}
    for idx,changes in edits.items():
        for old,new in changes:replace_run(ps[idx],old,new)
    # Existing v42 figure 2/3/4 artwork is unchanged. Relabel headers and captions.
    for idx,old,new in [(121,2,3),(124,3,4),(127,4,5)]:
        replace_run(ps[idx],f'Figure {old}',f'Figure {new}')
        replace_run(ps[idx+2],f'Figure {old}.',f'Figure {new}.')
    # Reuse original paragraph style and inline placement.
    ps[119].clear();ps[119].alignment=WD_ALIGN_PARAGRAPH.CENTER
    ps[119].add_run().add_picture(str(a.out/'Fig1.png'),width=Mm(166))
    ps[119].paragraph_format.keep_with_next=True
    split_cap1(ps[120])
    heading=insert_before(ps[121],ps[118]);replace_run(heading,'Figure 1','Figure 2')
    image=insert_before(ps[121],ps[119]);image.clear();image.alignment=WD_ALIGN_PARAGRAPH.CENTER
    image.add_run().add_picture(str(a.out/'Fig2.png'),width=Mm(166))
    image.paragraph_format.keep_with_next=True
    cap=insert_before(ps[121],ps[120]);cap.clear()
    cap.add_run('Figure 2. Geographical coverage of the analytical cohorts. (a) Native R1 cohort (241 taxa, 157,493 observations); 5° cell counts ≥5; 157,379 observations mapped. The R2 subset includes 63 taxa, 7,112 taxon–cell combinations and 153,527 observations; its locations are not mapped separately. (b,c) Native and introduced observations used in R3 for ')
    cap.add_run('Cirsium arvense').italic=True
    cap.add_run(' and ')
    cap.add_run('C. vulgare').italic=True
    cap.add_run(', respectively. Cells with at least five records per range show 160,551 of 160,762 observations; cells qualifying in both range classes are split diagonally. All maps use Lambert cylindrical equal-area projection, Natural Earth land and equatorial scale bars; 5° cells are for visualization only.')
    final=list(d.paragraphs)
    assert [p.text for p in final if p.style.name=='Heading 2' and re.fullmatch(r'Figure \d',p.text)]==[f'Figure {n}' for n in range(1,6)]
    assert sum(bool(p._p.xpath('.//w:drawing')) for p in final)==5
    # All body paragraphs other than the enumerated figure-reference edits have identical text.
    for i,p in enumerate(ps[:118]):
        expected=orig[i]
        for old,new in edits.get(i,[]):expected=expected.replace(old,new,1)
        assert p.text==expected
    assert 'Fig. 5' in ps[50].text and 'Fig. 2b,c' in ps[50].text
    d.save(a.out/'Cirsium_GEB_v43_Main.docx')
    # Supplement has its own independent Fig. S1.1 numbering and no main figure references.
    for ext in ('docx','pdf'):
        shutil.copyfile(a.prior/f'Cirsium_GEB_v42_Supporting.{ext}',a.out/f'Cirsium_GEB_v43_Supporting.{ext}')

if __name__=='__main__':main()
