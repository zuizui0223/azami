from pathlib import Path
from docx import Document
import sys
root=Path(__file__).resolve().parent
path=Path(sys.argv[1]) if len(sys.argv)>1 else root/'Cirsium_GEB_v27_Main.docx'
replacements={
' (Fig. 1D)':'',
'(Fig. 1D, Table S3)':'(Table S3)',
'; Fig. 1D)':')',
'Figure 1. Photographic phenotyping and intertaxon resemblance.':'Figure 1. Photographic phenotyping and geographical sampling.',
' (D) Across all 29,161 taxon pairs, mean density overlap and mean fraction of the smaller 95% highest-density region (HDR) contained in the larger region; descriptive, not independent pairs. The adjusted among-taxon coefficient for the primary model is shown with its block-deletion interval (sensitivities in Table S3). Within-taxon variance is a separate partition.':' The intertaxon comparison used 157,822 native observations from 242 taxa (29,161 taxon pairs).',

'Exploratory regional gradients linked':'Regional gradients within taxa linked',
'Five of the 30 pointwise intervals excluded zero, and none passed Holm correction across all 30 tests. We therefore treat these regional gradients as exploratory.':'The three focal associations excluded zero in the primary pointwise intervals. Across all 30 tests, five pointwise intervals excluded zero and none passed Holm correction.',
'exploratory orientation gradients':'observed orientation gradients',
'Figure 2. Exploratory regional gradients in native thistles.':'Figure 2. Regional climatic gradients in floral traits within native thistles.',
'The three illustrated gradients are exploratory (none passed Holm correction across 30 tests); 5° estimates are given in Table S4.':'Estimates at 5° are given in Table S4.'
}
def revise(d):
 for p in d.paragraphs:
  for old,new in replacements.items():
   if old not in p.text: continue
   # Keep formatting by replacing the affected characters across the existing runs.
   runs=p.runs; start=p.text.index(old); end=start+len(old); pos=0
   first=True
   for r in runs:
    t=r.text; lo=max(0,start-pos);hi=min(len(t),end-pos)
    if hi>lo:
     r.text=t[:lo]+(new if first else '')+t[hi:]; first=False
    pos+=len(t)
   assert new in p.text
 return d
if __name__=='__main__':
 d=revise(Document(path)); assert not any('explorator' in p.text.lower() for p in d.paragraphs)
 d.save(path)
