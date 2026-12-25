"""Replace v46's text-heavy Fig1; keep all ecology (Figs2–5), results and SI."""
import sys, re, hashlib
from copy import deepcopy
from docx import Document
from docx.shared import Inches
from pathlib import Path
def reset(p,text):
    proto=deepcopy(p.runs[0]._r.rPr) if p.runs else None
    for c in list(p._p):
        if not c.tag.endswith('}pPr'):p._p.remove(c)
    for s in re.split(r'(<i>.*?</i>)',text):
        if not s:continue
        r=p.add_run(s[3:-4] if s.startswith('<i>') else s)
        if proto is not None:r._r.insert(0,deepcopy(proto))
        r.italic=s.startswith('<i>')
def images(d):
    return [hashlib.sha256(d.part.related_parts[s._inline.xpath('.//a:blip')[0].get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')].blob).hexdigest() for s in d.inline_shapes]

D=Path(__file__).parent
d=Document(D.parent/'v47/Cirsium_GEB_v47_Main.docx');p=d.paragraphs
orig=images(d)
reset(p[21],p[21].text.replace('Fig. 1a,b','Fig. 1'))
reset(p[22],p[22].text.replace('Fig. 1b','Fig. 1a–c'))
reset(p[39],p[39].text.replace('five annual climate variables','five annual climate variables (without PCA reduction)').replace('three annual climate PCs','three variance-standardized native annual climate PCs'))
reset(p[40],p[40].text.replace('using PCA-env','using two-dimensional PCA-env'))
reset(p[52],p[52].text.replace('annual climate overlap (Fig. 5)','annual climate overlap (Fig. 5a). The equal-dimensional comparison using three annual climate PCs yielded climate overlap of 24.8% and 38.0%, respectively'))
reset(p[54],p[54].text.replace('(Table S2.1)','(Fig. 5b; Table S2.1)'))
reset(p[124],"Figure 1. Extracting three continuous traits from field photographs. Four illustrative heads (left to right: <i>C. japonicum</i>, <i>C. japonicum</i>, <i>C. schantarense</i>, <i>C. mohavense</i>) show (a) signed head axis (solid arrow) relative to image vertical (dashed arrow), (b) pixels selected for CIELAB chroma (colour retained), and (c) aligned foreground mask and bounding rectangle for the height/width ratio. Example head boxes were manually localized; frozen production measurement and reflection checks were applied without refitting. Values are original/reflected averages; panels show the original view. Examples illustrate extraction, not an independent detector accuracy test. Photographs cropped and annotated, CC BY 4.0: florawhite (photo 715873792), りなべる (662625154), Repina Tatyana (42964239), Spencer Hurt (698838342); photos at https://www.inaturalist.org/photos/ followed by photo ID. Source links and credits accompany the figure code.")
reset(p[130],"Figure 3. Climatic affinity and floral overlap among 29,161 native <i>Cirsium</i> taxon pairs. (a) Observed mean three-dimensional floral-density overlap by bin of five-dimensional climatic affinity; bars are the interquartile range of pair overlaps, not confidence intervals, and marker size scales with log pair count. (b) Model-derived change from climatic affinity zero at fixed covariates; line and shaded envelope scale the adopted 0-to-0.9 contrast and its 95% deletion interval under the fitted linear relationship (pp, percentage points).")
reset(p[136],"Figure 5. Floral and climatic distributions across native and introduced ranges of <i>Cirsium arvense</i> and <i>C. vulgare</i>. (a) KDE overlap (integral of the pointwise minimum) in the full three-trait and five-variable annual climate spaces, with an equal-dimensional sensitivity comparison using three standardized annual climate PCs. All values are based on the actual integration spaces, not two-dimensional projections. (b) Directional shared volume of the 95% floral-density regions of native observations and introduced observations beyond the native climatic core (classified using two-dimensional PCA-env). The two bars per species have different denominators: exterior floral volume and native floral volume, respectively.")
for idx,n in [(123,1),(129,3),(135,5)]:
 for c in list(p[idx]._p):
  if not c.tag.endswith('}pPr'):p[idx]._p.remove(c)
 p[idx].add_run().add_picture(str(D/f'Fig{n}.png'),width=Inches(6.52))
# Drop unused image relationships left behind by earlier revisions.
from docx.opc.constants import RELATIONSHIP_TYPE as RT
used={x.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed') for x in d._element.xpath('.//a:blip')}
for rid,rel in list(d.part.rels.items()):
 if rel.reltype==RT.IMAGE and rid not in used: del d.part.rels[rid]
target=D/'Cirsium_GEB_v48_Main.docx';d.save(target)
r=Document(target);now=images(r)
assert now[1]==orig[1] and now[3]==orig[3]
assert all(now[j]!=orig[j] for j in [0,2,4])
print('Three figures replaced; Fig2 and Fig4 identical.')
