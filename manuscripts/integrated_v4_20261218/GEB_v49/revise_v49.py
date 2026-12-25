from pathlib import Path
from copy import deepcopy
import re,hashlib
from docx import Document
from docx.shared import Inches
from docx.opc.constants import RELATIONSHIP_TYPE as RT
D=Path(__file__).parent;old=D.parent/'v48'
if not old.exists(): old=D.parent/'GEB_v48'
d=Document(old/'Cirsium_GEB_v48_Main.docx');p=d.paragraphs
def reset(p,text):
 proto=deepcopy(p.runs[0]._r.rPr) if p.runs else None
 for c in list(p._p):
  if not c.tag.endswith('}pPr'):p._p.remove(c)
 for s in re.split(r'(<i>.*?</i>)',text):
  if not s:continue
  r=p.add_run(s[3:-4] if s.startswith('<i>') else s)
  if proto is not None:r._r.insert(0,deepcopy(proto))
  r.italic=s.startswith('<i>')
def images(doc):
 return [hashlib.sha256(doc.part.related_parts[s._inline.xpath('.//a:blip')[0].get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')].blob).hexdigest() for s in doc.inline_shapes]
orig=images(d)
reset(p[22],p[22].text.replace('Fig. 1a–c','Fig. 1'))
reset(p[52],p[52].text.replace('annual climate overlap (Fig. 5a)','annual climate overlap (Fig. 5)'))
reset(p[54],p[54].text.replace('(Fig. 5b; Table S2.1)','(Table S2.1)'))
reset(p[124],"Figure 1. From photographs to continuous floral traits. (a) One archived production record of <i>C. pannonicum</i>: field photograph, stored YOLO detection (confidence 0.88), tight crop, image-referenced orientation, floral-pixel selection, foreground outline and stored trait values. The overlaid archived orientation arrow is shown without its older numerical label; the displayed value is the stored head-level original/reflected average. Usable head measurements were aggregated to observation medians. (b) Four higher-resolution illustrative heads (<i>C. japonicum</i>, <i>C. japonicum</i>, <i>C. schantarense</i>, <i>C. mohavense</i>) with signed axis, selected colour pixels and aligned bounding rectangle. In (b), boxes were manually localized and frozen production measurement/reflection checks applied; values are original/reflected means. Photographs cropped and annotated, CC BY 4.0: Bobo-X (photo 532420148), florawhite (715873792), りなべる (662625154), Repina Tatyana (42964239), Spencer Hurt (698838342); https://www.inaturalist.org/photos/ followed by photo ID.")
reset(p[130],"Figure 3. Climatic affinity and floral resemblance among native <i>Cirsium</i>. (a) Example of the marginalized angle–chroma KDE (50% and 95% regions) for the first upper-affinity pair of the archived climate-selected contrast set, chosen independently of floral overlap. Its full three-trait overlap is 51.0%. (b) Observed mean three-dimensional floral overlap and interquartile range (not confidence intervals) in bins of five-dimensional climatic affinity, across all 29,161 taxon pairs; marker area increases with log pair count, and the open diamond locates the example in (a). The adjusted estimate and 95% deletion interval are the model contrast from affinity 0 to 0.9 (pp, percentage points), not the unadjusted binned trend.")
reset(p[136],"Figure 5. Floral and climatic distributions across native and introduced ranges of <i>Cirsium arvense</i> and <i>C. vulgare</i>. (a,b) Marginal angle–chroma KDE after integrating out aspect ratio. (c,d) Smoothed distributions on the first two native climate principal components. Outlined regions contain 50% (inner) and 95% (outer) of each marginal distribution; purple shading shows the pointwise minimum of the two displayed densities (darker indicates greater shared density, common within each row). The 2D overlap integrates this minimum on the displayed grid. The bold panel headings give the primary overlap computed in the full 3D floral or 5D annual climate space; these values are not areas of contour intersection. Each species uses native standardization and its own climate axes. Equal-dimensional and directional floral-volume results are reported in the text and Appendix S2.")
for idx,n in [(123,1),(129,3),(135,5)]:
 for c in list(p[idx]._p):
  if not c.tag.endswith('}pPr'):p[idx]._p.remove(c)
 p[idx].add_run().add_picture(str(D/f'Fig{n}.png' if n!=1 else D/'Fig1_embedded.jpg'),width=Inches(6.52 if n!=1 else 6.30))
used={x.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed') for x in d._element.xpath('.//a:blip')}
for rid,rel in list(d.part.rels.items()):
 if rel.reltype==RT.IMAGE and rid not in used:del d.part.rels[rid]
target=D/'Cirsium_GEB_v49_Main.docx';d.save(target);r=Document(target);now=images(r)
assert now[1]==orig[1] and now[3]==orig[3]
assert all(now[i]!=orig[i] for i in [0,2,4])
print('Fig2 and Fig4 exact match; 3 figures revised.')
