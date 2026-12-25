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
source,figure,target=map(Path,sys.argv[1:]);d=Document(source);p=d.paragraphs
before=[q.text for q in p];orig=images(d);assert p[122].text=='Figure 1'
# The reflection and aggregation text remains in Methods, but its former Fig1c reference is obsolete.
for i in [23,24]:
    reset(p[i],p[i].text.replace(' (Fig. 1c)','').replace('Fig. 1c; Appendix S1','Appendix S1'))
reset(p[124],'Figure 1. Photographic measurement of continuous floral traits. (a) Three archived heads with stored detector boxes and magnified insets: <i>C. pannonicum</i> (1), <i>C. mohavense</i> (2) and <i>C. subcoriaceum</i> (3). Beneath each are the archived head-level angle (degrees), CIELAB chroma (C*) and aligned outline ratio (height/width). Insets are for visualization, not new measurement inputs. (b) Context and head crops of head 1 show the image-vertical reference (arrow), selected floral pixels (white boundary), and foreground geometry (red contour, yellow convex hull, blue principal axis). Angle is image-referenced; 0° is upward and 180° downward. Eligible measurements are aggregated to trait-specific observation medians (Appendix S1). Photos cropped and annotated: (1) © Bobo-X, CC BY 4.0 (https://www.inaturalist.org/photos/532420148; https://creativecommons.org/licenses/by/4.0); (2) Jesse Rorabaugh, CC0 (https://www.inaturalist.org/photos/4051162); (3) Diego Blanco, CC0 (https://www.inaturalist.org/photos/475732253; CC0: https://creativecommons.org/publicdomain/zero/1.0/).')
for c in list(p[123]._p):
    if not c.tag.endswith('}pPr'):p[123]._p.remove(c)
p[123].add_run().add_picture(str(figure),width=Inches(6.52))
d.save(target);result=Document(target)
assert images(result)[1:]==orig[1:];assert images(result)[0]!=orig[0]
assert [i for i,(x,y) in enumerate(zip(before,[q.text for q in result.paragraphs])) if x!=y]==[23,24,124]
print('Only Fig1 and two obsolete references + caption changed; four other figures identical.')
