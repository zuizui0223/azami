"""Improve the methods figure and explanation; all v45 ecological outputs and SI remain unchanged."""
import argparse, hashlib
from pathlib import Path
from docx import Document
from docx.shared import Inches
from copy import deepcopy
import re
def reset(p,text):
    proto=deepcopy(p.runs[0]._r.rPr) if p.runs else None
    for c in list(p._p):
        if not c.tag.endswith('}pPr'):p._p.remove(c)
    for s in re.split(r'(<i>.*?</i>)',text):
        if not s:continue
        r=p.add_run(s[3:-4] if s.startswith('<i>') else s)
        if proto is not None:r._r.insert(0,deepcopy(proto))
        if s.startswith('<i>'):r.italic=True
        elif r.italic:r.italic=False
def hashes(d):
    return [hashlib.sha256(d.part.related_parts[s._inline.xpath('.//a:blip')[0].get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')].blob).hexdigest() for s in d.inline_shapes]
def main():
    a=argparse.ArgumentParser()
    for x in ('source','figure','output'):a.add_argument(x,type=Path)
    v=a.parse_args();d=Document(v.source);p=d.paragraphs;before=[q.text for q in p];oldh=hashes(d)
    assert p[122].text=='Figure 1' and p[124].text.startswith('Figure 1.')
    # Consolidate the redundant two-pass description of detection, segmentation and measurement.
    reset(p[21],'We developed a two-stage pipeline to locate flower heads in heterogeneous iNaturalist field photographs and directly measure their visible phenotypes (Fig. 1a,b). Grounding DINO proposed bounding boxes for training a lightweight YOLO11n detector at 640-pixel training resolution. At inference, each detected box was enlarged by 12% on each side; wider context crops supported orientation estimation. The detector located heads rather than predicting their trait values from taxon identity or image features.')
    reset(p[22],'Foreground segmentation compared pixel colours with the crop border, combining adaptive thresholds with selection of a central connected component. Floral pixels were selected using hue, saturation and brightness within the foreground. Image-referenced head angle was the orientation of the principal foreground axis towards the florets, from 0° (upward) to 180° (downward) after available EXIF orientation correction. Floral chroma was the median CIELAB C* = √(a*² + b*²) of selected floral pixels, and outline was the height-to-width ratio of the principal-axis-aligned foreground bounding rectangle (Fig. 1b).')
    reset(p[23],'Reflection of the crop provided an internal check on measurement stability under a transformation that should preserve all three traits (Fig. 1c). Usable paired angle estimates had to agree within 20°; the permitted chroma and aspect-ratio discrepancies were 12 C* units and 0.14, respectively. Trait-specific confidence and foreground-support criteria further screened head measurements. Detailed eligibility and colour selection rules are in Appendix S1.')
    reset(p[24],'We averaged usable estimates from original and reflected crops, then calculated trait-specific medians of eligible head detections within each observation; photo-level medians were retained for repeatability checks. An analytical record comprised three continuous traits and its local climate. This procedure retains variation among observations rather than assigning a representative phenotype to each taxon. Exhaustive head detection is not required because the ecological unit is an observation with usable measurements, not the number of heads in the photograph (Fig. 1c; Appendix S1).')
    # Caption specifies actual and illustrative elements, overlapping cohorts and no new inference.
    reset(p[124],'Figure 1. From field photographs to continuous multivariate floral phenotypes. (a) Machine-generated bounding-box labels trained the YOLO11n head detector, whose output supplied crops for direct measurement; counts distinguish queued photographs, head detections and detector-positive observations. (b) An archived <i>C. pannonicum</i> head illustrates the three measured traits and their numerical values. The white arrow denotes the image reference, the white colour outline denotes selected floral pixels, and the red/blue overlay shows foreground outline and axis. Crops are not to physical scale. (c) A software reflection illustrates the stability check; trait-specific screening and aggregation yield observation medians paired with climate. *The native and focal-species analytical cohorts share 76,435 records (Appendix S1; Methods). Photo © Bobo-X, CC BY 4.0 (https://www.inaturalist.org/photos/532420148; https://creativecommons.org/licenses/by/4.0), cropped and annotated.')
    for c in list(p[123]._p):
        if not c.tag.endswith('}pPr'):p[123]._p.remove(c)
    p[123].add_run().add_picture(str(v.figure),width=Inches(6.52))
    d.save(v.output)
    dd=Document(v.output)
    assert hashes(dd)[1:]==oldh[1:] and hashes(dd)[0]!=oldh[0]
    changed=[i for i,(a,b) in enumerate(zip(before,[q.text for q in dd.paragraphs])) if a!=b]
    assert changed==[21,22,23,24,124],changed
    print('Changed text paragraphs:',changed,'; identical ecological figure images: 4/4; all results, abstract and SI unchanged.')
if __name__=='__main__':main()
