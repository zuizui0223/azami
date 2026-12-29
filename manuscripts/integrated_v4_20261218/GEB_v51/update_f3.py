import json,hashlib,sys,shutil
from docx import Document
from docx.shared import Mm
from docx.oxml.ns import qn
from pathlib import Path
import numpy as np
import fitz
p=Path('F3')
def read(n):return json.loads((p/n).read_text())
if sys.argv[1]=='update':
    raw=read('partial.json')
    e=read('example.json')
    d=np.load(p/'r1_display.npz')
    rows=raw['summary']
    assert len(rows)==10 and sum(v['n'] for v in rows)==28920
    np.testing.assert_allclose([v['raw'] for v in rows],d['bo'])
    np.testing.assert_allclose([v['affinity'] for v in rows],d['bc'])
    np.testing.assert_allclose(raw['beta'],read('checks.json')['slopes'][0][0])
    for k,(a,b) in enumerate([(0,1),(0,2),(1,2)]):
        np.testing.assert_allclose(np.minimum(d['grid'][a],d['grid'][b]).sum(),read('checks.json')['pairwise'][k][1])
    info=dict(taxa=241,observations=157493,**read('checks.json'),examples=e['names'],example_n=e['counts'],pair_order=[[0,1],[0,2],[1,2]],pair_fields=['climatic_affinity','three_trait_overlap'],adjusted_effect_locked=e['adjusted'],source='F3/partial.json',photos='F3/photo_key.json')
    Path('F3_receipt.json').write_text(json.dumps(info,indent=2)+'\n')
    doc=Document('Cirsium_GEB_v51_Main.docx')
    assert len(doc.inline_shapes)==5
    sh=doc.inline_shapes[2]
    rel=sh._inline.graphic.graphicData.pic.blipFill.blip.embed
    part=doc.part.related_parts[rel]
    print('IMAGE',part.content_type)
    assert part.content_type=='image/png'
    part._blob=Path('Fig3.png').read_bytes()
    sh.width=Mm(145);sh.height=Mm(145*209/180)
    sh._inline.docPr.set('descr','Pale and pink thistle heads, three pairwise overlaps, and a weak positive adjusted association between climatic affinity and floral overlap.')
    cap,=[q for q in doc.paragraphs if q.text.strip().startswith('Figure 3.')]
    cap.clear()
    cap.add_run('Figure 3. ').bold=True
    cap.add_run('Climatic affinity and floral overlap. (a) Two taxa selected for high affinity and overlap and a third for contrast. Values are observation medians across eligible heads in multiple photographs. Images are not to scale. (b) Overlap sums the smaller probability mass at each point of the three-trait grid (1,941, 518 and 1,840 observations, respectively). Purple shows shared mass summed over outline on a common scale. Thick and thin contours enclose 50% and 95% of each angle–chroma distribution. Symbols locate the observations in a. (c) Open points show mean partial residuals in 0.1-wide affinity bins (23,507 pairs in the first and 29 in the last). The line shows the adjusted slope. Shading propagates its 95% block-deletion interval around mean affinity. (d) Standardized slopes and 95% block-deletion intervals. Cropped iNaturalist photos by Will Pearce (608414848), Jim Morefield (13913433) and Ondřej Křivan (587826928), CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).')
    for q in doc.paragraphs:
        if 'mean floral overlap was 39.0%' in q.text:
            for r in q.runs:r.text=r.text.replace('Fig. 3)', 'Fig. 3c,d)')
    doc.save('Cirsium_GEB_v51_Main.docx')
else:
    import re
    old=fitz.open('/tmp/old.pdf')
    new=fitz.open('Cirsium_GEB_v51_Main.pdf')
    print('PAGES',len(old),len(new))
    def body(pg):
        return ''.join(w[4] for w in pg.get_text('words') if w[0]>60 and w[1]<785).replace('Fig.3c,d)','Fig.3)')
    for i,pg in enumerate(new):
        if i==11:
            print('F3',pg.get_text()[-220:])
            assert 'Křivan' in pg.get_text() and 'partial residuals' in pg.get_text()
            pg.get_pixmap().save('/tmp/F3page.png')
        elif i<len(old) and body(pg)!=body(old[i]):
            print('DIFF',i+1,body(pg)[:75],body(old[i])[:75])
    assert len(old)==len(new)
    assert all(body(new[i])==body(old[i]) for i in range(len(old)) if i!=11)
    print('PASS all other pages and original estimates')
