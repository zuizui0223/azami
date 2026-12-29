import json,hashlib,sys,shutil
from docx import Document
from docx.shared import Mm
from docx.oxml.ns import qn
from pathlib import Path
import numpy as np
import fitz
p=Path('F5')
def read(n):return json.loads((p/n).read_text())
if sys.argv[1]=='update':
    doc=Document('Cirsium_GEB_v51_Main.docx')
    assert len(doc.inline_shapes)==5
    sh=doc.inline_shapes[4]
    rel=sh._inline.graphic.graphicData.pic.blipFill.blip.embed
    part=doc.part.related_parts[rel]
    print('IMAGE',part.content_type)
    assert part.content_type=='image/png'
    part._blob=Path('Fig5.png').read_bytes()
    sh.width=Mm(166);sh.height=Mm(166*167/180)
    sh._inline.docPr.set('descr','Native and introduced ranges share 8.5% and 11.0% of climate density but 95.6% and 93.8% of floral density, respectively.')
    cap,=[q for q in doc.paragraphs if q.text.strip().startswith('Figure 5.')]
    cap.clear()
    cap.add_run('Figure 5. ').bold=True
    cap.add_run("Flower-head distributions overlap closely between native and introduced ranges despite contrasting climates. Rows show the two species. Bars show overlap on a common 0–100% scale using all five climate variables (a,c) or all three floral traits (b,d). Plots show two-dimensional projections onto species-specific native climate PCs or head angle and chroma. Solid and dashed contours enclose 95% of native and introduced density, respectively. Purple shows shared density, with teal and orange showing the excess in each range. Darker colours indicate greater density. Using three native climate PCs, climate overlap was 24.8% and 38.0%, respectively.")
    doc.save('Cirsium_GEB_v51_Main.docx')
else:
    import re
    old=fitz.open('/tmp/old.pdf')
    new=fitz.open('Cirsium_GEB_v51_Main.pdf')
    print('PAGES',len(old),len(new))
    def body(pg):
        return ''.join(w[4] for w in pg.get_text('words') if w[0]>60 and w[1]<785)
    for i,pg in enumerate(new):
        if i==13:
            print('F5',pg.get_text()[-220:])
            assert '38.0%' in pg.get_text() and 'Flower-head' in pg.get_text()
            pg.get_pixmap().save('/tmp/F5page.png')
        elif i<len(old) and body(pg)!=body(old[i]):
            print('DIFF',i+1,body(pg)[:75],body(old[i])[:75])
    assert len(old)==len(new)
    assert all(body(new[i])==body(old[i]) for i in range(len(old)) if i!=13)
    print('PASS all other pages and original estimates')
