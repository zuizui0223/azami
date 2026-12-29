import sys
from docx import Document
from docx.shared import Mm
from pathlib import Path
import fitz
if sys.argv[1]=='update':
    doc=Document('Cirsium_GEB_v51_Main.docx')
    assert len(doc.inline_shapes)==5
    sh=doc.inline_shapes[4]
    rel=sh._inline.graphic.graphicData.pic.blipFill.blip.embed
    part=doc.part.related_parts[rel]
    print('IMAGE',part.content_type)
    assert part.content_type=='image/png'
    part._blob=Path('Fig5.png').read_bytes()
    sh.width=Mm(166);sh.height=Mm(166*139/180)
    sh._inline.docPr.set('descr','Native and introduced ranges share 8.5% and 11.0% of climate density but 95.6% and 93.8% of floral density, respectively.')
    cap,=[q for q in doc.paragraphs if q.text.strip().startswith('Figure 5.')]
    cap.clear()
    cap.add_run('Figure 5. ').bold=True
    cap.add_run("Flower-head distributions overlap closely between native and introduced ranges despite distinct climates. Rows compare the two ranges within each species. Panels a and d show the first two climate principal components fitted in the native range. Panels b and e show angle and chroma with outline integrated out. Shading marks the highest-density regions containing 95% of each projected distribution. Purple marks their intersection. Lines enclose the 50% cores. Bars (c,f) show the integrated minimum of the two densities in five climate variables, three standardized climate components or three floral traits. These percentages measure shared probability mass in the indicated dimensions, not the purple area in the projections.")
    doc.save('Cirsium_GEB_v51_Main.docx')
else:
    old=fitz.open('/tmp/old.pdf')
    new=fitz.open('Cirsium_GEB_v51_Main.pdf')
    print('PAGES',len(old),len(new))
    def body(pg):
        return ''.join(w[4] for w in pg.get_text('words') if w[0]>60 and w[1]<785)
    for i,pg in enumerate(new):
        if i==13:
            print('F5',pg.get_text()[-220:])
            assert 'probabilitymass' in body(pg) and 'Flower-head' in pg.get_text()
            pg.get_pixmap().save('/tmp/F5page.png')
        elif i<len(old) and body(pg)!=body(old[i]):
            print('DIFF',i+1,body(pg)[:75],body(old[i])[:75])
    assert len(old)==len(new)
    assert all(body(new[i])==body(old[i]) for i in range(len(old)) if i!=13)
    print('PASS all other pages and original estimates')
