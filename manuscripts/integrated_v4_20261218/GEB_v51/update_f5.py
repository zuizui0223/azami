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
    sh.width=Mm(166);sh.height=Mm(166*155/180)
    sh._inline.docPr.set('descr','Native and introduced ranges share 8.5% and 11.0% of climate density but 95.6% and 93.8% of floral density, respectively.')
    cap,=[q for q in doc.paragraphs if q.text.strip().startswith('Figure 5.')]
    cap.clear()
    cap.add_run('Figure 5. ').bold=True
    cap.add_run("Flower-head distributions overlap closely between native and introduced ranges despite contrasting climates. Each row shows one species. Thick and thin contours enclose 50% and 95% of the density in each range. Darker purple indicates greater shared density, the smaller of the two densities at each point in the displayed plane. Climate axes are the first two native principal components for each species (a,c). Floral projections integrate out outline (b,d). Percentages report overlap across all five climate variables or all three floral traits. Overlap in three standardized climate components was 24.8% and 38.0%, respectively.")
    doc.save('Cirsium_GEB_v51_Main.docx')
else:
    old=fitz.open('/tmp/old.pdf')
    new=fitz.open('Cirsium_GEB_v51_Main.pdf')
    print('PAGES',len(old),len(new))
    def body(pg):
        return ''.join(w[4] for w in pg.get_text('words') if w[0]>60 and w[1]<785)
    for i,pg in enumerate(new):
        if i==11:
            assert '50%and95%' in body(pg)
            pg.get_pixmap().save('/tmp/F3page.png')
        elif i==13:
            print('F5',pg.get_text()[-220:])
            assert '38.0%' in body(pg) and 'Flower-head' in pg.get_text()
            pg.get_pixmap().save('/tmp/F5page.png')
        elif i<len(old) and body(pg)!=body(old[i]):
            print('DIFF',i+1,body(pg)[:75],body(old[i])[:75])
    assert len(old)==len(new)
    assert all(body(new[i])==body(old[i]) for i in range(len(old)) if i not in (11,13))
    print('PASS all other pages and original estimates')
