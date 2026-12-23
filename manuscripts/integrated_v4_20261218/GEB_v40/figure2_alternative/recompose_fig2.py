"""Recompose the original all-pair hexagons and binned means without changing data."""
from pathlib import Path
import fitz
import matplotlib
from matplotlib import font_manager
h=Path(__file__).resolve().parent
source=h.parent/'v40/Fig2.pdf'
if not source.exists():
    source=h.parent/'GEB_v40/Fig2.pdf'
if not source.exists():
    source=h.parents[0]/'Fig2.pdf'
regular=font_manager.findfont('DejaVu Sans')
bold=font_manager.findfont(font_manager.FontProperties(family='DejaVu Sans',weight='bold'))
navy=(.157,.286,.341)
d=fitz.open(source)
p=d[0]
# Delete only text objects in the old top panel; preserve every plotted vector.
targets=['(a) 29,161 taxon pairs','Adjusted affinity 0 → 0.9:','+4.7 pp [2.5, 6.8]','Mean floral similarity','Floral similarity','Climatic similarity','Pairs / bin']
spans=[s for b in p.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']]
for s in spans:
    if s['text'] in targets or (s['text'] in ('0.0','0.2','0.4','0.6','0.8','1.0') and s['bbox'][2]<75):
        p.add_redact_annot(fitz.Rect(s['bbox']),fill=False,cross_out=False)
p.apply_redactions(images=0,graphics=0,text=0)
p.insert_font(fontname='DVS',fontfile=regular)
p.insert_font(fontname='DVSB',fontfile=bold)
def txt(pos,text,size=9,color=(0,0,0),font='DVS',rotate=0):
    p.insert_text(pos,text,fontsize=size,color=color,fontname=font,rotate=rotate)
# Replace old annotation with a clear model estimand in the top margin;
# keep observed bin means explicitly distinguishable from the adjustment.
txt((81,20.3),'29,161 taxon pairs',10,font='DVSB')
txt((258,20.3),'Adjusted 0–0.9: +4.7 pp [2.5, 6.8]',9,color=navy,font='DVSB')
txt((112.4,42.43),'Observed bin means',8.5)
for i in range(6):
    v=i*20
    label=str(v)
    tw=fitz.Font(fontfile=regular).text_length(label,fontsize=9)
    txt((74-tw,190.95-32.13*i),label,9)
txt((51.8,153.5),'Floral density overlap (%)',9,rotate=90)
txt((213,214.9),'Climatic affinity',9)
# One panel only; omit count strip and coefficient panel. Restore exact count
# support in caption instead (23,716 in the first bin; 29 in the final bin).
out=fitz.open()
clip=fitz.Rect(32,5,476.22,218.5)
page=out.new_page(width=476.22,height=clip.height*1.04+10)
page.show_pdf_page(fitz.Rect(7,5,7+clip.width*1.04,5+clip.height*1.04),d,0,clip=clip)
out.save(h/'Fig2_single_panel.pdf',garbage=4,deflate=True)
page.get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(h/'Fig2_single_panel.png')
page.get_pixmap(matrix=fitz.Matrix(2.1,2.1),alpha=False).save(h/'preview.png')
