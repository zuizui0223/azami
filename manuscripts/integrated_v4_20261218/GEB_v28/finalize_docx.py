from pathlib import Path
import re
from docx import Document
from docx.shared import Inches, Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph
root=Path(__file__).resolve().parent;out=root/'final'
main=Document(root/'Cirsium_GEB_v28_Main.docx');si=Document(root/'Cirsium_GEB_v26_Supporting.docx')
p=list(main.paragraphs);s=list(si.paragraphs)
def sub(p,old,new):
 while old in p.text:
  start=p.text.index(old);end=start+len(old);offset=0;first=True
  for r in p.runs:
   t=r.text;lo=max(0,start-offset);hi=min(len(t),end-offset)
   if hi>lo:r.text=t[:lo]+(new if first else '')+t[hi:];first=False
   offset+=len(t)
  if old in new:break
def settext(p,t):
 if p.runs:
  p.runs[0].text=t
  for r in p.runs[1:]:r.text=''
 else:p.add_run(t)
def remove(p):p._element.getparent().remove(p._element)
def before(obj,txt,style='Normal'):
 el=OxmlElement('w:p');obj.addprevious(el);p=Paragraph(el,si);p.style=style;p.add_run(txt);p.paragraph_format.keep_with_next=True;return p
# Main/SI reference map. Supplement S0 -> Appendix S1, S1 -> S2;
# geography -> S3; native analyses -> S4. Every table is explicitly cited.
refs={'Supplement S0':'Appendix S1','Supplement S1':'Appendix S2','Table S1':'Table S2.1','Table S2':'Table S3.1','Table S3':'Table S4.1','Table S4':'Table S4.2'}
pat=re.compile('|'.join(map(re.escape,refs))+r'(?![.\d])')
for par in p:
 for m in reversed(list(pat.finditer(par.text))):
  # references are unique except occasional repeat; only complete tokens, avoiding recursive replacement
  old=m.group();new=refs[old]
  if old in par.text:sub(par,old,'@@'+old.replace(' ','_')+'@@')
 for old,new in refs.items():
  sub(par,'@@'+old.replace(' ','_')+'@@',new)
# Intro first references: explicit Supporting Information
sub(p[24],'(Appendix S1).','(Appendix S1 in Supporting Information).')
sub(p[34],'Figure 1B,C','Fig. 1b,c')
sub(p[24],'Figure 1A','Fig. 1a')
for par in p:
 for old,new in [('Fig. 2A','Fig. 2a'),('Fig. 2B','Fig. 2b'),('Fig. 5A','Fig. 5a'),('Fig. 5B','Fig. 5b')]:
  sub(par,old,new)
# Complete all table citations, without changing evidence.
sub(p[46],'examines geographic replication.','examines geographic replication (Table S2.4 reports retained climate variance).')
sub(p[55],'(Appendix S2).','(Appendix S2; Tables S2.2, S2.3 and S2.5).')
sub(p[61],' The association persisted without outline; sensitivity estimates are reported in Table S4.1.',' The association persisted without outline.')
# Combine verbal repeat while preserving ecological interpretation.
sub(p[67],'Across regions within taxa, the image-referenced angle increased with annual rainfall and decreased with solar radiation at both resolutions (Fig. 3, Table S4.2). In wetter regions heads tended to face further down. In sunnier regions heads tended to face further up.','Across regions within taxa, heads tended to face further down in wetter climates and further up in sunnier climates at both resolutions (Fig. 3a,b; Table S4.2).')
sub(p[68],'Corollas had higher chroma in regions where precipitation varied more strongly among months.','Corollas had higher chroma in regions where precipitation varied more strongly among months (Fig. 3c).')
# Keep analysis-specific results, trim repeated description.
sub(p[102],' After matching climate availability, matched floral combinations occupied less climate space on average in the introduced range of one species and more in the other.','')
# Geographic transfer dates are in Appendix, not table only.
sub(p[109],'(Table S3.1)','(Appendix S3)')
# Figure captions: self-contained locations/taxa, units and projections.
for k in [161,164,167,170,173]:
 for o,n in [('(A,B)','(a,b)'),('(C,D)','(c,d)'),('(A)','(a)'),('(B)','(b)'),('(C)','(c)')]:sub(p[k],o,n)
sub(p[161],'Photographic phenotyping and geographical sampling.','Photographic phenotyping and global geographical sampling of Cirsium.')
sub(p[161],'The image-top arrow is a reference direction, not a gravity axis.','The image-top arrow indicates the image reference; photographic measurements are scale-free because the source image has no physical calibration.')
sub(p[161],'Example membership in the current cohort is not asserted.','')
sub(p[161],'Overlapping cohorts; 5° counts ≥5 only; Natural Earth land.','Maps show overlapping cohorts and 5° cell counts ≥5 on a Lambert cylindrical equal-area projection (standard parallel 30°; scale bars refer to the equator); Natural Earth land.')
sub(p[164],'All 29,161 native taxon pairs.','All 29,161 native Cirsium taxon pairs worldwide.')
sub(p[167],'within native thistles.','within native Cirsium worldwide.')
sub(p[167],'Estimates at 5°','SD = standard deviation; β = standardized partial coefficient. Estimates at 5°')
sub(p[170],'Floral distributions persist across contrasting climates.','Floral distributions of Cirsium arvense and C. vulgare persist across contrasting climates in their global native and introduced ranges.')
sub(p[170],'original three-dimensional floral KDE','original three-dimensional floral kernel density estimate (KDE)')
sub(p[170],'first two native climate PCs','first two native climate principal components (PCs)')
sub(p[173],'Climatic breadth and redistribution of familiar heads.','Climatic breadth and redistribution of familiar heads of Cirsium arvense and C. vulgare across global native and introduced ranges.')
# Move table to after data statement and before figures as required. Keep all six numerical rows;
# the figure emphasizes full-range comparison and table provides alternative backgrounds.
t=main.tables[0];t.cell(0,0).text='Climate comparison'
p[159]._p.addprevious(t._tbl)
el=OxmlElement('w:p');t._tbl.addprevious(el);cap=Paragraph(el,main)
cap.add_run('Table 1. Climate-volume ratios for Cirsium arvense (45,875 native and 40,577 introduced observations) and C. vulgare (30,560 native and 44,077 introduced observations) across global ranges.').bold=True
cap.paragraph_format.page_break_before=True;cap.paragraph_format.keep_with_next=True
note=OxmlElement('w:p');t._tbl.addnext(note);note=Paragraph(note,main)
note.add_run('Ratios compare introduced with native 95% five-dimensional climatic density-region volume (native = 1); matched flowers are the mean of ratios at shared floral combinations. Backgrounds are unadjusted, within 200 km, or across full botanical ranges.')
# Reference used only in SI; retain it there.
ref=p[118].text;remove(p[118])
# SI appendices and table titles
for k,t in {2:'Appendix S1. Photographic measurements',14:'Detection and aggregation',23:'Appendix S2. Range comparisons',24:'Table S2.1. Cohorts and floral coverage',31:'Conditional climate volumes',37:'Climate axes and numerical sensitivity',45:'Appendix S3. Geographic transfer',55:'Appendix S4. Native-range coefficients'}.items():settext(s[k],t)
sub(s[16],' We did not estimate precision or recall against independently annotated photographs.','')
titles=['','Table S2.2. Three-PC climate-volume ratios in global native and introduced ranges.','Table S2.3. Numerical replication of three-PC conditional climate-volume ratios.','Table S2.4. Percentage of native climatic variance retained by the first three PCs.','Table S2.5. Numerical variation in five-dimensional climate overlap and conditional volumes.','Table S3.1. Geographic transfer at matched distances and climatic novelty.','Table S4.1. Native Cirsium distribution comparisons.','Table S4.2. Native Cirsium regional gradients.']
for i,t in enumerate(si.tables):
 if i:before(t._tbl,titles[i])
 if i==6:t.cell(0,0).text='Distribution comparison'
 if i==7:t.cell(0,0).text='Regional gradient'
# Define ratios and abbreviations locally.
sub(s[36],'These replicates','CA = C. arvense; CV = C. vulgare. These replicates')
sub(s[44],'Each batch','CA = C. arvense; CV = C. vulgare. Each batch')
si.add_paragraph('References',style='Heading 2');si.add_paragraph(ref)
# Replace images with regenerated versions at inherited widths.
for i,k in enumerate([160,163,166,169,172],1):
 pp=p[k];pp.clear();pp.alignment=WD_ALIGN_PARAGRAPH.CENTER;pp.add_run().add_picture(str(out/f'Fig{i}.png'),width=Inches(6.15 if i==1 else 6.25))
for rid,rel in list(main.part.rels.items()):
 if rel.reltype.endswith('/image') and not main.part.element.xpath(f'.//*[@r:embed="{rid}"]'):main.part.drop_rel(rid)
main.save(out/'Cirsium_GEB_v28_Main.docx');si.save(out/'Cirsium_GEB_v28_Supporting.docx')
