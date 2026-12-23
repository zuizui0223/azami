from pathlib import Path
import fitz,csv,re,shutil
from copy import deepcopy
from docx import Document
from docx.shared import Inches
here=Path(__file__).resolve().parent
src=here.parent/'v37'
if not src.exists():src=here.parent/'GEB_v37'
old=here.parent/'v36'
if not old.exists():old=here.parent/'GEB_v36'
f=src/'Fig1_original.pdf'
if not f.exists():f=old/'Fig1.pdf'
d=fitz.open(f)
# Main figure: archived example, extraction workflow, sampling extent only.
out=fitz.open();p=out.new_page(width=476.22,height=437)
p.show_pdf_page(fitz.Rect(0,0,476.22,190),d,0,clip=fitz.Rect(0,0,476.22,190))
p.show_pdf_page(fitz.Rect(0,190,244,219),d,0,clip=fitz.Rect(0,190,244,219))
p.show_pdf_page(fitz.Rect(46,218,430,434),d,0,clip=fitz.Rect(0,219,244,361))
out.save(here/'Fig1.pdf',garbage=4,deflate=True);out[0].get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(here/'Fig1.png')
# Botanical plots moved intact, with only new panel letters.
out=fitz.open();p=out.new_page(width=476.22,height=165)
font='/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'
p.insert_font(fontname='DBold',fontfile=font)
p.insert_text((26,13),'(a) Botanical head orientation',fontname='DBold',fontsize=10)
p.insert_text((267,13),'(b) Botanical corolla colour',fontname='DBold',fontsize=10)
p.show_pdf_page(fitz.Rect(0,18,244,158),d,0,clip=fitz.Rect(0,378,244,518))
p.show_pdf_page(fitz.Rect(244,18,476.22,158),d,0,clip=fitz.Rect(244,378,476.22,518))
out.save(here/'FigS1.pdf',garbage=4,deflate=True);out[0].get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(here/'FigS1.png')
def replace(p,s):
    fmt=deepcopy(p.runs[0]._r.rPr) if p.runs else None
    for r in p.runs:r._r.getparent().remove(r._r)
    for part in re.split(r'(C\. pannonicum|C\. arvense|C\. vulgare|Cirsium)',s):
        if not part:continue
        r=p.add_run(part)
        if fmt is not None:r._r.insert(0,deepcopy(fmt))
        if re.fullmatch(r'C\. pannonicum|C\. arvense|C\. vulgare|Cirsium',part):r.italic=True
def remove(p):
    e=p._element;e.getparent().remove(e)
doc=Document(src/'Cirsium_GEB_v37_Main.docx');a=doc.paragraphs
replace(a[30],'We partitioned the trace of the standardized observation-level phenotype covariance into within- and among-taxon components (equal taxon weight; 9,999 taxon resamples). Photographic repeatability, technical sensitivity and independent botanical comparisons are reported in Appendix S1.')
# Keep the scope and observed variation results; botanical checks live wholly in S1.
remove(a[42])
replace(a[120],'Figure 1. Photographic phenotyping at global scale. (a) Archived C. pannonicum example; photo © Bobo-X, CC BY 4.0 (https://www.inaturalist.org/photos/532420148; https://creativecommons.org/licenses/by/4.0), cropped and annotated; arrow is the image reference. (b) Native cohort (242 taxa, 157,822 observations); 5° cell counts ≥5, Lambert cylindrical equal-area projection, Natural Earth land.')
p=a[119]
for r in p.runs:
    if r._r.xpath('.//w:drawing'):
        for blip in r._r.xpath('.//a:blip'):
            rid=blip.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')
            if rid:doc.part.drop_rel(rid)
        r._r.getparent().remove(r._r)
p.add_run().add_picture(str(here/'Fig1.png'),width=Inches(6.52))
doc.save(here/'Cirsium_GEB_v38_Main.docx')
si=Document(src/'Cirsium_GEB_v37_Supporting.docx');sp=si.paragraphs;tt=si.tables
# Move the taxon-level source table to a machine-readable companion file, avoiding duplication with the plot.
with (here/'Table_S1_1_botanical_reference.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f)
    for row in tt[0].rows:w.writerow([c.text for c in row.cells])
remove(tt[0])
replace(sp[28],'Figure S1. Independent botanical reference comparisons. (a) Mature head orientation and (b) predominant corolla colour. Points are taxon medians (at least five usable observations); vertical lines are category medians. Individual taxa, sample sizes and botanical sources are provided in Table S1.1 (separate CSV).')
pic=sp[28].insert_paragraph_before()
pic.add_run().add_picture(str(here/'FigS1.png'),width=Inches(6.25))
# Shorten procedural history, preserve reproducibility and evidence.
replace(sp[20],'The detector yielded 406,582 detector-positive observations before geographic, taxonomic and completeness filtering.')
replace(sp[22],'Reconstruction of the 406,582 archived observation medians reproduced usable counts, missingness and values (median agreement within 10⁻¹⁰); 137,492 observations had detections in multiple photographs.')
replace(sp[25],'We partitioned trait variance into between-taxon, between-observation and between-photograph components, weighting taxa, observations and photographs equally at their respective levels. Between-photograph components were 48.0%, 26.8% and 52.2% for angle, chroma and outline (96,889, 113,104 and 102,552 observations with repeated usable photographs), respectively. Rounded between-taxon components were 18%, 34% and 13%, and between-observation components 34%, 40% and 35%. Variation between photographs can include different heads and developmental stages; it is not a calibrated measurement-error estimate. The full native cohort uses accepted taxonomic concepts and observation-level medians.')
replace(sp[26],'Independent botanical labels were fixed before comparing the image-derived medians, matching source taxon names exactly and retaining taxa with at least five usable observations. Nodding and upright heads had image-angle medians of 86.7° (4 taxa) and 74.0° (7 taxa); pigmented and white/cream flowers had median chroma 21.0 (7 taxa) and 15.4 (4 taxa). Exact one-sided label permutations gave P = 0.064 and 0.073, respectively (Fig. S1; Table S1.1). The expanded native-data replay used 41 newly labelled Japanese taxa and 13 global flora taxa, of which eight additional taxa qualified, yielding 19 total (5 nodding, 14 upright). Median angles were 84.5° and 75.3°, with 78.6% correct cross-category pair ordering (99,999 directional permutations, P = 0.0789). The replay uses a different cohort from Fig. S1a. These descriptive external checks do not calibrate absolute angle or establish separation at the 5% level.')
replace(sp[27],'Technical checks included 6,626 reflected head crops and 100 heads subjected to nine perturbations. Retained reflected angles had a 95th percentile absolute discrepancy of 4.67°. A 5% detector-box shift yielded angle rank correlation 0.758 and 95th percentile discrepancy 54.1°; halving resolution yielded outline rank correlation 0.69. In the final native cohort, within-taxon observed fractions were 73.4% for angle, 57.6% for chroma and 80.4% for outline, and 65.5% for the standardized phenotype without outline.')
# Drop redundant observer-only exploratory paragraph and climate PC-loading table.
for i in [23,35,36,37,38]:remove(sp[i])
remove(tt[2])
# Retain a concise disclosure of unresolved ancillary comparisons, not full retired specifications.
replace(sp[45],'R1 sensitivity and geographical comparison')
replace(sp[46],'A separate local-distribution analysis of 78 taxa was unresolved (standardized coefficient 0.0225, deletion interval −0.0727 to 0.1178); this comparison uses different spatial support from the among-taxon analysis. Its full specification and section-level variance decomposition are archived with previous analyses.')
for i in [47,48]:remove(sp[i])
# Remove duplicate local-comparison table row (retained in one sentence above).
for row in list(tt[3].rows):
    if 'Within 78 taxa' in row.cells[0].text: row._tr.getparent().remove(row._tr)
si.save(here/'Cirsium_GEB_v38_Supporting.docx')
print('Main words',sum(len(x.text.split()) for x in doc.paragraphs[:next(i for i,x in enumerate(doc.paragraphs) if x.text=='References')]))
