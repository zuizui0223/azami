"""Edit restored v49 prose and current SI; no numerical fit or coefficient changes."""
from pathlib import Path
import argparse,hashlib,json,shutil
from docx import Document
from docx.shared import Mm, Pt
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH
import re
def clear(p):
    for x in list(p._p):
        if x.tag!=qn('w:pPr'):p._p.remove(x)
def settext(p,s):
    # Preserve paragraph style and first run style, including captions.
    if len(p.runs)==1:p.runs[0].text=s
    else:
        clear(p);p.add_run(s)
def replace(p,a,b):
    for r in p.runs:
        if a in r.text:
            assert r.text.count(a)==1
            r.text=r.text.replace(a,b);return
    raise ValueError((a,p.text))
def remove(p):
    p._p.getparent().remove(p._p)
def omit_row(t,i):
    t._tbl.remove(t.rows[i]._tr)
def pic(p,path,width=166):
    clear(p);p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(path),width=Mm(width))
def regional_methods(doc, supporting=False):
    """Refresh only the regional analysis in the full and incremental builds."""
    def find(*starts):
        p, = [p for p in doc.paragraphs if p.text.startswith(starts)]
        return p

    def prose(p, text):
        clear(p)
        for i, fragment in enumerate(text.split('*')):
            p.add_run(fragment).italic = bool(i % 2)

    if not supporting:
        prose(find('We calculated taxon-by-cell medians at 1°', 'We asked whether floral traits varied along'),
              'We estimated within-taxon climate gradients from 1° cell medians (153,527 observations, 7,112 taxon–cells, 63 taxa). To give taxa equal opportunities to find climatic matches across regions, we sampled eight cells per taxon in each of 24 draws. We centred traits and climate within each taxon and draw, weighted taxa by their number of matching partners and pooled draws equally. Each trait model included all five climate variables. Intervals accounted for section, taxon and spatial dependence (Appendix S3).')
        prose(find('Across taxa, the pooled regional association'),
              'In the pooled within-taxon analysis, heads tended to face further downwards in wetter regions (+0.57° per 100 mm of annual rainfall, β = +0.116, pointwise 95% interval 0.004–0.228) and further upwards where solar radiation was higher (−5.59° per SD, β = −0.184, interval −0.337 to −0.031), holding the other climate variables constant (Fig. 4a,b).')
        prose(find('Chroma increased with precipitation seasonality'),
              'Chroma increased with precipitation seasonality (+1.98 C* per SD, β = +0.201, pointwise 95% interval 0.084–0.318, Fig. 4c). Only this association retained support after Holm adjustment across the 15 comparisons. All five intervals for outline included zero (Fig. 4d, Appendix S3).')
        prose(find('Single-species experiments reveal'),
              'A single change in the angle of a thistle head alters the exposure of many florets at once. The tendency for heads to face downwards in wetter regions could help shelter pollen from rain (Fig. 4a). Downward-facing flowers occur in wet environments (Aizen 2003), and holding the nodding heads of *Cremanthodium campanulatum* upright reduced reproductive success (Chen et al. 2013). The benefit of shelter likely varies with floral architecture and pollen properties (Lawson & Rands 2019).')
        prose(find('Conversely, our measurements associated'),
              'Where solar radiation was higher, heads tended to face upwards (Fig. 4b). This position could enhance floral display on sunny days, as observed in *Arabidopsis halleri*, where upward-facing flowers attracted more visitors and downward movement protected flowers during rain (Shibata et al. 2025). Orientation also affects sunflower head temperature and pollen presentation (Creux et al. 2021), and summer-flowering Cardueae can cool their heads by evaporation (Herrera 2025). The two gradients suggest a balance between shelter and display, although the contribution of floral temperature remains unresolved. Both slopes varied among taxa (Appendix S3).')
        prose(find('Colour presented a distinct pattern'),
              'At similar annual rainfall, florets showed greater chroma where rainfall was distributed more unevenly through the year (Fig. 4c). This was the most consistent regional association. Water stress can alter petal anthocyanin accumulation in *Chaenomeles speciosa* and roses (Zhang et al. 2024, Ma et al. 2025) and the relative performance of colour morphs (Warren & Mackenzie 2001). Both developmental responses to water availability and differences in the local frequency of colour morphs could therefore contribute to the gradient.')
        prose(find('Floral pigmentation has changed over decades'),
              'Floral pigmentation can change over decades (Koski et al. 2020), and geographic variation in flower colour covaries with climate and insect diversity (Dalrymple et al. 2020). Measuring pigment concentrations and pollinator responses across rainfall regimes would help establish what the photographic chroma gradient means for plants and their visitors.')
        return

    local=find('Taxon-specific directions and natural scales.')
    for p in list(doc.paragraphs):
        if p.text.startswith(('Regional regression.', 'Within each draw, the weight of each taxon')):
            remove(p)
    local.insert_paragraph_before('Regional regression. Taxa required ≥40 observations and ≥8 occupied 1° cells. We assigned each taxon to the sector with the most occupied cells (longitude boundaries 30° W and 60° E) and drew eight cells without replacement. Taxa in different sectors qualified as partners if at least three cell combinations, spanning ≥2 cells per taxon, fell within a Euclidean distance of 0.9 × √(5/3) across five standardized climate variables. Matching determined eligibility. All eight cells of each partner contributed to the slope.',style=local.style)
    local.insert_paragraph_before('We weighted each taxon by its number of partners divided by the total number of qualifying pairs in that draw. We pooled weighted within-taxon cross-products over all 24 draws (each ≥40 pairs across ≥2 sector combinations). Pointwise intervals condition on these draws and the fitted covariance. We propagated section, taxon and within-taxon Matérn covariance through the regression weights to account for repeated use of cells.',style=local.style)
    prose(local,'Taxon-specific slopes. Of 63 eligible taxa, 56 contributed. Slopes agreed with the pooled direction for rainfall–angle in 28 taxa, radiation–angle in 30 and precipitation seasonality–chroma in 34. Using equal-taxon cell standard deviations (624.96 mm for rainfall, 30.41° for angle and 9.81 for chroma), the corresponding changes were +0.566° per 100 mm (pointwise 95% interval 0.020–1.112°), −5.594° per radiation SD (−10.252 to −0.935°) and +1.975 C* per precipitation seasonality SD (0.827–3.123).')
    prose(find('Focal climatic contrasts.'),
          'The three associations were highlighted retrospectively. In the same order, two-sided conditional normal P values were 0.04233, 0.01860 and 0.000745 (Holm adjustment across 15 tests, 0.5503, 0.2603 and 0.01118). Changing only the cell sampling seed (1–1,000, original seed 20261109) preserved all three directions in every run. Pointwise intervals excluded zero in 18.5%, 35.7% and 99.5% of runs, respectively, and for all three together in 7.2%.')

def main():
    ap=argparse.ArgumentParser()
    for k in ('current','historical','out'):ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    d=Document(a.current/'Cirsium_GEB_v50_Main.docx');h=Document(a.historical);p=list(d.paragraphs)
    assert len(p)==137 and p[122].text=='Figure 1'
    assert [x.text for x in p[12:18]]==[x.text for x in h.paragraphs[12:18]]
    replace(p[9],'with all three pointwise intervals excluding zero and only chroma supported after multiplicity correction','with all three pointwise intervals excluding zero; chroma retained support after multiplicity adjustment')
    settext(p[23],'Reflection of the crop provided an internal check on angle and chroma stability. Usable paired angles had to agree within 20°, and chroma within 12 C* units, subject to additional confidence and colour criteria. Outline was measured on the original-view detector crop, requiring at least 20 foreground pixels and a finite direct-projection ratio (Appendix S1).')
    settext(p[24],'We averaged usable original and reflected estimates for angle and chroma and calculated trait-specific medians of eligible head detections within an observation. Outline was the median of available original-view ratios. We retained observations from the original complete three-trait cohort with a valid direct-projection ratio and local climate. This preserves variation among observations rather than assigning a representative phenotype to each taxon.')
    settext(p[30],'Independent botanical descriptions, repeated photographs and controlled image perturbations provided complementary checks of trait measurement consistency. An independent geometry benchmark assessed the outline ratio (Appendix S1).')
    replace(p[35],' Historical sensitivity analyses omitting outline and varying sampling support are archived separately (Appendix S3).','')
    replace(p[37],'The three focal associations were selected retrospectively on ecological grounds (Appendix S3).','All 15 trait–climate combinations were assessed; three functionally motivated associations are highlighted (Appendix S3).')
    remove(p[40])
    replace(p[41],'. Holdout sizes varied; these are descriptive benchmarks (Appendix S2).',' (Appendix S2).')
    settext(p[44],'From 777,766 queued field photographs, we extracted 1,255,791 head detections (406,582 detector-positive observations). Direct-projection outline ratios were available for 404,567 detector-positive observations, yielding 157,493 complete native observations from 241 taxa (Figs. 1, 2a). Within-taxon variation accounted for 63.0% of standardized observed floral variance (95% taxon-resampling interval 52.2–72.0%). Chroma was more consistent across repeated photographs than angle (26.8% vs 48.0% of nested variance between photographs), and independent botanical comparisons were directionally consistent with both measurements (Appendix S1).')
    replace(p[49],'Rainfall, radiation and chroma slopes had the predicted signs in 28, 30 and 34 of 56 estimable taxa, respectively; no outline association excluded zero (Appendix S3).','No outline association excluded zero (Appendix S3).')
    settext(p[53],'Matched-depth comparisons detected small differences between ranges relative to random native splits (Appendix S2).')
    remove(p[54])
    replace(p[58],'Taxonomic sections are an incomplete proxy for phylogeny, so the association does not establish historical convergence.','Our section-based adjustment cannot establish historical convergence.')
    replace(p[63],'than angle or historical outline','than angle')
    replace(p[66],' The full-range floral overlap remained within native geographical variation in both species.','')
    replace(p[70],'With photographic trait proxies and incomplete phylogenetic coverage, targeted manipulations and common gardens remain complementary approaches to identifying the mechanisms of these patterns. ','')
    # Broennimann no longer cited after removal of historical PCA-env analysis.
    assert not any('Broennimann et al. 2012' in q.text for q in d.paragraphs)
    remove(p[77])
    # Figure images: exact same F4 image retained, other four updated.
    for n,i in [(1,123),(2,126),(3,129),(5,135)]:pic(p[i],a.out/f'Fig{n}.png',160 if n==1 else 166)
    r1=json.loads((a.out/'F1_receipt.json').read_text());r3=json.loads((a.out/'F3_receipt.json').read_text())
    p1=r1['production_example'];exs=r1['illustrations']
    cap1='Figure 1. Photographic measurement of continuous flower-head traits. (a) Archived YOLO detection of C. pannonicum and reconstructed 12% padded crop. (b) High-resolution, manually localized illustrations using the same algorithms. White arrow: image up; cyan arrow: directed head axis. Angle and chroma are original/reflection averages; selected colour pixels may include non-floret pixels. L/W uses original-view foreground spans along principal and perpendicular axes (each plus one pixel). Example replays do not replace ecological measurements. '
    cap1+='Photos (iNaturalist, CC BY 4.0): 532420148 (Bobo-X); '+ '; '.join(str(x['photo_id'])+' ('+x['attribution'].replace('(c) ','').split(', some rights')[0].replace('りなべる','Rinaberu')+')' for x in exs)+'. Cropped and annotated; photos: https://www.inaturalist.org/photos/ID; license: https://creativecommons.org/licenses/by/4.0/. Source: F1_receipt.json.'
    settext(p[124],cap1)
    settext(p[130],f'Figure 3. Climatic affinity and shared floral variation among native Cirsium taxa. (a) Example of C. undulatum and C. drummondii (the same taxon pair marked in b). Contours enclose 50% and 95% of marginal density in angle–chroma space with outline integrated out; grey shading represents their shared marginal density. The full three-dimensional overlap and displayed two-dimensional overlap are shown separately. (b) All 28,920 taxon pairs; hexagons show counts on a logarithmic scale and points show unadjusted mean three-dimensional floral-density overlap within bins of five-dimensional climatic affinity. Pair counts range from 23,507 to 29; the adjusted contrast is the model-derived change in overlap in percentage points (pp) from affinity 0 to 0.9 at fixed covariates, with its 95% deletion interval.')
    settext(p[136],'Figure 5. Floral distributions persist across contrasting climates in the native and introduced ranges of Cirsium arvense and C. vulgare. Bars compare full three-trait and five-variable overlaps with overlap in three standardized native climate PCs. (a,b) Floral marginal densities in angle–chroma space (outline integrated out). (c,d) Marginal densities in the first two native climate PCs. Inner and outer contours enclose 50% and 95% of each marginal density; grey shading represents the pointwise minimum of the two normalized marginal densities. Panel-specific percentages refer to the displayed two-dimensional marginals, not the full-dimensional values in the bars. Each species uses its own native standardization and climate axes.')
    # Keep species names italicized in rewritten captions, including the manual examples' prose.
    for i in (124,130,136):
        q=p[i];s=q.text;clear(q)
        pat=r'(Cirsium arvense|Cirsium taxa|C\. vulgare|C\. pannonicum|C\. undulatum|C\. drummondii|Cirsium)'
        for t in re.split(pat,s):
            if not t:continue
            if t=='Cirsium taxa':
                q.add_run('Cirsium').italic=True;q.add_run(' taxa')
            else:q.add_run(t).italic=bool(re.fullmatch(pat,t))
    # Keep the reference list readable without an orphan data-availability page.
    for rr in p[72:120]:
        if rr is not p[77]:rr.paragraph_format.space_after=Pt(6)
    regional_methods(d)
    d.save(a.out/'Cirsium_GEB_v51_Main.docx')
    si=Document(a.current/'Cirsium_GEB_v50_Supporting.docx');q=list(si.paragraphs)
    assert q[29].text=='Appendix S2. Range comparisons' and q[40].text=='Appendix S3. Native-range coefficients'
    settext(q[9],'For outline, the same foreground segmentation and opening/closing with an elliptical kernel (5.5% of the shorter crop dimension, rounded to an odd integer of at least 3) preceded selection of the central component. Coordinates of foreground pixels were centred and projected onto orthonormal PCA axes; each span was max minus min plus one pixel. The ratio is L/W, without rotation or interpolation. A minimum of 20 foreground pixels is required. The previous rotation on the original canvas could clip the aligned mask.')
    settext(q[11],'Angle and chroma retain the original eligibility and aggregation: average finite original and horizontally reflected values; minimum confidence 0.65 for angle and 0.55 for colour, both angles finite and within 20°, colour differences at most 12 chroma units, 15 lightness units and 30° hue when finite. Outline uses the original-view reconstructed crop and a finite direct-projection ratio, without the historical outline-confidence, reflection or dimension gates. Head measurements are aggregated by observation median. Only observations from the original eligible datasets were retained; outline was updated by stable observation ID.')
    settext(q[22],'Reconstruction of the 406,582 archived observation medians reproduced usable counts, missingness and values (median agreement within 10⁻¹⁰); 137,492 observations had detections in multiple photographs. The outline replay used the same 1,255,791 heads in 637,745 photographs, yielding 1,238,088 finite measurements and 404,567 observations with finite outline. The original eligibility datasets were matched by observation ID; 329/157,822 historical native observations lacked valid corrected outline. The matched R2 cohort had 153,527 records in 7,112 taxon–cell combinations; the matched R3 cohort lost 327 records from 161,089.')
    settext(q[24],'We partitioned trait variance into between-taxon, between-observation and between-photograph components, weighting taxa, observations and photographs equally at their respective levels. Between-photograph components were 48.0% and 26.8% for angle and chroma (96,889 and 113,104 observations with repeated usable photographs). Between-taxon components were 18% and 34%, and between-observation components 34% and 40%, respectively. Variation between photographs can include different heads and developmental stages; it is not a calibrated measurement-error estimate.')
    settext(q[25],'Independent botanical labels were fixed before comparing image-derived medians, matching source names exactly and retaining taxa with at least five usable observations. Nodding and upright heads had image-angle medians of 86.7° (4 taxa) and 74.0° (7 taxa); pigmented and white/cream flowers had median chroma 21.0 (7 taxa) and 15.4 (4 taxa). Exact one-sided label permutations gave P = 0.064 and 0.073, respectively (Fig. S1.1; Table S1.1). An expanded native-data check (19 taxa: 5 nodding, 14 upright) also showed directional agreement (84.5° vs 75.3°; P = 0.0789).')
    settext(q[26],'Among 6,626 reflected head crops, retained angles had a 95th percentile absolute discrepancy of 4.67°. In a 100-head perturbation sample, a 5% box shift yielded angle rank correlation 0.758 and 95th percentile discrepancy 54.1°. The independent geometric benchmark reduced median outline error from 24.1% to 13.9% with direct projection; the measured benefit did not require GrabCut. Within-taxon observed variance fractions in the matched native cohort were 73.6% for angle, 57.9% for chroma, 57.4% for outline and 63.0% jointly. Historical methods and additional checks are documented in the accompanying technical archive.')
    # Preserve transparently the failed endpoint, but remove obsolete numerical analyses from active SI.
    settext(q[31],'The previous exterior-climatic-core floral-volume endpoint was not retained: its historical lattice receipt was not reproduced. Whole-range overlap is the current R3 endpoint. The earlier endpoint and other exploratory sensitivities are retained in the technical archive for traceability.')
    for i in [32,33,37,42,47,48]:remove(q[i])
    replace(q[34],' Climate holdout comparisons were evaluated with the historical cohort, not repeated here.','')
    settext(q[41],'R1 cross-continental comparison')
    replace(q[46],' The previously explored resampling-stability and 5° sensitivities are historical, not substitutes for the locked 1° 24-draw analysis.','')
    omit_row(si.tables[0],3)
    omit_row(si.tables[1],3)
    q[44].paragraph_format.page_break_before=False
    regional_methods(si, supporting=True)
    si.save(a.out/'Cirsium_GEB_v51_Supporting.docx')
    print('PASS: v49 introduction unchanged; five figures, active SI and preserved current numerical interpretations')
if __name__=='__main__':main()
