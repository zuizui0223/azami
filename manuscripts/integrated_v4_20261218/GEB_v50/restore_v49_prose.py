"""Restore 25 Dec v49 prose; preserve 29 Dec v43 analyses, five figures and SI."""
import argparse, hashlib, io, shutil
from copy import deepcopy
from pathlib import Path
from docx import Document
from docx.oxml.ns import qn

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--historical',type=Path,required=True)
    ap.add_argument('--current',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    assert sha(a.historical)=='9ecd3d5c4845a5ef53ef2766c753d3251cf9fb34aaffeeb18c494a441bce0b23'
    d=Document(a.historical);current=Document(a.current/'Cirsium_GEB_v43_Main.docx')
    p=list(d.paragraphs); c=list(current.paragraphs); old=[x.text for x in p]
    assert len(p)==137 and p[122].text=='Figure 1' and len(c)==133
    changed=set()
    def sub(i,old,new):
        found=0
        for run in p[i].runs:
            if old in run.text:
                found+=run.text.count(old)
                run.text=run.text.replace(old,new)
        assert found==1,(i,old,found)
        changed.add(i)
    def whole(i,new):
        assert len(p[i].runs)==1,(i,len(p[i].runs))
        p[i].runs[0].text=new
        changed.add(i)
    # Abstract: retain v49 framing, update physical counts and estimates.
    sub(7,'242 ','241 ')
    sub(8,'157,822','157,493');sub(8,'161,089','160,762')
    sub(9,'29,161','28,920');sub(9,'4.7 percentage','4.8 percentage')
    sub(9,'with the strongest support for chroma','with all three pointwise intervals excluding zero and only chroma supported after multiplicity correction')
    sub(9,'95.5%','95.6%')
    sub(9,'8.4% and 10.9%. Outside native climatic cores, 99.98% and 98.58% of introduced floral volume lay within native floral space, spanning 88.0% and 92.6% of native floral volume, respectively.','8.5% and 11.0%. Both floral overlaps fell within the native geographical holdout ranges.')
    sub(10,'trait-specific gradients link climate to','trait-specific gradients suggest links between climate and')
    sub(10,'Existing floral diversity thus spans climates beyond the native range.','Existing floral diversity thus spans contrasting realized climatic distributions.')
    # v49 Introduction (13–17) preserved verbatim.
    sub(19,', including floral space beyond the native climatic core','')
    sub(22,'outline was the height-to-width ratio of the principal-axis-aligned foreground bounding rectangle','outline was the ratio of the projected principal-axis span to the perpendicular span (each plus one pixel) of the original foreground mask, calculated directly without rotating or resampling the raster')
    whole(23,'Reflection of the crop provided an internal check on angle and chroma stability under a transformation that should preserve both traits. Their archived reflection and quality criteria were retained: usable paired angles had to agree within 20°; the permitted chroma discrepancy was 12 C* units, with additional colour and confidence criteria. Corrected outline used the original-view masks from the original detector boxes and re-downloaded photographs, requiring at least 20 foreground pixels and a finite direct-projection ratio, without the historical outline-specific reflection and other quality gates (Appendix S1).')
    whole(24,'We averaged usable angle and chroma estimates from original and reflected crops, then calculated trait-specific medians of eligible head detections within each observation; photo-level medians were retained for repeatability checks. Corrected outline was the median of available original-view head ratios. An analytical record comprised three continuous traits and its local climate. We retained the historical complete three-trait cohort, excluding records without valid corrected outline and adding no newly eligible records. This procedure retains variation among observations rather than assigning a representative phenotype to each taxon. Exhaustive head detection is not required because the ecological unit is an observation with usable measurements, not the number of heads in the photograph (Appendix S1).')
    sub(26,'157,822','157,493');sub(26,'242 accepted','241 accepted')
    sub(27,'161,089 had complete information for the three focal photographic traits and required annual climate variables','160,762 historical complete observations had valid corrected outline and required annual climate variables');sub(27,'45,875/40,577','45,800/40,479');sub(27,'30,560/44,077','30,494/43,989');sub(27,' The genus-wide and focal-species datasets share 76,435 records.','')
    whole(29,'We evaluated observed within-taxon variation and photographic measurement consistency (Appendix S1; Fig. S1.1; Table S1.1). We partitioned the trace of the standardized observation-level phenotype covariance into within- and among-taxon components with equal taxon weight and 9,999 taxon resamples.')
    sub(30,'changes under reflection, crop displacement and resolution perturbations.','changes under reflection, crop displacement and resolution perturbations. Nested outline repeatability and perturbation statistics refer to the historical measurement; the corrected outline was assessed in a separate geometric audit.')
    sub(34,'29,161','28,920')
    sub(35,'We checked sensitivity to omission of outline and to sparse taxon sampling (Appendix S3).','Historical sensitivity analyses omitting outline and varying sampling support are archived separately (Appendix S3).')
    sub(37,'7,117','7,112');sub(37,'153,843','153,527')
    sub(39,' and three seasonal variables (precipitation and radiation in the observation month, maximum temperature in the preceding month)','')
    whole(40,'The historical analysis also classified introductions outside the background-corrected native 95% climatic core using two-dimensional PCA-env (Broennimann et al. 2012, Petitpierre et al. 2012). After outline correction, the exterior floral-volume lattice did not reproduce the historical receipt; these volume estimates and the unreplayed seasonal and regional sensitivities are retained as historical results only (Appendix S2).')
    whole(44,'From 777,766 queued field photographs, we extracted 1,255,791 head detections (406,582 detector-positive observations). Corrected outline ratios were available for 404,567 detector-positive observations, yielding 157,493 complete native observations from 241 taxa within the historical cohort (Figs. 1, 2a). Within-taxon variation accounted for 63.0% of standardized observed floral variance (95% taxon-resampling interval 52.2–72.0%). In the archived repeatability assessment, between-photograph variation accounted for 26.8% of nested chroma variance, compared with 48.0% for angle and 52.2% for the historical outline measurement. Independent botanical comparisons showed directionally consistent differences in angle (nodding versus upright) and chroma (pigmented versus white or cream; Appendix S1).')
    sub(46,'29,161','28,920');sub(46,'38.3%','39.0%');sub(46,'4.7 percentage','4.8 percentage');sub(46,'2.5–6.8','2.8–6.8');sub(46,'without outline and in 13,635','in 13,534');sub(46,'0.033, deletion interval 0.009–0.056','0.035, deletion interval 0.013–0.056')
    sub(48,'+0.117, 95% pointwise interval 0.005–0.229','+0.116, 95% pointwise interval 0.004–0.228');sub(48,'−5.79°','−5.59°');sub(48,'−0.190, interval −0.343 to −0.037','−0.184, interval −0.337 to −0.031')
    sub(49,'+2.02 C*','+1.98 C*');sub(49,'+0.206, 95% pointwise interval 0.090–0.322','+0.201, 95% pointwise interval 0.084–0.318')
    sub(49,'Chroma remained supported under full-family multiplicity adjustment; taxon-level slopes and spatial sensitivities, including the weaker rainfall result, are reported in Appendix S3.','Only chroma remained supported under Holm adjustment across all 15 combinations. Rainfall, radiation and chroma slopes had the predicted signs in 28, 30 and 34 of 56 estimable taxa, respectively; no outline association excluded zero (Appendix S3).')
    sub(52,'95.5%','95.6%');sub(52,'8.4% and 10.9%','8.5% and 11.0%')
    sub(52,'. Between-range climate overlap was near the native median in C. arvense and lower in C. vulgare. Seasonal climate overlap was intermediate (50.4% and 49.6%). Floral overlap exceeded annual and seasonal climate overlap in all 124 supported introduced regions when compared at equal dimensionality (Appendix S2).',' (Appendix S2).')
    whole(53,'Equal-depth native–native overlaps were 0.980–0.986 and 0.975–0.982, compared with matched-depth native–introduced overlaps of 0.952–0.960 and 0.932–0.942, respectively (Appendix S2). Range differences were therefore small but discernible.')
    whole(54,'These whole-range results establish floral persistence across contrasting climatic distributions; they do not quantify the floral volume specifically beyond the native climatic core after outline correction (Appendix S2).')
    sub(57,'242 thistle taxa','241 thistle taxa')
    sub(58,'4.7-percentage-point','4.8-percentage-point')
    sub(58,'and ecological sorting and shared ancestry may also contribute to the distribution of floral forms.','and ecological sorting and shared ancestry may also contribute to the distribution of floral forms. Taxonomic sections are an incomplete proxy for phylogeny, so the association does not establish historical convergence.')
    sub(63,'than angle or outline','than angle or historical outline')
    sub(66,'Even beyond the native climatic core, almost all introduced floral volume fell within native floral space.','The full-range floral overlap remained within native geographical variation in both species.')
    # Keep all v49 prose/citations except documented edits. Import exact v43 figure block
    # with image relationships remapped, rather than reusing obsolete v49 visuals.
    for i in range(122,137):
        new=deepcopy(c[i-4]._p)
        for blip in new.xpath('.//a:blip'):
            attr=qn('r:embed'); oldid=blip.get(attr)
            blob=current.part.related_parts[oldid].blob
            rid,_=d.part.get_or_add_image(io.BytesIO(blob));blip.set(attr,rid)
        for h in new.xpath('.//w:hyperlink'):
            attr=qn('r:id'); rid=h.get(attr)
            if rid:
                rel=current.part.rels[rid];h.set(attr,d.part.relate_to(rel.target_ref,rel.reltype,is_external=True))
        p[i]._p.getparent().replace(p[i]._p,new)
    for i in range(122):
        if i not in changed: assert p[i].text==old[i]
    # preserve exactly all five v43 captions and embedded figure images.
    final=d.paragraphs
    assert [x.text for x in final[122:]]==[x.text for x in c[118:]]
    def image_hashes(doc):
        return [hashlib.sha256(doc.part.related_parts[x.get(qn('r:embed'))].blob).hexdigest() for x in doc.element.body.xpath('.//a:blip')]
    assert image_hashes(d)==image_hashes(current)
    assert [final[i].text for i in range(12,18)]==old[12:18]
    assert [final[i].text for i in range(69,72)]==old[69:72]
    out=a.out/'Cirsium_GEB_v50_Main.docx';d.save(out)
    for ext in ('pdf','docx'):
        shutil.copyfile(a.current/f'Cirsium_GEB_v43_Supporting.{ext}',a.out/f'Cirsium_GEB_v50_Supporting.{ext}')
    for n in range(1,6):
        for ext in ('pdf','png'): shutil.copyfile(a.current/f'Fig{n}.{ext}',a.out/f'Fig{n}.{ext}')
    print('Changed historical prose paragraphs:', sorted(changed), '; preserved:',122-len(changed),'; five figure image hashes/captions exact.')
if __name__=='__main__':main()
