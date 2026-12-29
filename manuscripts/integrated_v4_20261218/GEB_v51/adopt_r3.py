"""Rebuild from v51 at 3d7f3ae using the adopted R3 evidence in analysis/axis_reanalysis."""
from pathlib import Path
from docx import Document
from docx.shared import Mm,Pt
from docx.oxml.ns import qn
from copy import deepcopy
import re,hashlib,json,shutil,sys,csv
from PIL import Image
import fitz
root=Path('analysis/axis_reanalysis/hv_results')
D=Path('manuscripts/integrated_v4_20261218/GEB_v51/')
def write(p,text,bold=''):
    p.clear()
    if bold:
        assert text.startswith(bold)
        p.add_run(bold).bold=True
        text=text[len(bold):]
    for t in re.split(r'(C\. (?:arvense|vulgare))',text):
        if t:
            r=p.add_run(t)
            if t.startswith('C. '): r.italic=True
def add(prev,text,style='Normal'):
    p=prev._parent.add_paragraph(style=style)
    prev._p.addnext(p._p)
    write(p,text)
    return p
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def edit():
    for ext in ('pdf','png'):
        name='Fig5.'+ext
        shutil.copyfile(root/'density'/name,D/name)
    fn=D/'Cirsium_GEB_v51_Main.docx'
    d=Document(fn)
    p=d.paragraphs
    assert len(d.inline_shapes)==5 and p[130].text.startswith('Figure 5. Floral distributions')
    def put(i,t,b=''):write(p[i],t,b)
    put(8,p[8].text.split('We compared native')[0]+'For two species, 160,762 observations allowed us to compare climatic and floral variation between ranges.','Methods:')
    put(9,p[9].text.split('Native and introduced')[0]+'Native distributions encompassed 100% and 95% of introduced floral trait space in C. arvense and C. vulgare, respectively, but only 22% and 17% of introduced climate space. In C. vulgare, cells with rarer climates tended to have rarer floral trait combinations.','Results:')
    put(10,p[10].text.split('Greater floral')[0]+'Taxa in similar climates shared more floral variation. Both introduced species retained much of their native floral repertoire across contrasting climates.','Main conclusions:')
    put(17,p[17].text.split('How much of the native')[0]+'How much of the floral variation observed in introduced ranges fell within native trait space, and did unusual climates coincide with unusual trait combinations (R3)?')
    put(37,'R3   Floral containment and rarity across ranges')
    put(38,'For each species and range we estimated Gaussian kernel densities for three head traits and five annual climate variables separately, using native means and standard deviations (SDs) and a bandwidth of 0.5 SD. We defined each hypervolume as the highest-density region containing 95% of the probability mass. Containment was the volume shared by the two ranges divided by the introduced volume. We also integrated the pointwise minimum of the densities to measure overlap in the frequencies of trait or climate combinations (Appendix S2).')
    put(39,'Within each introduced range, we asked whether cells with climates rare in the native range also had unusual flower heads. We scored the median climate and trait combinations of each 1° cell by their negative log densities in native reference cells. We correlated the ranks of these scores after centring within 20° regions and tested the association by regional sign flips, with Holm adjustment across the two species (Appendix S2).')
    put(48,'R3   Floral containment across contrasting climates')
    put(49,'In C. arvense and C. vulgare, respectively, native climatic hypervolumes contained just 22.2% and 17.0% of introduced climatic volume. Native floral hypervolumes contained 100.0% and 95.1% of introduced floral volume (Figs 2b,c and 5a–d). Density overlap was also higher for flower heads (95.6% and 93.8%) than for climate (8.5% and 11.0%). The contrast persisted with three axes in both spaces. Floral overlap fell within the range of native geographical holdouts in each species (Appendix S2).')
    put(50,'Across introduced cells of C. vulgare, climatic rarity was weakly associated with floral rarity (ρ = 0.188, adjusted P = 0.002, 1,176 cells). The association was uncertain in C. arvense (ρ = 0.093, adjusted P = 0.252, 893 cells, Fig. 5e,f). Neither species showed a significant association at the individual observation scale (Appendix S2).')
    put(62,'Regional variation within a shared floral repertoire')
    put(63,'The two widespread thistles illustrate how regional variation can coexist with range-wide resemblance. Most of the climate space occupied in their introduced ranges lay outside the native climatic envelope, while nearly all of their floral trait space fell within it. In C. vulgare, cells with climates uncommon in the native range tended to have median combinations of angle, chroma and outline that were uncommon in the native range. A combination can be uncommon yet still fall well inside the native distribution.')
    put(64,'One possibility is that the relative frequencies of existing floral forms vary among localities. Such shifts could change cell medians while preserving a broad floral repertoire, consistent with ecological fitting (Agosta & Klemens 2008). The association across cells did not extend to individual observations. Establishment from different source populations and local responses to climate could both contribute. Common gardens have revealed genetically based differentiation between native and introduced C. arvense (Hodgins et al. 2020).')
    put(67,p[67].text.split('In two species introduced')[0]+'Across the introduced ranges of two thistles, flower heads largely remained within native trait space even as climates differed sharply. In C. vulgare, uncommon climates and uncommon floral combinations also tended to occur in the same localities.')
    put(130,'Figure 5. Climatic and floral distributions across ranges. (a–d) Thick and thin contours enclose 50% and 95% of each two-dimensional marginal distribution. Purple shows the smaller of the two densities on a common scale. Percentages above panels give the share of introduced 95% volume within native space and density overlap (KDE) across all five climate variables or three traits. (e,f) Each point represents a 1° cell in the introduced range. Both axes show rarity ranks centred within 20° regions. Lines show fitted trends with 95% regional bootstrap bands. P values are Holm-adjusted across species.','Figure 5.')
    sh=d.inline_shapes[4]
    rel=sh._inline.graphic.graphicData.pic.blipFill.blip.embed
    part=d.part.related_parts[rel]
    assert part.content_type=='image/png'
    part._blob=(D/'Fig5.png').read_bytes()
    sh.width=Mm(153);sh.height=Mm(153*191/180)
    sh._inline.docPr.set('descr','The introduced floral distributions of both thistles largely occupy native trait space. Climate and floral rarity are weakly associated across introduced cells of C. vulgare.')
    for run in p[130].runs:run.font.size=Pt(9)
    d.save(fn)
    print('Abstract words',len(' '.join(q.text for q in p[4:11]).split()))
    fn=D/'Cirsium_GEB_v51_Supporting.docx'
    d=Document(fn)
    p=d.paragraphs
    put(27,'Table S2.1. Range samples, containment and density overlap')
    t=d.tables[0]
    t.cell(0,0).text='R3   Range comparisons'
    for label,u,v in [('Floral containment','100.0%','95.1%'),('Climatic containment (five variables)','22.2%','17.0%')]:
        last=t.rows[-1]
        last._tr.addnext(deepcopy(last._tr))
        for cell,value in zip(t.rows[-1].cells,[label,u,v]):cell.paragraphs[0].runs[0].text=value
    put(29,'Hypervolume estimation and dimensionality')
    put(30,'We ranked grid or integration points by decreasing density within each range and accumulated probability to 95%. For three traits or three native climate PCs scaled to unit variance we summed lattice cells (spacing 0.25 SD). In C. arvense and C. vulgare, respectively, three-PC climatic containment was 50.7% and 37.8% and density overlap was 24.8% and 38.0%. Complete containment on the floral grid concerns volume, not every observation.')
    put(31,'Five-dimensional climate integration')
    put(32,'Each of three batches contained 16,384 draws from each range KDE. We weighted draws by the reciprocal of their equal-mixture density to integrate volume and by the range density divided by the mixture density to accumulate probability. We averaged batch estimates. Containment varied from 22.1 to 22.3% in C. arvense and 16.5 to 17.3% in C. vulgare. Overlap varied from 8.45 to 8.50% and 11.00 to 11.08%. These ranges describe numerical variation.')
    q=add(p[32],'Rarity of climate and floral combinations','Heading 2')
    q=add(q,'We calculated medians for each variable in each occupied 1° cell. In each of 32 draws we set aside geographically grouped native cells and sampled 256 reference cells from the remaining regions. We standardized each variable within that reference and fitted separate Gaussian densities for five climate variables and three traits (bandwidth 0.5 SD). We averaged negative log densities over draws before ranking introduced cells within species. Higher scores indicate combinations less frequent in the native reference.')
    q=add(q,'We subtracted each 20° region’s mean percentile rank on each axis and correlated the centred ranks. Regions required at least three cells and variation on both axes. Of 896 and 1,188 introduced cells, 893 in 15 regions and 1,176 in 25 regions contributed, respectively. We reversed the signs of regional cross-products in 999 random patterns, including the observed statistic as the 1,000th value for two-sided tests. We used Holm correction across species within each analysis. Figure 5 uses 9,999 resamples of whole regions, holding ranks fixed, for pointwise 95% bands.')
    q=add(q,'Using all native cells gave ρ = 0.094 (adjusted P = 0.241) in C. arvense and 0.179 (0.010) in C. vulgare. Scoring individual observations against all native observations gave ρ = −0.010 (0.169) and −0.020 (0.150). Indicators of falling outside the native 95% climate and trait regions also showed no detectable association (adjusted P = 0.834 for each species, thresholds estimated from 32,768 native KDE draws per space). The two species’ correlations were not directly compared.')
    d.save(fn)

def verify():
    proof=Path('/tmp/proof');proof.mkdir(exist_ok=True)
    for f in D.glob('Cirsium_GEB_v51_*.docx'):
        main='Main' in f.name
        doc=Document(f);old=Document(Path('/tmp/base')/f.name)
        def text(p):return p.text
        if main:
            changed=[i for i,(x,y) in enumerate(zip(old.paragraphs,doc.paragraphs)) if x.text!=y.text]
            assert changed==[8,9,10,17,37,38,39,48,49,50,62,63,64,67,130],changed
            assert len(doc.inline_shapes)==5
            for j,sh in enumerate(doc.inline_shapes):
                def blob(d):return d.part.related_parts[d.inline_shapes[j]._inline.graphic.graphicData.pic.blipFill.blip.embed]._blob
                assert blob(doc)==(blob(old) if j<4 else (D/'Fig5.png').read_bytes())
        else:
            assert list(map(text,old.paragraphs[:27]))==list(map(text,doc.paragraphs[:27]))
            assert list(map(text,old.paragraphs[33:]))==list(map(text,doc.paragraphs[37:]))
            assert [[c.text for c in t._cells] for t in old.tables[1:]]==[[c.text for c in t._cells] for t in doc.tables[1:]]
        pdf=fitz.open(f.with_suffix('.pdf'))
        print(f.name,len(pdf))
        for i,pg in enumerate(pdf):
            print(i+1,pg.get_text()[:44].replace('\n',' '),pg.get_text()[-50:].replace('\n',' '))
            pg.get_pixmap(matrix=fitz.Matrix(.85,.85)).save(proof/f'{f.stem}-{i+1:02d}.png')
        (proof/(f.stem+'.txt')).write_text('\n'.join(pg.get_text() for pg in pdf))
    print('PASS R1 R2 and first four figures unchanged')
    (D/'F5_receipt.json').write_text(json.dumps(dict(source='c2f7297cfabf83f96639d5c54614bcdd2d85f7c2',figure='analysis/axis_reanalysis/hv_results/density',sha256=sha(D/'Fig5.png'),native=[45800,30494],introduced=[40479,43989],cells=[893,1176],volume_run=52544986744,rarity_run=52548248902,rank_run=52554905006),indent=2)+'\n')
    sums=D/'SHA256SUMS'
    paths=[D/line[66:] for line in sums.read_text().splitlines() if line.strip()]
    sums.write_text(''.join(sha(f)+'  '+f.name+'\n' for f in paths))
if __name__=='__main__':
    edit() if sys.argv[1]=='edit' else verify()
