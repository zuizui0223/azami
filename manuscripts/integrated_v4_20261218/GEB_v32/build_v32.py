"""GEB v32: three principal results; preserve secondary climate breadth in SI."""
from pathlib import Path
from copy import deepcopy
import shutil,re
from docx import Document
from docx.shared import Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH
root=Path(__file__).resolve().parent
def prior(n):
    a=root.parent/('v'+str(n) if (root.parent/('v'+str(n))).exists() else 'GEB_v'+str(n))
    return a/'output' if (a/'output'/f'Cirsium_GEB_v{n}_Main.docx').exists() else a
out=root/'output';out.mkdir(exist_ok=True)
for i in range(1,5):
    for ext in ['pdf','png']:shutil.copyfile(prior(31 if i<4 else 30)/f'Fig{i}.{ext}',out/f'Fig{i}.{ext}')
def st(p,t):
    # Preserve formatting of the abstract label and italicize scientific names.
    runs=list(p.runs)
    if runs and runs[0].bold and ':' in runs[0].text and p.text.startswith(('Aim:','Methods:','Results:','Main conclusions:')):
        k=t.index(':')+1; runs[0].text=t[:k]+' ';t=t[k:].lstrip()
        for r in runs[1:]:r._r.getparent().remove(r._r)
        prop=None
    else:
        prop=deepcopy(runs[0]._r.rPr) if runs and runs[0]._r.rPr is not None else None
        for r in runs:r._r.getparent().remove(r._r)
    for x in re.split(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare)',t):
        if not x:continue
        r=p.add_run(x)
        if prop is not None:r._r.insert(0,deepcopy(prop))
        if re.fullmatch(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare)',x):r.italic=True
def rm(p):p._p.getparent().remove(p._p)
d=Document(prior(31)/'Cirsium_GEB_v31_Main.docx');p=list(d.paragraphs)
s=Document(prior(31)/'Cirsium_GEB_v31_Supporting.docx');q=list(s.paragraphs)
# Preserve original conditional methods, quantities and table, rather than recalculate.
q[32].insert_paragraph_before('Matched floral combinations and climate availability',style='Heading 2')
for i in [51,52,53,54,55]:
    z=p[i].text.replace('Fig. 5, Table 1','Table S2.6').replace('Table 1, Appendix S2','Table S2.6').replace('Appendix S2; Tables','Tables')
    q[32].insert_paragraph_before(z,style='Normal')
q[32].insert_paragraph_before('The estimates depended on climatic representation and availability. Under full-range matching, mean matched-form volume changed by −10.5% in C. arvense and +8.7% in C. vulgare (Table S2.6); shared climatic support comprised 11–14% of native and 20–26% of introduced mass before renormalization. The unadjusted C. arvense ratio was 0.969 with three annual PCs but 1.284 with five annual variables. These comparisons concern occupancy in available climates rather than an intrinsic breadth of floral forms.',style='Normal')
# Place old main table after existing S2.5 and before Appendix S3.
q[49].insert_paragraph_before(p[147].text.replace('Table 1.','Table S2.6.'),style='Normal')
q[49]._p.addprevious(deepcopy(d.tables[0]._tbl))
q[49].insert_paragraph_before(p[148].text,style='Normal')
d.tables[0]._tbl.getparent().remove(d.tables[0]._tbl)
# Remove former R4b frequency/colour section rather than promote the shared-mass statistic.
for i in [28,29,30]:rm(q[i])
for i in [32,36,46]:st(q[i],q[i].text.replace('R4   ',''))
st(q[31],'Secondary analysis: conditional climate breadth')
st(q[46],'Numerical integration of annual climatic distributions')
# Preserve secondary observer caveat in method supplement.
q[23].insert_paragraph_before(p[97].text,style='Normal')
# Remove extraneous main methods, results, separate table, and Fig. 5.
for i in [49,50,51,52,53,54,55,67,68,69,70,86,88,89,90,91,97,147,148,161,162,163]:rm(p[i])
changes={
 7:'Methods: We quantified head angle, corolla chroma and projected outline from 157,822 native observations and compared joint distributions of traits across and within taxa. For two widespread introduced species, we compared floral and climatic distributions across ranges using 161,089 observations and quantified how much native floral diversity occurred beyond the native climatic core.',
 8:'Results: Within-taxon variation accounted for 70.5% of observed multivariate trait variance. Taxa in similar climates shared slightly more floral variation. Regional gradients within taxa linked wetter climates to more downward-facing heads, higher radiation to more upward-facing heads, and rainfall seasonality to higher chroma. Floral overlap between ranges greatly exceeded annual climate overlap (0.955 versus 0.084 in C. arvense; 0.938 versus 0.109 in C. vulgare). Beyond the native climatic core, nearly all floral volume fell within native floral space and covered 88.0% and 92.6% of native floral volume, respectively.',
 19:'For C. vulgare, continental comparisons have documented shifts in climatic occupancy (Cruz Román et al. 2021). In another thistle, Centaurea diffusa, common-garden experiments linked invasion history to variation in morphology and life history (Turner et al. 2015). Intraspecific trait variation has also been related to invasion-associated niche dynamics across alien plants (Cao Pinna et al. 2025). Yet climatic niche shifts alone do not reveal whether the flowers occurring in unfamiliar climates are novel forms or part of the diversity already present in the native range.',
 20:'We use introductions as a natural experiment to examine a distributional prediction of plasticity. If most plants respond strongly in the same direction to a shared change in developmental conditions, the distribution of floral traits should shift appreciably. We compare native and introduced ranges in annual climate, seasonal climate around the observation date and floral traits, and quantify how much native floral diversity occurs beyond the native climatic core (R3). This measures the net outcome of introduction; direct estimates of plasticity require the same genotypes grown across environments.',
 22:'We treated each observation as a point in the joint distribution of floral traits and local climate. R1 compares floral distributions among taxa, and R2 asks how regional trait medians vary with climate within taxa. R3 compares floral and climatic distributions separately across ranges and examines floral space beyond the native climatic core.',
 45:'For annual climate, we estimated overlap by importance sampling from an equal mixture of the two range-specific KDEs (three batches of 32,768 points; Appendix S2). We also compared three floral traits and three seasonal variables (precipitation and radiation in the observation month and maximum temperature in the preceding month), integrating densities on a lattice with step 0.25. Appendix S2 compares all three domains at equal dimensionality and examines geographic replication (Table S2.4 reports retained climate variance).',
 46:p[46].text.replace('Neither the whole-range overlap nor the conditional climate volumes depend on this classification.','Whole-range overlap does not depend on this classification.'),
 63:'A regional median can shift with rainfall even if wet and dry regions share the same range of head angles. We therefore asked whether introduction into unfamiliar climates had displaced floral distributions in the two focal species, or whether the existing floral repertoire persisted.',
 65:'Native and introduced ranges overlapped more in floral traits than in annual climate in C. arvense (0.955 versus 0.084) and C. vulgare (0.938 versus 0.109; Fig. 4). Thus only 4.5% and 6.2% of smoothed floral probability mass, respectively, was unmatched between ranges, compared with 91.6% and 89.1% of annual climate mass. Seasonal climate overlap was 0.504 and 0.496, respectively. Using three annual principal components instead of five climate variables increased annual overlap to 0.248 and 0.380, respectively, but did not reverse the contrast. Floral overlap exceeded both annual and seasonal overlap in all 124 supported introduced regions in the equal-dimensional comparisons (Appendix S2).',
 87:'Persistence of floral diversity in unfamiliar climates',
 93:'If most populations responded to new conditions by changing head angle or pigmentation in the same direction, a large response relative to variation within populations should reduce floral overlap between ranges. Instead, overlap exceeded 0.93 in both species, and flowers beyond the native climatic core represented about nine-tenths of native floral volume. These findings extend occurrence-based evidence of climatic niche shifts in C. vulgare (Cruz Román et al. 2021) by showing that unfamiliar climates can be occupied without wholesale displacement of floral form. Climate availability and representation influenced estimates of climatic breadth at matched floral combinations, which were not consistent across species and adjustments (Appendix S2).',
 100:p[100].text.replace(' The two introduced species differed in how much climate space familiar forms occupied.',''),
 160:'Figure 4. Floral distributions persist across contrasting climates in the native and introduced ranges of Cirsium arvense and C. vulgare. (a,b) Marginal density regions of head angle and chroma (outline integrated out). (c,d) Marginal density in the first two native climatic principal components. Inner and outer contours enclose 50% and 95% of marginal density; overlap percentages refer to the full distributions of three floral traits and five annual climate variables, respectively. Each species uses its own native standardization and climate axes.'
}
# Keep discussion heading anchored to two paragraphs, without duplication.
rm(p[87]);changes.pop(87)
st(p[92],'Persistence of floral diversity across evolutionary timescales')
for i,t in changes.items():st(p[i],t)
p[159].clear();p[159].alignment=WD_ALIGN_PARAGRAPH.LEFT;p[159].paragraph_format.left_indent=Mm(0)
p[159].add_run().add_picture(str(out/'Fig4.png'),width=Mm(d.sections[0].page_width.mm-d.sections[0].left_margin.mm-d.sections[0].right_margin.mm))
for rid,rel in list(d.part.rels.items()):
    if rel.reltype.endswith('/image') and not d.part.element.xpath(f'.//*[@r:embed="{rid}"]'):d.part.drop_rel(rid)
for table in s.tables:
    if len(table.rows)<=9:
        for row in table.rows[:-1]:
            for cell in row.cells:
                for par in cell.paragraphs:par.paragraph_format.keep_with_next=True
d.save(out/'Cirsium_GEB_v32_Main.docx');s.save(out/'Cirsium_GEB_v32_Supporting.docx')
