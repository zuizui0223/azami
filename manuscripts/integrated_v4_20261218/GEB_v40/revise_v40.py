from pathlib import Path
from docx import Document
from docx.shared import Inches
from docx.oxml.ns import qn
from shutil import copyfile
h=Path(__file__).resolve().parent
src=h.parent/'GEB_v39'
if not src.exists():src=h.parent/'v39'
d=Document(src/'Cirsium_GEB_v39_Main.docx')
def sub(i,old,new):
    p=d.paragraphs[i]
    found=[r for r in p.runs if old in r.text]
    assert len(found)==1,(i,old,p.text)
    found[0].text=found[0].text.replace(old,new)
sub(9,'Within-taxon variation accounted for 70.5% of observed floral variance. Adjusted floral overlap increased','Across 29,161 taxon pairs, adjusted floral overlap increased')
sub(9,'Within taxa, heads faced farther down with rainfall and farther up with radiation, whereas chroma increased with precipitation seasonality.','Within taxa, chroma increased with precipitation seasonality; head angle showed weaker associations in the predicted directions: downwards with rainfall and upwards with radiation.')
sub(10,'and regional gradients suggest contrasting roles of protection, display and pigmentation. Persistence of floral distributions across unfamiliar climates argues against strong, uniform developmental plasticity alone and is consistent with longer-term differentiation.','and regional gradients suggest roles for pigmentation, protection and display. Persistence of native floral diversity across unfamiliar climates argues against strong, uniform developmental plasticity alone.')
sub(47,'The three focal pointwise intervals excluded zero (Fig. 3d).','The three focal pointwise intervals excluded zero (Fig. 3d), but only the chroma association remained after Holm correction across all 15 combinations (Appendix S3).')
sub(50,'fell within the native geographical holdout range and exceeded its median in both species.','fell within the native geographical holdout range in both species.')
sub(53,'The climatic resemblance among thistle taxa and the contrasting regional gradients in head orientation and chroma connect floral form to ecological function. The persistence of floral distributions across introductions provides a complementary test of the origin of these gradients.','Climate-associated floral resemblance across taxa and regional gradients in chroma and head orientation suggest functional links between floral form and environment. Introductions across continents provide a complementary test of whether a strong uniform developmental response can explain these patterns.')
sub(60,'Opposing rainfall and radiation gradients are consistent with contrasting demands of protection and display.','Although less robust to multiplicity adjustment than the chroma association, the opposing orientation gradients match predictions from contrasting demands of protection and display.')
sub(68,'This weighs against strong uniform plasticity alone and is consistent with differentiation accumulated over generations.','Existing floral diversity thus spans contrasting climates, weighing against strong, uniform developmental plasticity alone.')
sub(69,'Heterogeneous plasticity, selection on standing variation (Barrett & Schluter 2008) and multiple introduction histories (Dlugosch & Parker 2008) could coexist with such persistence.','Differentiation accumulated over generations remains a hypothesis for the regional gradients, not an inference from persistence alone. Heterogeneous plasticity, selection on standing variation (Barrett & Schluter 2008) and multiple introduction histories (Dlugosch & Parker 2008) could coexist with such persistence.')
sub(72,'Opposing orientation gradients and seasonal chroma variation suggest distinct functions of floral protection, display and pigmentation. Across continents, floral persistence in unfamiliar climates argues against strong, uniform developmental plasticity alone and is consistent with longer-term differentiation.','Seasonal chroma variation and opposing orientation gradients suggest roles for pigmentation, floral protection and display. Across continents, introduced thistles retained native floral diversity, with overlap within the range among native regions, arguing against strong, uniform developmental plasticity alone.')
for n in (1,3):
    p=d.paragraphs[next(i for i,x in enumerate(d.paragraphs) if x.text==f'Figure {n}')+1]
    for r in list(p.runs):
        if r._r.xpath('.//w:drawing'):
            for b in r._r.xpath('.//a:blip'):
                rid=b.get(qn('r:embed'))
                if rid:d.part.drop_rel(rid)
            r._r.getparent().remove(r._r)
    p.add_run().add_picture(str(h/f'Fig{n}.png'),width=Inches(6.52))
d.save(h/'Cirsium_GEB_v40_Main.docx')
for ext in ('docx','pdf'):
    copyfile(src/f'Cirsium_GEB_v39_Supporting.{ext}',h/f'Cirsium_GEB_v40_Supporting.{ext}')
