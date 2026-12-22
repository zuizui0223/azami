from pathlib import Path
from docx import Document
from copy import deepcopy
import re,shutil
root=Path(__file__).resolve().parent
src=root.parent/'v35'/'output'
if not src.exists():src=root.parent/'GEB_v35'
out=root/'output';out.mkdir(exist_ok=True)
d=Document(src/'Cirsium_GEB_v35_Main.docx');p=d.paragraphs
def setp(i,text,label=None):
    a=p[i];fmt=deepcopy(a.runs[1 if label else 0]._r.rPr)
    if label:
        assert a.runs[0].text==label
        rr=a.runs[1:]
    else:rr=a.runs
    for r in rr:r._r.getparent().remove(r._r)
    for part in re.split(r'(C\. arvense|C\. vulgare|Cirsium)',text):
        if not part:continue
        r=a.add_run(part)
        if fmt is not None:r._r.insert(0,deepcopy(fmt))
        if re.fullmatch(r'C\. arvense|C\. vulgare|Cirsium',part):r.italic=True
setp(8,'Chroma was comparatively stable across photographs. Within-taxon variation accounted for 70.5% of observed floral variance. Adjusted floral overlap increased by 4.7 percentage points across a 0.9 climatic affinity contrast. Within taxa, wetter climates corresponded on average to more downward-facing heads, higher radiation to more upward-facing heads, and rainfall seasonality to greater chroma, the most geographically consistent association. Floral overlap between ranges far exceeded annual climate overlap (0.955 versus 0.084 in C. arvense; 0.938 versus 0.109 in C. vulgare) and fell within native geographical holdout ranges. Flowers beyond the native climatic core covered 88.0% and 92.6% of native floral volume.','Results: ')
setp(9,'Climatic resemblance among taxa is consistent with convergence, while regional gradients suggest roles for protection, floral display and pigmentation. Introductions across continents expose thistles to unfamiliar climates without floral displacement exceeding native geographical variation. This argues against strong, uniform developmental plasticity alone and is consistent with longer-term differentiation. Photographic phenotyping resolves colour particularly well and provides approximate orientation distributions.','Main conclusions: ')
setp(59,'Head orientation tracked contrasting climatic axes on average within taxa: heads faced further down with greater rainfall and further up with greater radiation (Fig. 3a,b). Both effects were estimated while holding the other annual climate variables constant. At 1°, the standardized coefficients were +0.117 and −0.190, respectively; equivalent to about 0.57° farther down per additional 100 mm of annual rainfall and 5.79° farther up per one standard deviation of radiation; both retained their directions at 5°, although the radiation interval included zero and geographic block checks weakened the rainfall association. Among 56 taxa with estimable individual slopes, 27 and 29 showed the predicted rainfall and radiation directions, respectively.')
setp(60,'Corolla chroma increased with rainfall seasonality (β = +0.206 at 1°, equivalent to +2.02 C* units per climate SD; Fig. 3c), the most consistent focal association across resolutions and geographic block checks. Of 56 taxa with estimable individual slopes, 34 showed this direction. At 1°, the three focal coefficients had pointwise 95% intervals excluding zero; the other twelve did not (Fig. 3d), although some non-focal coefficient magnitudes were comparable. The results indicate pooled associations with distinct functional interpretations, not exclusive effects or invariant taxon-level responses. Appendix S4 reports taxon-specific slopes and the three-contrast sensitivity analysis.')
old=p[63].text
assert 'fell within the range of native geographical holdout overlaps (Appendix S2).' in old
setp(63,old.replace('fell within the range of native geographical holdout overlaps (Appendix S2).','fell within native geographical holdout ranges (C. arvense: median 0.897, range 0.679–0.964, 18 holdouts; C. vulgare: median 0.917, range 0.821–0.952, 11 holdouts; Appendix S2).'))
setp(55,p[55].text.replace('Both contrasts were in the expected direction (Fig. 1d,e; Table S1.1).','Both contrasts were in the expected direction (Fig. 1d,e; Table S1.1). A separate verified native-data replay expanded the orientation comparison to 19 taxa (median 84.5° for five nodding, 75.3° for 14 upright taxa; Appendix S1).'))
setp(68,'Photographic measurements retain variation lost when individual observations are replaced by species averages: 70.5% of standardized observed variation occurred within taxa, and this predominance persisted without outline. This is observed rather than error-free biological variance. Chroma was comparatively stable; orientation is a coarse image-referenced proxy and varied substantially among photographs of the same observation. Repeated images and botanical comparisons quantify complementary aspects of measurement, including variation between actual heads. Comparing full distributions, rather than species means, allows variation in the frequency of forms to contribute to climatic resemblance.')
setp(73,p[73].text.replace('The same trait shifted in opposite directions','Pooled regional head angles shifted in opposite directions').replace('Within-taxon centring separates these regional gradients from differences in species composition.','Within-taxon centring separates these pooled regional gradients from differences in species composition, although individual taxa varied in direction.'))
# Expanded Japanese reference: sparse support; separate native measurement archive.
si=Document(src/'Cirsium_GEB_v35_Supporting.docx')
sp=si.paragraphs
def append_text(para,text):
    para.add_run(' '+text)
append_text(sp[26],'As an independent extension, we froze 41 new written orientation labels from the National Museum of Nature and Science, Japan (18 upright, 23 nodding), excluding six ambiguous or contradictory taxa before measuring angles. Using the verified S1 native observation archive, exact names, angle quality eligibility and at least five observations, only two new taxa (both upright) qualified. A comparison in the new Japanese panel was therefore not estimable. A second independent extension locked 13 global flora labels (four nodding, nine upright); six qualified (one nodding, five upright; 83.3° versus 67.4°). Across both extensions and the historical panel, five nodding and 14 upright taxa had medians 84.5° versus 75.3° (78.6% correct cross-category pair ordering; Monte Carlo directional permutation P = 0.0789, 99,999 reassignments). The global extension alone is sparse (P = 0.169), and the combined result is descriptive. This verified native-data replay uses a different cohort from Fig. 1d and is not a calibration of absolute head angle.')
# Verified climate reference, run 51000986448: identical floral holdouts.
setp(63,p[63].text+' Annual climate overlap within the same holdouts ranged from nearly zero to 0.363 (median 0.072) and 0.027 to 0.381 (median 0.180), respectively. Between-range climatic dissimilarity was thus comparable to the median native holdout for C. arvense and greater for C. vulgare, while floral overlap was above both native holdout medians (Appendix S2).')
append_text(sp[34], 'Using the same 20° holdouts and five annual climate variables standardized to the full native range, we computed overlap by importance sampling from the equal mixture of the two Gaussian KDEs (bandwidth 0.5; three batches of 8,192 integration points). Median climate overlaps (range) were 0.0716 (0.00014–0.3633) and 0.1798 (0.0275–0.3807), respectively. The numerical replay of full between-range climate overlap was 0.0847 and 0.1072, respectively, consistent with the higher-integration estimates in Fig. 4. Eight of 18 and eight of 11 holdouts, respectively, had greater climate overlap than the between-range comparison. The new climate reference estimates are descriptive and use exactly the same geographical cohorts and floral overlaps as above.')
d.save(out/'Cirsium_GEB_v36_Main.docx')
for f in src.glob('*'):
 if f.name.startswith('Fig'):shutil.copyfile(f,out/f.name)
si.save(out/'Cirsium_GEB_v36_Supporting.docx')
print('Abstract words',sum(len(p[i].text.split()) for i in range(3,10)))
