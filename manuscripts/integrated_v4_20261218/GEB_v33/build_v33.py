from pathlib import Path
import sys, shutil, re
from copy import deepcopy
import numpy as np,pandas as pd
from scipy.stats import norm
from docx import Document
from docx.shared import Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH
root=Path(__file__).resolve().parent
prior=root.parent/('v32' if (root.parent/'v32').exists() else 'GEB_v32')
prior=prior/'output' if (prior/'output').exists() else prior
out=root/'output';out.mkdir(exist_ok=True)
v30=root.parent/('v30' if (root.parent/'v30').exists() else 'GEB_v30')
# Reuse archived exact all-pair data and drawing code, with only the annotation changed.
source=(v30/'build_v30.py').read_text()
prefix=source[:source.index('def fig3():')]
prefix=prefix.replace("root=Path(__file__).resolve().parent","root=Path(__file__).resolve().parent").replace("Adjusted β = 0.037\\n95% CI: 0.020–0.055","Adjusted β = 0.037 [0.020, 0.055]\\nAffinity 0 → 0.9: +4.7 pp [2.5, 6.8]")
exec(prefix)
prior=root.parent/("v32" if (root.parent/"v32").exists() else "GEB_v32");prior=prior/"output" if (prior/"output").exists() else prior
fig2()
for i in [1,4]:
    for ext in ['pdf','png']:shutil.copyfile(prior/f'Fig{i}.{ext}',out/f'Fig{i}.{ext}')
d=pd.read_csv(src/'r2_partial_bins.csv')
r=pd.read_csv(root/'inputs/r2_regional_intervals_log_precision.csv');r=r[r.degrees==1]
axes=['annual_rain','mean_temperature','radiation','temperature_seasonality','precipitation_seasonality']
traits=['angle','chroma','outline']
focus=[('annual_rain','angle'),('radiation','angle'),('precipitation_seasonality','chroma')]
mat=r.pivot(index='trait',columns='axis',values='beta').loc[traits,axes].to_numpy()
f=plt.figure(figsize=(168/25.4,5.35))
gs=f.add_gridspec(2,3,left=.15,right=.97,top=.86,bottom=.16,height_ratios=[1.1,.85],hspace=.85,wspace=.28)
mx=np.ceil(max(abs(d.climate.min()),abs(d.climate.max()))*5)/5
ym=.5
for j,(key,trait) in enumerate(focus):
    a=f.add_subplot(gs[0,j]);rr=r[(r.axis==key)&(r.trait==trait)].iloc[0];b,lo,hi=rr[['beta','conditional_model_lo','conditional_model_hi']]
    t=d[d.axis==key].sort_values('climate');np.testing.assert_allclose(t.beta,b,atol=1e-6)
    x=np.linspace(t.climate.min(),t.climate.max(),100)
    col=navy if j<2 else purple
    ymax=max(abs(t.partial_residual).max(),abs(x).max()*max(abs(lo),abs(hi)))
    ym=max(ym,np.ceil((ymax+.025)*10)/10)
    a.axhline(0,color='#CCCCCC',lw=.8);a.axvline(0,color='#CCCCCC',lw=.8,ls=':')
    a.fill_between(x,np.minimum(x*lo,x*hi),np.maximum(x*lo,x*hi),color=col,alpha=.18)
    a.plot(x,x*b,color=col,lw=2);a.scatter(t.climate,t.partial_residual,s=24,facecolor='white',edgecolor=col,lw=1.4,zorder=4)
    a.set_title(['(a) Annual rainfall','(b) Solar radiation','(c) Rainfall seasonality'][j],loc='left',fontsize=9,weight='bold',pad=18)
    a.text(0,1.035,['More downward','More upward','Higher chroma'][j],transform=a.transAxes,fontsize=8.5,color=col,va='bottom')
    a.text(.04,.94,f'β = {b:+.3f}',transform=a.transAxes,va='top',fontsize=8.5)
    a.set(xlim=(-mx,mx));a.set_xticks([-1,0,1] if mx<2 else [-2,0,2]);a.tick_params(labelleft=j==0)
    if j==0:a.set_ylabel('Adjusted trait (SD)')
for a in f.axes:a.set_ylim(-ym,ym)
f.text(.56,.50,'Climate (SD from taxon mean)',ha='center',fontsize=9)
f.legend(handles=[Line2D([],[],marker='o',markerfacecolor='white',markeredgecolor=navy,color='none',label='Binned values'),Line2D([],[],color=navy,label='Model'),Patch(color=navy,alpha=.18,label='Pointwise 95% interval')],loc='upper center',bbox_to_anchor=(.56,.485),ncol=3,fontsize=8.5,frameon=False)
a=f.add_subplot(gs[1,:])
cm=LinearSegmentedColormap.from_list('coef',['#477DAA','#F6F6F2','#A8506C'])
a.imshow(mat,aspect='auto',cmap=cm,vmin=-.24,vmax=.24)
for i,trait in enumerate(traits):
    for j,key in enumerate(axes):
        focal=(key,trait) in focus
        a.text(j,i,f'{mat[i,j]:+.2f}',ha='center',va='center',fontsize=10,weight='bold' if focal else 'normal',color='white' if abs(mat[i,j])>.16 else '#14252B')
        if focal:a.add_patch(Rectangle((j-.48,i-.48),.96,.96,fill=False,edgecolor='#172C34',lw=2))
for xx in np.arange(-.5,5,.999999):a.axvline(xx,color='white',lw=.8,zorder=0)
for yy in [-.5,.5,1.5,2.5]:a.axhline(yy,color='white',lw=.8,zorder=0)
a.set(xticks=range(5),xticklabels=['Annual\nrainfall','Mean\ntemperature','Solar\nradiation','Temperature\nseasonality','Rainfall\nseasonality'],yticks=range(3),yticklabels=['Head angle','Chroma','Outline'])
a.tick_params(length=0,pad=4);a.set_title('(d) All 15 partial associations at 1°',loc='left',fontweight='bold',pad=7)
for sp in a.spines.values():sp.set_visible(False)
f.text(.56,.038,'Standardized β; outlined cells: focal contrasts with pointwise intervals excluding zero',ha='center',fontsize=8.3)
save(f,3)
# Focal Holm values are supplementary retrospective contrasts, not a new prospective test family.
q=r.set_index(['axis','trait']).loc[focus].reset_index()
q['directional_p']=norm.sf(np.abs(q.beta/q.conditional_model_se))
ix=np.argsort(q.directional_p);adj=np.maximum.accumulate(q.directional_p.to_numpy()[ix]*[3,2,1]);q['holm3_directional']=np.nan;q.loc[ix,'holm3_directional']=adj;q['holm3_two_sided']=q.holm3_directional*2
q.to_csv(out/'r2_focal_contrasts.csv',index=False)
def st(p,t):
    runs=list(p.runs)
    if runs and runs[0].bold and ':' in runs[0].text and p.text.startswith(('Aim:','Methods:','Results:','Main conclusions:')):
        k=t.index(':')+1;runs[0].text=t[:k]+' ';t=t[k:].lstrip()
        for rr in runs[1:]:rr._r.getparent().remove(rr._r)
        prop=None
    else:
        prop=deepcopy(runs[0]._r.rPr) if runs and runs[0]._r.rPr is not None else None
        for rr in runs:rr._r.getparent().remove(rr._r)
    for x in re.split(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare)',t):
        if x:
            rr=p.add_run(x)
            if prop is not None:rr._r.insert(0,deepcopy(prop))
            if re.fullmatch(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare)',x):rr.italic=True
doc=Document(prior/'Cirsium_GEB_v32_Main.docx');p=list(doc.paragraphs)
changes={
8:p[8].text.replace('Taxa in similar climates shared slightly more floral variation.','Across a 0.9 increase in climatic affinity, adjusted floral overlap increased by 4.7 percentage points.'),
40:p[40].text+' To express the adjusted association in overlap units, we multiplied the standardized climate coefficient by the ratio of the outcome and predictor standard deviations and evaluated a 0.9 affinity contrast at fixed covariates.',
42:p[42].text.replace('We report pointwise intervals accounting for Matérn spatial covariance and taxonomic dependence and the original Holm assessment across 30 tests.','We report pointwise intervals accounting for Matérn spatial covariance and taxonomic dependence. The original Holm assessment across 30 tests is retained in Appendix S4, alongside a retrospective three-contrast Holm sensitivity analysis focused on ecological predictions.'),
52:'Across the 29,161 taxon pairs, floral densities shared an average of 38.3% of their probability mass and, on average, 73.7% of the smaller 95% floral region was contained in the larger. Despite the predominance of within-taxon variation, floral overlap increased by 4.7 percentage points (95% deletion interval 2.5–6.8) over a modelled climatic affinity contrast from 0 to 0.9 after accounting for geographic distance, sampling and taxonomic section (Fig. 2a, Table S4.1). This difference is equivalent in magnitude to 12% of mean observed overlap. The direction persisted without outline and across three geographic deletions. Restricting the analysis to 13,635 pairs of taxa with geographically separated native samples in North America and the Old World retained a positive association (β = 0.033, deletion interval 0.009–0.056; Appendix S4).',
54:'Head orientation tracked two contrasting climatic axes within taxa: heads faced further down with greater rainfall and further up with greater radiation (Fig. 3a,b). Both effects were estimated while holding the other annual climate variables constant. At 1°, the standardized coefficients were +0.117 and −0.190, respectively; equivalent to about 0.57° farther down per additional 100 mm of annual rainfall and 5.79° farther up per one standard deviation of radiation; both retained their directions at 5°, although the radiation interval included zero and geographic block checks weakened the rainfall association.',
55:'Corolla chroma increased with rainfall seasonality (β = +0.206 at 1°, equivalent to +2.02 C* units per climate SD; Fig. 3c), the most consistent focal association across resolutions and geographic block checks. At 1°, all three focal coefficients, and none of the other twelve trait–climate combinations, had pointwise 95% intervals excluding zero (Fig. 3d). Thus the regional associations were specific to distinct climatic axes rather than a generalized shift in all floral traits. Taxon-specific slopes varied in sign; Appendix S4 reports their distribution and the three-contrast sensitivity analysis.',
58:p[58].text+' At matched sample depth, overlap between native and introduced records was slightly lower than between random native subsets, but fell within the range of native geographical holdout overlaps (Appendix S2).',
64:p[64].text.replace('The association persisted after accounting for taxonomic section.','The association persisted after accounting for taxonomic section and when restricted to North America–Old World pairs, reducing the likelihood that resemblance reflects geographic proximity alone.'),
68:p[68].text.replace('The opposing rainfall and radiation gradients suggest a balance between protection and display.','The same trait shifted in opposite directions along rainfall and radiation gradients even when both were included in the model, consistent with contrasting demands of protection and display. Within-taxon centring separates these regional gradients from differences in species composition.'),
134:p[134].text.replace('not the descriptive binned line.','not the descriptive binned line. The adjusted contrast converts the coefficient and interval to overlap percentage points (pp) over affinity 0–0.9, at fixed covariates.'),
137:p[137].text.replace('Open points','(a–c) Open points').replace('Estimates at 5° are in Table S4.2.','(d) All 15 standardized partial coefficients at 1°. Outlines identify the three focal contrasts; these alone have pointwise 95% intervals excluding zero. Estimates and intervals at both resolutions, including the original multiplicity assessment, are in Table S4.2 and Appendix S4.')
}
for i,t in changes.items():st(p[i],t)
for n,i in [(2,133),(3,136)]:
    p[i].clear();p[i].alignment=WD_ALIGN_PARAGRAPH.LEFT;p[i].paragraph_format.left_indent=Mm(0);p[i].add_run().add_picture(str(out/f'Fig{n}.png'),width=Mm(doc.sections[0].page_width.mm-doc.sections[0].left_margin.mm-doc.sections[0].right_margin.mm))
for rid,rel in list(doc.part.rels.items()):
    if rel.reltype.endswith('/image') and not doc.part.element.xpath(f'.//*[@r:embed="{rid}"]'):doc.part.drop_rel(rid)
s=Document(prior/'Cirsium_GEB_v32_Supporting.docx')
pp=list(s.paragraphs)
anchor1=next(p for p in pp if p.text.startswith('Table S4.1'))
anchor1.insert_paragraph_before('Cross-continental comparison. We restricted the locked R1 dyadic model to taxa whose native observations all fell in North America (15–90°N, 170–50°W) or the Old World (15–90°N, 15°W–170°E). This post hoc geographical restriction retained 101 and 135 taxa, respectively (13,635 between-region pairs; affinity 0–0.812). The same sampling, distance, section and repeated-taxon covariance model was fit using the incidence matrix of the bipartite pair graph; the same-known-section fixed term was constant and dropped. The standardized density-overlap coefficient was 0.03285 (95% deletion interval 0.00939–0.05631; covariance refitted for all 150 blocks). This restricts geographical proximity, but does not substitute for a complete phylogenetic tree.',style='Normal')
anchor2=next(p for p in pp if p.text.startswith('Secondary analysis: conditional climate breadth'))
anchor2.insert_paragraph_before('Native overlap reference. We compared 24 random equal-depth native–native splits with matched-depth native–introduced samples using the same floral KDE. Native–native overlaps were 0.980–0.985 and 0.976–0.983 for C. arvense and C. vulgare; native–introduced overlaps were 0.948–0.958 and 0.928–0.939, respectively. Comparing geographical 20° native holdouts with their remaining native records yielded ranges 0.679–0.964 (18 blocks) and 0.821–0.952 (11 blocks), respectively. Unequal holdout sample sizes contribute to this variation, so these are descriptive benchmarks rather than null tests.',style='Normal')
anchor=next(p for p in pp if p.text.startswith('Table S4.2'))
anchor.insert_paragraph_before('Taxon-specific directions and natural scales. We reconstructed the same 24 draws and each eligible taxon’s weighted within-draw cross-products, then solved the five-predictor regression separately for each taxon when the accumulated design had full rank. Of 63 eligible taxa, 56 had estimable local slopes. Positive rainfall–angle, negative radiation–angle and positive rainfall-seasonality–chroma slopes occurred in 27, 29 and 34 of 56 taxa, respectively. Thus the pooled associations do not imply universal taxon responses. Equal-taxon cell standard deviations were 625.0 mm for annual rainfall, 30.45° for image-referenced angle and 9.82 for chroma; multiplying the standardized coefficients by the trait-to-climate SD ratio gives +0.570° per 100 mm annual rainfall (pointwise interval 0.023–1.118°), −5.787° per radiation SD (−10.447 to −1.128°), and +2.022 C* per rainfall-seasonality SD (0.882–3.162). Radiation and seasonality are expressed per climate SD to avoid ambiguity in the archived raster unit metadata.',style='Normal')
anchor.insert_paragraph_before('Focal climatic contrasts. The three associations are motivated by ecological mechanisms, but the family of three was selected retrospectively from the broader analysis, not registered before inspecting the results. At 1°, conditional normal one-sided Holm-adjusted P values for rainfall–angle, radiation–angle and rainfall seasonality–chroma are 0.0206, 0.0149 and 0.000761, respectively (two-sided: 0.0412, 0.0298 and 0.00152). These are a focused sensitivity analysis, not replacements for the original 30-test Holm assessment, under which no association passed correction.',style='Normal')
doc.save(out/'Cirsium_GEB_v33_Main.docx');s.save(out/'Cirsium_GEB_v33_Supporting.docx')
