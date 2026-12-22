"""Reorganize GEB v30 into four principal results with matching figures."""
from pathlib import Path
import importlib.util, shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from docx import Document
from docx.shared import Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH
root=Path(__file__).resolve().parent
prior=root.parent/('v30' if (root.parent/'v30').exists() else 'GEB_v30')
out=root/'output';out.mkdir(exist_ok=True)
prout=prior/'output' if (prior/'output'/'Cirsium_GEB_v30_Main.docx').exists() else prior
spec=importlib.util.spec_from_file_location('v30',prior/'build_v30.py');v30=importlib.util.module_from_spec(spec);spec.loader.exec_module(v30)
native,introduced,navy=v30.native,v30.introduced,v30.navy
def save(f,n):
    f.savefig(out/f'Fig{n}.pdf',facecolor='white')
    f.savefig(out/f'Fig{n}.png',facecolor='white',dpi=300)
    plt.close(f)
def figures():
    for i in [1,2,3]:
        for ext in ['pdf','png']:shutil.copyfile(prout/f'Fig{i}.{ext}',out/f'Fig{i}.{ext}')
    ds=v30.grid_data()
    bounds={kind:v30.common_bounds([v30.hdr_bounds([d[kind+'_native'],d[kind+'_introduced']],d[kind+'_x'],d[kind+'_y']) for d in ds]) for kind in ['floral','climate']}
    fig,axs=plt.subplots(3,2,figsize=(168/25.4,7.25))
    fig.subplots_adjust(left=.13,right=.97,bottom=.16,top=.84,wspace=.18,hspace=.80)
    for j,sp in enumerate(['$C. arvense$','$C. vulgare$']):
        fig.text([.32,.78][j],.925,sp,ha='center',fontsize=11)
    fig.legend(handles=[Patch(facecolor=native,edgecolor=native,alpha=.5,label='Native range'),Patch(facecolor=introduced,edgecolor=introduced,alpha=.5,label='Introduced range')],loc='upper center',ncol=2,frameon=False,fontsize=9)
    diffs=[(d['floral_introduced']-d['floral_native'])/((d['floral_x'][1]-d['floral_x'][0])*(d['floral_y'][1]-d['floral_y'][0])) for d in ds]
    vmax=max(np.abs(z).max() for z in diffs)
    cm=LinearSegmentedColormap.from_list('difference',[native,'#F8F8F8',introduced])
    for i,kind in enumerate(['floral','climate','floral']):
        for j,d in enumerate(ds):
            a=axs[i,j];x,y=d[kind+'_x'],d[kind+'_y']
            br=bounds[kind]
            if i<2:
                for rr,col in [('native',native),('introduced',introduced)]:
                    z=d[kind+'_'+rr];lo,hi=v30.cut(z,.95),v30.cut(z,.5)
                    a.contourf(x,y,z.T,levels=[lo,z.max()+1e-10],colors=[col],alpha=.13)
                    a.contourf(x,y,z.T,levels=[hi,z.max()+1e-10],colors=[col],alpha=.25)
                    a.contour(x,y,z.T,levels=[lo,hi],colors=col,linewidths=[1,1.7])
                a.set_title(f'({chr(97+2*i+j)}) Full overlap: {([95.5,93.8] if i==0 else [8.4,10.9])[j]:.1f}%',loc='left',fontsize=9,weight='bold')
            else:
                pc=a.pcolormesh(x,y,diffs[j].T,shading='auto',cmap=cm,norm=TwoSlopeNorm(vcenter=0,vmin=-vmax,vmax=vmax))
                p,q=d['floral_native'],d['floral_introduced'];shared=(p>=v30.cut(p,.95))&(q>=v30.cut(q,.95))
                a.contour(x,y,shared.T.astype(float),levels=[.5],colors=navy,linewidths=1.1,linestyles='--')
                a.set_title(f'({chr(97+2*i+j)}) {[83.8,89.2][j]:.1f}% of change in shared forms',loc='left',fontsize=9,weight='bold')
            a.set(xlim=br[:2],ylim=br[2:],xlabel='Climate axis 1' if i==1 else 'Head angle (SD)')
            if j==0:a.set_ylabel('Climate axis 2' if i==1 else 'Chroma (SD)')
            else:a.tick_params(labelleft=False)
        fig.text(.13,axs[i,0].get_position().y1+.042,['Flower-head traits','Climate','Change in floral frequencies'][i],fontsize=10,weight='bold')
    cb=fig.colorbar(pc,cax=fig.add_axes([.25,.08,.63,.019]),orientation='horizontal');cb.ax.tick_params(labelsize=8.5)
    fig.text(.25,.037,'More common in native',ha='left',fontsize=8.5,color=native)
    fig.text(.88,.037,'More common in introduced',ha='right',fontsize=8.5,color=introduced)
    fig.text(.565,.009,'Dashed: shared floral region',ha='center',fontsize=8.5,color=navy)
    save(fig,4)
    fig,a=plt.subplots(figsize=(168/25.4,2.5));fig.subplots_adjust(left=.17,right=.97,top=.84,bottom=.30)
    a.axvline(0,color='#9CA3A4',lw=1,ls='--')
    for j,(v,ran) in enumerate([([-14.3,-10.5],[-12.4,-9.3]),([.9,8.7],[7.2,9.6])]):
        a.plot(v,[j,j],color=navy,lw=1.8);a.scatter(v[0],j,s=52,fc='white',ec=navy,zorder=4)
        a.errorbar(v[1],j,xerr=[[v[1]-ran[0]],[ran[1]-v[1]]],fmt='o',color=navy,capsize=3,zorder=5)
        for k,z in enumerate(v):a.text(z,j+(.19 if k==0 else -.19),f'{z:+.1f}%',ha='center',va='center',fontsize=9,color=navy)
    a.set(yticks=[0,1],yticklabels=['$C. arvense$','$C. vulgare$'],ylim=(1.5,-.5),xlim=(-19,14),xlabel='Change in climatic niche volume (%)')
    a.set_title('Whole species versus matched flower forms',loc='left',fontsize=10,weight='bold')
    fig.legend(handles=[Line2D([],[],marker='o',mfc='white',mec=navy,color='none',label='Whole species'),Line2D([],[],marker='o',color=navy,ls='none',label='Matched flower forms')],loc='lower center',ncol=2,frameon=False,fontsize=9)
    save(fig,5)
def settext(p,t):
    # Keep the existing paragraph properties and leading character style.
    if p.runs:
        # preserve bold structured abstract heading
        if p.text.startswith('Time period:') and p.runs[0].text.strip()=='Time period:':
            p.runs[0].text='Time period:';p.runs[1].text=t[len('Time period:'):];[setattr(r,'text','') for r in p.runs[2:]]
        else:
            import re
            from copy import deepcopy
            r0=p.runs[0]; prop=deepcopy(r0._r.rPr) if r0._r.rPr is not None else None
            for r in list(p.runs):r._r.getparent().remove(r._r)
            for part in re.split(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare)',t):
                if not part:continue
                r=p.add_run(part)
                if prop is not None:r._r.insert(0,deepcopy(prop))
                if re.fullmatch(r'(C\. arvense|C\. vulgare|Cirsium arvense|Cirsium vulgare)',part):r.italic=True
    else:p.add_run(t)
def delete(p):
    p._element.getparent().remove(p._element)
def move_before(p,target):target._p.addprevious(p._p)
def docs():
    d=Document(prout/'Cirsium_GEB_v30_Main.docx');p=list(d.paragraphs)
    si=Document(prout/'Cirsium_GEB_v30_Supporting.docx');q=list(si.paragraphs)
    # Move complete secondary results to SI, retaining numerical evidence.
    anchor=q[61]
    anchor.insert_paragraph_before('Local distribution comparisons and taxonomic variance partition',style='Heading 2')
    for i in (41,62,65):
        anchor.insert_paragraph_before(p[i].text,style='Normal')
    anchor3=q[58]
    anchor3.insert_paragraph_before(p[76].text,style='Normal')
    # Remove separate method/results labels and geographic test from main.
    for i in (41,56,58,62,63,65,76,77,86,108,109):delete(p[i])
    move_before(p[57],p[50])
    move_before(p[64],p[61])
    move_before(p[78],p[73])
    repl={
      5:'Time period: Reported observation years 1899–2026; climatic normals 1981–2010.',
      20:p[20].text.replace('Even when floral distributions overlap, similar heads may occupy different climatic breadths (R4a) or change in frequency (R4b).','We also test whether changes in floral frequency occur within shared floral space (R3), and whether similar heads occupy different climatic breadths (R4).'),
      22:p[22].text.replace('R4a asks how much climate space similar flowers occupy, and R4b locates frequency shifts in floral trait space.','R3 also locates shifts in floral frequencies within the shared trait space. R4 asks how much climate space similar flowers occupy.'),
      46:p[46].text.replace('(R4a)','(R4)'),
      50:'R4   How much climate space do similar flowers occupy?',
      60:'R1   Floral variation within taxa and climatic resemblance among taxa',
      69:p[69].text.replace('We then examined climatic breadth at matched floral combinations and changes in the frequencies of those combinations.','We then examined changes in the frequencies of shared floral combinations and the climatic breadth of matched forms.'),
      70:'R3   Floral diversity persisted across contrasting climates',
      78:p[78].text.replace('Fig. 5b,c','Fig. 4e,f'),
      73:'R4   Climatic breadth of similar flowers changed in opposite directions',
      74:'After matching the climates available across the full ranges, similar flowers occupied 8.7% more climate space in introduced C. vulgare, even though species-wide climate volume increased by only 0.9% (Fig. 5, Table 1). The increase was similar for combinations that became more frequent (1.086) and less frequent (1.088). In C. arvense, species-wide climate volume declined by 14.3%, whereas climate volume at matched floral combinations declined by 10.5%.',
      75:'With a 200 km background, the corresponding ratios for C. vulgare were 0.986 for the whole species and 1.072 for matched flowers. Both C. arvense measures also declined under this adjustment (Table 1, Appendix S2).',
      84:p[84].text.replace('the small among-section component','the small among-section component (Appendix S4)'),
      157:'The derived analytical data and code will be made available in a persistent repository. An anonymized reviewer-access link and archive DOI will be provided before submission.',
      171:'Figure 4. Floral distributions persist across contrasting climates in the native and introduced ranges of Cirsium arvense and C. vulgare. (a,b) Marginal density regions of head angle and chroma (outline integrated out). (c,d) Marginal density in the first two native climatic principal components. Inner and outer contours enclose 50% and 95% of marginal density; overlap percentages refer to the full distributions of three traits and five climate variables, respectively. (e,f) Introduced minus native marginal floral probability density, with the intersection of the two marginal 95% regions shown by dashed lines. Percentages show the share of absolute density change in the shared region defined by all three traits. Each species uses its own native standardization and climate axes.',
      174:'Figure 5. Climatic breadth of Cirsium arvense and C. vulgare after matching full-range climatic availability. Percentage change in the 95% climate volume defined by five annual variables (100 × [introduced/native ratio − 1]) for the whole species (open) and matched floral combinations (filled). Bars show numerical ranges across three integration batches for matched forms, not sampling uncertainty.'
    }
    for i,t in repl.items():settext(p[i],t)
    # One concise pointer to secondary native-scale and geographic checks.
    settext(p[61],p[61].text+' Additional local distribution and taxonomic partition results are in Appendix S4.')
    settext(p[107],p[107].text+' Geographic prediction tests are reported in Appendix S3.')
    for n,k in [(4,170),(5,173)]:
        par=p[k];par.clear();par.alignment=WD_ALIGN_PARAGRAPH.LEFT;par.paragraph_format.left_indent=Mm(0)
        par.add_run().add_picture(str(out/f'Fig{n}.png'),width=Mm(d.sections[0].page_width.mm-d.sections[0].left_margin.mm-d.sections[0].right_margin.mm))
    # Avoid an almost empty availability-statement page.
    p[158].paragraph_format.page_break_before=False
    # Update supplementary heading labels without changing the table or result values.
    for para in si.paragraphs:
        if para.text.startswith('R4a   '):settext(para,para.text.replace('R4a   ','R4   ',1))
        elif para.text.startswith('R4b   '):settext(para,para.text.replace('R4b   ','R3   ',1))
    for rid,rel in list(d.part.rels.items()):
        if rel.reltype.endswith('/image') and not d.part.element.xpath(f'.//*[@r:embed="{rid}"]'):d.part.drop_rel(rid)
    d.save(out/'Cirsium_GEB_v31_Main.docx');si.save(out/'Cirsium_GEB_v31_Supporting.docx')
if __name__=='__main__':figures();docs()
