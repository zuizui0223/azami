from pathlib import Path
import fitz
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
h=Path(__file__).resolve().parent
source=h/'Fig3_source.pdf'
if not source.exists():source=h.parent/'GEB_v38'/'Fig3.pdf'
d=pd.read_csv(h/'r2_intervals.csv').query('degrees == 1')
assert len(d)==15 and d.converged.all()
axes=['annual_rain','mean_temperature','radiation','temperature_seasonality','precipitation_seasonality']
labels=['Annual rainfall','Mean temperature','Solar radiation','Temperature seasonality','Rainfall seasonality']
traits=['angle','chroma','outline'];titles=['Head angle','Chroma','Outline ratio']
focal={('angle','annual_rain'),('angle','radiation'),('chroma','precipitation_seasonality')}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42})
f,axs=plt.subplots(1,3,figsize=(476.22046/72,197/72),sharey=True)
f.subplots_adjust(left=.265,right=.985,top=.76,bottom=.19,wspace=.18)
f.text(.055,.95,'(d) Partial effects of climate on each floral trait',fontsize=10,weight='bold')
for i,(a,trait,title) in enumerate(zip(axs,traits,titles)):
    t=d[d.trait==trait].set_index('axis').loc[axes]
    a.axvline(0,color='#9EA7AB',lw=.9,ls='--',zorder=0)
    a.set_title(title,fontsize=9,weight='bold',pad=7)
    for j,(axis,r) in enumerate(t.iterrows()):
        focus=(trait,axis) in focal
        color=('#78568B' if trait=='chroma' else '#284957') if focus else '#819096'
        a.errorbar(r.beta,j,xerr=[[r.beta-r.conditional_model_lo],[r.conditional_model_hi-r.beta]],fmt='o',color=color,markersize=4.2 if focus else 3.2,mfc=color if focus else 'white',mew=1.2 if focus else .9,elinewidth=1.6 if focus else .9,capsize=2,zorder=3)
    a.set(ylim=(4.6,-.6),xlim=(-.40,.40),xticks=[-.4,-.2,0,.2,.4],yticks=np.arange(5))
    a.set_xticklabels(['−0.4','−0.2','0','0.2','0.4'],fontsize=7.5)
    a.tick_params(axis='y',length=0,labelleft=i==0,pad=4)
    for side in ['top','right','left']:a.spines[side].set_visible(False)
    a.spines['bottom'].set_color('#A9B1B4')
axs[0].set_yticklabels(labels,fontsize=8)
f.text(.625,.055,'Standardized coefficient (β) and pointwise 95% interval',ha='center',fontsize=8.4)
f.savefig(h/'forest.pdf',facecolor='white');plt.close(f)
with fitz.open(source) as s,fitz.open(h/'forest.pdf') as forest:
    w=s[0].rect.width; top=221
    doc=fitz.open();p=doc.new_page(width=w,height=top+197)
    p.show_pdf_page(fitz.Rect(0,0,w,top),s,0,clip=fitz.Rect(0,0,w,top))
    p.show_pdf_page(fitz.Rect(0,top,w,top+197),forest,0)
    doc.save(h/'Fig3.pdf',garbage=4,deflate=True)
    p.get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(h/'Fig3.png')
    p.get_pixmap(matrix=fitz.Matrix(2,2),alpha=False).save(h/'Fig3_preview.png')
