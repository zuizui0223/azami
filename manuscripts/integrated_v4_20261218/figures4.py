import numpy as np,pandas as pd,matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'text.color':'#16374a'})
d=pd.read_csv('pairwise.csv').query('mode=="primary" and cluster=="5deg"')
assert len(d)==6 and d.p05.max()==.00145
f,a=plt.subplots(figsize=(9,4.5));f.subplots_adjust(left=.31,right=.96,top=.88,bottom=.18)
for w,c in [(.05,'#e3eff1'),(.03,'#bce0dc'),(.02,'#90d2c6')]:a.axvspan(-w,w,color=c)
a.axvline(0,color='#507387');a.axhline(3,color='white',lw=3)
for j,(_,r) in enumerate(d.iterrows()):
 y=[6,5,4,2,1,0][j];c=['#15476c','#ab481b'][j//3]
 a.plot([r.lo,r.hi],[y,y],lw=2.5,color=c);a.scatter(r.delta,y,s=55,color=c,edgecolors='white',zorder=4)
a.set_yticks([6,5,4,2,1,0],[s+'   /   '+p for s in ['C. arvense','C. vulgare'] for p in ['Chroma–angle','Chroma–outline','Angle–outline']])
a.set_xticks([-.05,-.03,-.02,0,.02,.03,.05]);a.tick_params(length=0,pad=7);a.spines[:].set_visible(False)
a.set_xlabel('Difference in Pearson correlation  (introduced − native)',labelpad=9)
a.set_title('Pairwise associations across ranges',fontsize=13,loc='left',pad=12,weight='bold')
f.savefig('corr4.png',dpi=300)
s=pd.read_csv('summary.csv');s=s[(s['mode']=='full')&(s.kind=='climate')]
f,ax=plt.subplots(1,2,figsize=(10,3.45))
f.subplots_adjust(left=.085,right=.985,bottom=.2,top=.76,wspace=.31)
for i,sp in enumerate(['Cirsium arvense','Cirsium vulgare']):
 a=s[s.species==sp].sort_values('degree')
 p=ax[i];p.spines[:].set_visible(False)
 p.axhline(1,color='#7c909b',ls='--');p.grid(axis='y',color='#e3e9ed');p.set_axisbelow(True)
 p.errorbar(np.arange(5),a.ratio,yerr=[a.ratio-a.lo,a.hi-a.ratio],color='#186d69',marker='o',capsize=4,lw=2)
 p.set_xticks(range(5),['Records','0.1°','0.25°','0.5°','1°']);p.set_ylim(.55,2.9)
 p.set_title(sp,style='italic',loc='left',fontsize=14)
 p.set_ylabel('Introduced / native volume')
 for j,x in enumerate(a.ratio):p.text(j,x+.19,f'{x:.2f}',ha='center',size=9)
 p.set_xlim(-.4,4.4)
f.savefig('climate4.png',dpi=300)
