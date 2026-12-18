import matplotlib.pyplot as plt
import csv
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#94a8ad','text.color':'#17364a','ytick.color':'#17364a','xtick.color':'#425b6b'})
sea,red,ink='#00786e','#bc542a','#15374e'
def panel(ax,title,labels,xlim,xlabel,base=0):
 ax.set_title(title,loc='left',weight='bold',pad=14,fontsize=13)
 ax.set_yticks(range(len(labels)),labels)
 ax.tick_params(axis='y',length=0,pad=10)
 ax.set_ylim(len(labels)-.5,-.5)
 ax.set_xlim(xlim)
 ax.set_xlabel(xlabel,labelpad=6)
 ax.grid(axis='x',alpha=.23)
 ax.axvline(base,color='#718695',ls='--',lw=1)
 for i in range(0,len(labels),2):ax.axhspan(i-.48,i+.48,color='#f0f5f6',zorder=-3)
def point(ax,y,est,l,r,c=sea,m='o',label=None):
 ax.errorbar(est,y,xerr=[[est-l],[r-est]],fmt=m,ms=7,lw=2,capsize=3,color=c,label=label)
f,(a,b)=plt.subplots(2,1,figsize=(8.6,7.4),gridspec_kw={'height_ratios':[4,3]})
f.subplots_adjust(left=.34,right=.96,top=.92,bottom=.15,hspace=.72)
panel(a,'A   Shared floral distributions',['Across taxa','Excluding outline','Well-sampled taxa','Regions within taxa'],(-.09,.13),'Standardized association with climatic similarity')
for i,t in enumerate([(.0372,.0197,.0546),(.044,.0228,.0653),(.0341,-.0072,.0754),(.0225,-.0727,.1178)]):point(a,i,*t,ink)
panel(b,'B   Regional variation within taxa',['Angle × rainfall','Angle × radiation','Chroma × rainfall\nseasonality'],(-.4,.42),'Standardized partial association')
for i,t in enumerate([(.117,.005,.229),(.183,.001,.365),(-.19,-.343,-.037),(-.045,-.266,.175),(.206,.09,.322),(.226,.063,.389)]):
 j=i%2
 point(b,i//2+(-.14,.14)[j],*t,[sea,red][j],['o','D'][j],['1° cells','5° cells'][j] if i<2 else None)
b.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.39),frameon=False)
f.savefig('native6.png',dpi=260,bbox_inches='tight',pad_inches=.15)
f,(a,b)=plt.subplots(2,1,figsize=(8.6,7.2),gridspec_kw={'height_ratios':[2,4]})
f.subplots_adjust(left=.32,right=.96,top=.92,bottom=.13,hspace=.80)
panel(a,'A   Climatic breadth in C. vulgare',['Low chroma','High chroma'],(0,11.5),'Introduced / native variance of precipitation seasonality',1)
point(a,0,6.84,3.82,10.61);point(a,1,6.44,3.12,10.29)
panel(b,'B   Prediction from native climates',['C. arvense  ·  NN','C. vulgare  ·  NN','C. arvense  ·  Ridge','C. vulgare  ·  Ridge'],(-6,20),'Timing gain minus chroma gain (percentage points)')
for r in csv.DictReader(open('transfer.csv')):
 if r['metric']=='gap':
  i=2*int(r['model']=='ridge')+int('vulgare' in r['species'])
  point(b,i,*[float(r[k]) for k in ['estimate','low','high']],ink)
f.savefig('breadth6.png',dpi=260,bbox_inches='tight',pad_inches=.15)
