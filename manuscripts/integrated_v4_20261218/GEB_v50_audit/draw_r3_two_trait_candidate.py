from pathlib import Path
import csv,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
D=Path(__file__).resolve().parent
P=D.parent/'v49'
if not P.exists():P=D.parent/'GEB_v49'
ds=[dict(np.load(P/f'marginal_grids_{i}.npz')) for i in range(2)]
colors=['#197D80','#C56B35'];sp=[r'$C.\ arvense$',r'$C.\ vulgare$']
def cutoff(z,q):
 s=np.sort(z.ravel())[::-1];return s[np.searchsorted(s.cumsum(),q*z.sum())]
def bounds(kind):
 rr=[]
 for d in ds:
  y=d[kind+'_y'];x=d[kind+'_x'];p,q=d[kind+'_native'],d[kind+'_introduced'];i,j=np.where((p>=cutoff(p,.95))|(q>=cutoff(q,.95)));rr.append([x[i].min(),x[i].max(),y[j].min(),y[j].max()])
 rr=np.array(rr);lo,hi=rr[:,0].min(),rr[:,1].max();a,b=rr[:,2].min(),rr[:,3].max()
 return [lo-.08*(hi-lo),hi+.08*(hi-lo),a-.10*(b-a),b+.10*(b-a)]
fig,axes=plt.subplots(2,2,figsize=(7.1,5.8),sharex='row',sharey='row');fig.subplots_adjust(left=.13,right=.97,bottom=.16,top=.82,hspace=.47,wspace=.22)
fig.legend(handles=[Line2D([],[],color=colors[0],lw=2,label='Native'),Line2D([],[],color=colors[1],lw=2,label='Introduced'),Patch(fc='#746D86',label='Shared probability density')],loc='upper center',ncol=3,frameon=False,fontsize=9.5)
for j in range(2):
 x=(axes[0,j].get_position().x0+axes[0,j].get_position().x1)/2;fig.text(x,.892,sp[j],ha='center',fontsize=12)
records=[]
for i,kind in enumerate(['floral','climate']):
 peak=max(np.minimum(d[kind+'_native'],d[kind+'_introduced']).max() for d in ds)
 for j,d in enumerate(ds):
  ax=axes[i,j];p,q=d[kind+'_native'],d[kind+'_introduced'];x,y=d[kind+'_x'],d[kind+'_y'];np.testing.assert_allclose([p.sum(),q.sum()],[1,1]);shared=np.minimum(p,q)
  for z,col in zip([p,q],colors):
   lo,hi=cutoff(z,.95),cutoff(z,.5);ax.contourf(x,y,z.T,levels=[lo,z.max()+1e-10],colors=[col],alpha=.12)
  lev=peak*np.array([.07,.20,.40,.60,.80,1.001]);ax.contourf(x,y,shared.T,levels=lev,colors=['#EEEAF0','#D7D1DF','#B8AFCA','#9186AA','#6A647B'])
  for z,col in zip([p,q],colors):ax.contour(x,y,z.T,levels=[cutoff(z,.95),cutoff(z,.5)],colors=col,linewidths=[1.05,1.6])
  ax.axis(bounds(kind));ax.spines[['top','right']].set_visible(False);ax.set_xlabel('Head angle (native SD)' if i==0 else 'Native climate PC1')
  if j==0:ax.set_ylabel('Chroma (native SD)' if i==0 else 'Native climate PC2')
  ax.set_title(f'({chr(97+2*i+j)})  '+ ('Floral' if i==0 else 'Climate')+f' overlap: {100*shared.sum():.1f}%',loc='left',fontweight='bold',fontsize=10.5)
  if i==1:ax.text(.02,.97,f'Full 5D climate: {[8.4,10.9][j]:.1f}%',transform=ax.transAxes,va='top',fontsize=8,bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=2))
  records.append(dict(species=['C. arvense','C. vulgare'][j],space=kind,dimension=2,overlap=float(shared.sum())))
fig.text(.54,.027,r'$O=\int\min(p_N(\mathbf{x}),p_I(\mathbf{x}))\,d\mathbf{x}$     ·     Equal-dimensional display',ha='center',fontsize=9.5)
fig.savefig(D/'r3_two_trait_candidate.pdf',bbox_inches='tight');fig.savefig(D/'r3_two_trait_candidate.png',dpi=250,bbox_inches='tight')
with (D/'r3_2d_overlap.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=records[0].keys());w.writeheader();w.writerows(records)
