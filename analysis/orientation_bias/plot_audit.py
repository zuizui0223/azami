"""Plot actual fixed-roster selection counts by target taxon, not estimates of
global population coverage. Includes zero-photo target."""
from pathlib import Path
import json,numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
d=json.loads((D/'summary.json').read_text());order=[x['taxon'] for x in json.loads((D/'roster_receipt.json').read_text())]
v=d['target_taxon'];ms=['production_reconstructed','new_coherent','tta_gate'];colors=['#858c96','#007a78','#c47824'];labs=['Reconstructed legacy gate','Organ + view/coherence','Rotation consensus + gate']
y=np.arange(len(order));fig,ax=plt.subplots(1,3,figsize=(13.7,7.4),gridspec_kw={'width_ratios':[1,1.2,1]},sharey=True)
fig.subplots_adjust(left=.20,right=.98,top=.83,bottom=.14,wspace=.16)
fig.suptitle('Independent species-stratified orientation audit',x=.20,ha='left',fontsize=17,fontweight='bold')
fig.text(.20,.91,'117 fresh photographs across 12 sampled target taxa; 13 predefined targets',fontsize=10,color='#444')
fig.text(.20,.88,'Reference = visible projected base-to-crown axis; manually localized crops; no physical gravity correction.',fontsize=9,color='#444')
for i,k in enumerate(order):
    z=v.get(k,{'n_sampled':0,'n_localized':0,'n_reference':0,'n_nonreference':0,'methods':{m:{'n':0,'nonreference_admitted':0} for m in ms}})
    ax[0].barh(i,z['n_sampled'],color='#e0e3e6',height=.65)
    ax[0].barh(i,z['n_localized'],color='#a9c1c4',height=.65)
    ax[0].barh(i,z['n_reference'],color='#426b73',height=.65)
    ax[0].text(10.15,i,f'{z["n_reference"]}/{z["n_sampled"]}',va='center',fontsize=8,color='#444')
    for j,(m,c) in enumerate(zip(ms,colors)):
        off=(j-1)*.22
        ax[1].barh(i+off,z['methods'][m]['n'],height=.19,color=c)
        ax[2].barh(i+off,z['methods'][m]['nonreference_admitted'],height=.19,color=c)
    if z['n_reference']==0:ax[1].text(.15,i,'No reference',va='center',fontsize=8,color='#777')
    ax[1].vlines(z['n_reference'],i-.32,i+.32,color='#313941',lw=1.15)
    ax[2].vlines(z['n_nonreference'],i-.32,i+.32,color='#313941',lw=1.15)
ax[0].set_yticks(y,[k.replace('Cirsium ','C. ') for k in order]);ax[0].invert_yaxis()
ax[0].set_title('Sampled / localized / referenceable',fontsize=10,loc='left',pad=10)
ax[1].set_title('Referenceable photos retained',fontsize=10,loc='left',pad=10)
ax[2].set_title('Unreferenceable photos admitted',fontsize=10,loc='left',pad=10)
for a,lim in zip(ax,[(0,11.5),(0,10),(0,7.5)]):
    a.set_xlim(*lim);a.grid(axis='x',alpha=.20);a.set_axisbelow(True);a.spines[['top','right','left']].set_visible(False);a.tick_params(axis='y',length=0)
from matplotlib.patches import Patch
fig.legend([Patch(color=c) for c in ['#e0e3e6','#a9c1c4','#426b73']+colors],['Sampled','Localized','Referenceable']+labs,loc='lower center',bbox_to_anchor=(.55,.025),ncol=3,frameon=False,fontsize=9)
fig.text(.20,.095,'Black tick = available referenceable (middle) or unreferenceable (right) count. Small-stratum denominators limit inference.',fontsize=9,color='#555')
fig.savefig(D/'species_bias.png',dpi=170,bbox_inches='tight')
