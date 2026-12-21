"""Display-only replay of the adopted R1 common-scale distributions.
No private records, coordinates, internal taxon keys or pair matrix are exported.
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from analysis.v5 import part1_v18_r1_distribution_overlap as R
from analysis.v5 import part1_common_scale_bridge as B

COLORS = ['#167D82','#B96B40']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'pdf.fonttype':42})

def save(fig,out,name):
    fig.savefig(out/(name+'.png'),dpi=250,facecolor='white',bbox_inches='tight')
    fig.savefig(out/(name+'.pdf'),facecolor='white',bbox_inches='tight')
    plt.close(fig)

def hdr2(obj, dims):
    # Exact marginalized lattice density from the original 3D KDE, not a new fit.
    omit=next(k for k in range(3) if k not in dims)
    p=obj['p'].sum(axis=omit,dtype=np.float64)
    x=np.arange(obj['lo'][dims[0]],obj['hi'][dims[0]])*.25
    y=np.arange(obj['lo'][dims[1]],obj['hi'][dims[1]])*.25
    v=np.sort(p.ravel())[::-1]
    levels=[v[min(np.searchsorted(np.cumsum(v),q*p.sum()),len(v)-1)] for q in (.95,.5)]
    return x,y,p,levels

def examples(C,n,taxa):
    # Outcome-blind. Only climate, observation counts and geographic support are used.
    eligible=np.flatnonzero(n>=40)
    i,j=np.triu_indices(len(eligible),1)
    v=C[eligible[i],eligible[j]]
    qlo,qhi=np.quantile(v,[.2,.8]);lo_center=np.median(v[v<=qlo]);hi_center=np.median(v[v>=qhi])
    clat=[]
    for t in taxa:
        lat,lon=np.deg2rad(t['geo']).T
        clat.append(np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]).mean(axis=0))
    xyz=np.array(clat)
    dist=np.sqrt(np.clip(2-2*xyz@xyz.T,0,None))
    candidates=[]
    for a in eligible:
        L=eligible[(eligible!=a)&(C[a,eligible]<=qlo)]
        H=eligible[(eligible!=a)&(C[a,eligible]>=qhi)]
        for l in L:
            for h in H:
                if l==h:continue
                # Closest to each climate-bin median; match partner counts and geography.
                score=abs(C[a,l]-lo_center)+abs(C[a,h]-hi_center)+.12*abs(np.log(n[l]/n[h]))+.15*abs(dist[a,l]-dist[a,h])
                candidates.append((float(score),int(a),int(l),int(h)))
    used=set(); chosen=[]
    for score,a,l,h in sorted(candidates):
        if {a,l,h}&used:continue
        chosen.append((a,l,h));used.update((a,l,h))
        if len(chosen)==3:break
    if not chosen: raise ValueError('NO_ELIGIBLE_CLIMATE_CONTRAST')
    return chosen,dict(lower20=float(qlo),upper20=float(qhi),low_median=float(lo_center),high_median=float(hi_center))

def main():
    p=argparse.ArgumentParser()
    for k in ('source','receipt','out'):p.add_argument('--'+k,type=Path,required=True)
    args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    d,prov=B.load_source(args.source,args.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mean,sd=B.prepare(d,'photo_equal')
    z=[(t['z']-mean)/sd for t in taxa];n=np.array([len(v) for v in z])
    keys=list(d.groupby('accepted_key',sort=True).groups)
    raw=pd.read_csv(args.source,usecols=['accepted_key','taxon_name'],low_memory=False)
    names=raw.dropna(subset=['taxon_name']).groupby('accepted_key').taxon_name.agg(lambda x:sorted(x.value_counts().loc[lambda y:y==y.max()].index)[0]).to_dict()
    labels=[str(names.get(k,'Cirsium taxon')) for k in keys]
    clim=[v[:,:5] for v in z]
    g1=R.climate_gram(clim,R.SEEDS[0]);g2=R.climate_gram(clim,R.SEEDS[1])
    C,_,_=R.normalized((g1+g2)/2)
    C1,_,_=R.normalized(g1);C2,_,_=R.normalized(g2)
    ii,jj=np.triu_indices(242,1)
    qa=R.validate_climate(clim,C)
    bank=float(np.mean(abs(C1[ii,jj]-C2[ii,jj])))
    assert qa['rmse']<=.03 and bank<=.03
    chosen,quantiles=examples(C,n,taxa)
    print('PASS source and outcome-blind example selection',flush=True)
    A=[R.hdr(v[:,5:],.25) for v in z]
    Y=np.array([R.trait_pair(A[i],A[j])[1] for i,j in zip(ii,jj)])
    X=C[ii,jj]
    assert len(Y)==29161 and np.isfinite(Y).all()
    # Replay the historical descriptive estimates before producing any plots.
    np.testing.assert_allclose(Y.mean(),.3829954574,atol=2e-6)
    np.testing.assert_allclose(R.corr(X,Y),.1432583419,atol=2e-6)
    # All pairs shown as a density map; the line is descriptive, not a new independent-pair fit.
    fig,ax=plt.subplots(figsize=(6.5,4.2),layout='constrained')
    im=ax.hexbin(X,Y,gridsize=38,extent=(0,1,0,1),mincnt=1,bins='log',cmap='Greys')
    edge=np.linspace(0,1,11);bin_id=np.clip(np.digitize(X,edge)-1,0,9)
    rows=[]
    for k in range(10):
        s=bin_id==k
        if not s.any():continue
        rows.append(dict(n=int(s.sum()),climate=float(X[s].mean()),overlap=float(Y[s].mean()),q25=float(np.quantile(Y[s],.25)),q75=float(np.quantile(Y[s],.75))))
    f=pd.DataFrame(rows)
    ax.plot(f.climate,f.overlap,marker='o',color=COLORS[0],lw=2.4,label='Mean overlap by climate-affinity bin')
    ax.set(xlim=(0,1),ylim=(0,1),xlabel='Climatic similarity (5D density affinity)',ylabel='Floral similarity (3D density overlap)',title='Climatic and floral resemblance across 29,161 taxon pairs')
    ax.legend(frameon=False,loc='upper left',fontsize=8)
    fig.colorbar(im,ax=ax,label='Number of pairs (log scale)')
    save(fig,out,'r1_all_pairs')
    # Example grid: exact 2D marginal density contours on angle and chroma.
    # The annotated overlap is full 3D; projected contours are illustrative.
    fig,axs=plt.subplots(len(chosen),2,figsize=(8.3,3.0*len(chosen)),squeeze=False,layout='constrained')
    unique=sorted(set(i for t in chosen for i in t))
    marg={i:hdr2(A[i],(0,1)) for i in unique}
    xlim=[min(marg[i][0][0] for i in unique),max(marg[i][0][-1] for i in unique)]
    ylim=[min(marg[i][1][0] for i in unique),max(marg[i][1][-1] for i in unique)]
    results=[]
    for row,(a,l,h) in enumerate(chosen):
        for col,b in enumerate((l,h)):
            ax=axs[row,col]
            for i,color in zip((a,b),COLORS):
                x,y,p,lev=marg[i]
                lev=np.unique(lev)
                ax.contour(x,y,p.T,levels=lev,colors=[color],linewidths=[1.2,2.0][:len(lev)])
            ov=R.trait_pair(A[a],A[b])[1]
            ax.set(xlim=xlim,ylim=ylim,aspect='equal',xlabel='Image-referenced angle (standardized)' if row==len(chosen)-1 else '',ylabel='Chroma (standardized)' if col==0 else '')
            ax.set_title(('Less similar climates' if col==0 else 'More similar climates')+f'\nClimate affinity {C[a,b]:.2f} · 3D floral overlap {ov:.2f}',fontsize=10)
            handles=[Line2D([],[],color=c,label=f'{labels[i]} (n={n[i]:,})') for i,c in zip((a,b),COLORS)]
            ax.legend(handles=handles,loc='upper right',fontsize=7,frameon=False)
            results.append(dict(group=row+1,climate_class=['lower','upper'][col],affinity=float(C[a,b]),floral_overlap=float(ov),n_anchor=int(n[a]),n_partner=int(n[b])))
    fig.suptitle('Floral density contours for climate-contrast examples\n50% and 95% marginal regions; same focal taxon within each row',fontsize=12,fontweight='bold')
    save(fig,out,'r1_climate_contrast_examples')
    f.to_csv(out/'all_pair_bins.csv',index=False)
    pd.DataFrame(results).to_csv(out/'example_overlap_summary.csv',index=False)
    summary=dict(observations=len(d),taxa=len(A),pairs=len(Y),raw_correlation=R.corr(X,Y),
        mean_overlap=float(Y.mean()),supported_taxa=int((n>=40).sum()),climate_quantiles=quantiles,
        more_similar_climate_higher_overlap=sum(results[i+1]['floral_overlap']>results[i]['floral_overlap'] for i in range(0,len(results),2)),
        comparisons=len(chosen),selection='Climate affinity, n and broad geographic support only; disjoint three-taxon examples, no phenotypes used to select.',
        visualization='50 and 95% HDR contours of marginalized angle–chroma KDE; annotation is original full three-trait overlap. Raw pair summary is descriptive; adjusted R1 unchanged.',
        source_sha256=prov['decoded_sha256'],no_individual_records_or_internal_keys=True)
    (out/'report.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('R1_VISUALIZATION_RESULT',json.dumps(summary),flush=True)
    print('EXAMPLE_SUMMARY\n'+pd.DataFrame(results).to_csv(index=False),flush=True)
if __name__=='__main__':main()
