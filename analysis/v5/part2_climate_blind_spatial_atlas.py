"""Climate-free geographic atlas of raw joint floral phenotype distributions.
Only aggregate 5-degree map figures and non-geographic validation summaries.
"""
import argparse,json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_cross_introduced_resemblance as Q
from analysis.v5.part2_signed_reassembly_repeatability import bins,MARG

R,E=B.R,B.E
OUT=B.ROOT/"part2_climate_blind_spatial_atlas"
TRAITS=("angle","chroma","outline")
RADIUS=900.
SEED=20261210
BOOT=399
MIN_TILE_USERS=20
MIN_HALF_USERS=8
MIN_CELLS=3
NAMES=("marginal_brier","joint_brier","mean_mse")

def cellid(lat,lon,size):
    a=np.clip(np.floor((np.asarray(lat)+90)/size),0,180//size-1).astype(int)
    b=np.floor(((np.asarray(lon)+180)%360)/size).astype(int)
    return a*(360//size)+b

def tilecenter(k):
    return np.array([5*(int(k)//72)+2.5-90,5*(int(k)%72)+2.5-180])

def localweights(c,u):
    # Equal cell mass and equal observers within cell.
    a=np.empty(len(c))
    for k in np.unique(c):
        ix=np.flatnonzero(c==k)
        a[ix]=E.weights(u[ix])
    return a/a.sum()

def gate(c,u,minimum=MIN_HALF_USERS):
    return len(set(c))>=MIN_CELLS and len(set(u))>=minimum

def kernel(d):
    rad=R.chord(RADIUS)
    x=np.clip(np.asarray(d)/rad,0,1)
    return (1-x)**4*(1+4*x)

def profile(mat,idx,c,u,kw=None):
    if not len(idx):return None
    w=localweights(c[idx],u[idx])
    if kw is not None:
        w=w*kw
        if not np.isfinite(w).all() or w.sum()<=0:return None
        w=w/w.sum()
    p=w@mat[idx]
    assert np.isfinite(p).all()
    assert np.isclose(p[6:].sum(),1,atol=1e-10)
    return p

def stats(p):
    mean=p[:3];var=np.maximum(0,p[3:6]-mean**2)
    joint=p[6:];marg=joint@MARG
    assert np.isclose(joint.sum(),1) and np.allclose(marg.reshape(3,3).sum(1),1)
    return mean,var,joint,marg

def error(pred,tgt):
    mu,_,joint,marg=stats(pred)
    y,_,j,m=stats(tgt)
    # Expected Brier on individual categories from the target empirical
    # distribution, including irreducible variation; mean loss uses
    # observed second moments. Same target for both models.
    return np.array([np.mean(marg*marg-2*marg*m+m),
                     np.sum(joint*joint-2*joint*j+j),
                     np.mean(mu*mu-2*mu*y+tgt[3:6])])

def sample_fields(sn,si):
    s=Q.scales(sn)
    cut=np.quantile((sn[B.TRAITS].to_numpy(float)-s[0])/s[1],[.2,.8],axis=0)
    f=pd.concat([sn,si],ignore_index=True)
    z=(f[B.TRAITS].to_numpy(float)-s[0])/s[1]
    mat=np.column_stack([z,z*z,bins(z,cut)])
    u=f.user_id.astype(str).to_numpy()
    h=E.obs_fold(u)
    c=cellid(f.latitude,f.longitude,1)
    tile=cellid(f.latitude,f.longitude,5)
    bl=R.block(f)
    state=f.range_state.to_numpy()
    dest=f.tdwg1.astype(str).to_numpy()
    xyz=R.unit(f.latitude,f.longitude)
    native=np.flatnonzero(state=="native")
    nref=profile(mat,native,c,u)
    rows=[];valid=[];coverage=[]
    for rg in ("native","introduced"):
        for d in np.unique(dest[state==rg]):
            ix=np.flatnonzero((state==rg)&(dest==d))
            tree=cKDTree(xyz[ix])
            nmap=0;nhold=0;nholdgeo=0;nused=0;ntile=0
            for k in np.unique(tile[ix]):
                i=ix[tile[ix]==k];ntile+=1
                a=[i[h[i]==j] for j in (0,1)]
                if not gate(c[i],u[i],MIN_TILE_USERS) or not all(gate(c[v],u[v]) for v in a):continue
                assert len(set(bl[i]))==1
                block=int(bl[i[0]])
                pt=tilecenter(k);v=R.unit(np.array([pt[0]]),np.array([pt[1]]))[0]
                neigh=ix[np.array(tree.query_ball_point(v,R.chord(RADIUS)),dtype=int)]
                dist=np.linalg.norm(xyz[neigh]-v,axis=1)
                nn=neigh[dist<R.chord(RADIUS)];dd=dist[dist<R.chord(RADIUS)]
                fields=[];scores=[]
                for fold in (0,1):
                    target=profile(mat,a[fold],c,u)
                    train=ix[h[ix]!=fold]
                    use=(h[nn]!=fold)
                    if not gate(c[nn[use]],u[nn[use]]):break
                    p=profile(mat,nn[use],c,u,kernel(dd[use]))
                    base=profile(mat,train,c,u)
                    if p is None or base is None:break
                    assert not set(u[a[fold]])&set(u[nn[use]])
                    fields.append(p)
                    scores.append(np.stack([error(base,target),error(p,target)]))
                if len(fields)!=2:continue
                nmap+=1;nused+=len(i)
                p=np.mean(fields,axis=0);mu,var,joint,marg=stats(p)
                _,_,nprob,_=stats(nref)
                rows.append(dict(state=rg,lat=pt[0],lon=pt[1],mean=mu,var=var,
                    marginal=marg,joint=joint,trace=float(var.sum()),
                    joint_tv=float(.5*np.abs(joint-nprob).sum()),
                    observer_half_tv=float(.5*np.abs(fields[0][6:]-fields[1][6:]).sum())))
                nhold+=1
                valid.append(dict(state=rg,block=block,mode="observer",loss=np.mean(scores,axis=0)))
                scores=[]
                for fold in (0,1):
                    target=profile(mat,a[fold],c,u)
                    train=ix[(h[ix]!=fold)&(bl[ix]!=block)]
                    use=(h[nn]!=fold)&(bl[nn]!=block)
                    if not gate(c[nn[use]],u[nn[use]]) or not gate(c[train],u[train]):break
                    p=profile(mat,nn[use],c,u,kernel(dd[use]))
                    base=profile(mat,train,c,u)
                    if p is None or base is None:break
                    assert not set(u[a[fold]])&set(u[nn[use]]) and (bl[nn[use]]!=block).all()
                    scores.append(np.stack([error(base,target),error(p,target)]))
                if len(scores)==2:
                    nholdgeo+=1
                    valid.append(dict(state=rg,block=block,mode="block_and_observer",loss=np.mean(scores,axis=0)))
            coverage.append(dict(range_state=rg,TDWG1=d,records_total=len(ix),tiles_total=ntile,
                                 tiles_mapped=nmap,records_in_mapped_tiles=nused,
                                 observer_validation_tiles=nhold,block_validation_tiles=nholdgeo))
    return rows,valid,coverage,nref,cut

def summarize(sp,rows,valid,coverage,nref,cut):
    res=[];summary=[];nmu,nvar,njoint,nmarg=stats(nref)
    for rg in ("native","introduced"):
        a=[x for x in rows if x["state"]==rg]
        for metric,values in [
            ("mean_angle",[x["mean"][0] for x in a]),("mean_chroma",[x["mean"][1] for x in a]),
            ("mean_outline",[x["mean"][2] for x in a]),("trace",[x["trace"] for x in a]),
            ("joint_frequency_TV_to_native",[x["joint_tv"] for x in a]),
            ("observer_half_TV",[x["observer_half_tv"] for x in a])]+[
            (TRAITS[j]+"_"+k,[x["marginal"][j*3+i] for x in a])
            for j in range(3) for i,k in enumerate(("low","middle","high"))]:
            z=np.asarray(values)
            q=np.quantile(z,[.1,.5,.9]) if len(z) else [np.nan]*3
            summary.append(dict(species=sp,range_state=rg,metric=metric,tiles=len(z),
                                mean=float(z.mean()) if len(z) else np.nan,q10=q[0],median=q[1],q90=q[2]))
        for mode in ("observer","block_and_observer"):
            v=[x for x in valid if x["state"]==rg and x["mode"]==mode]
            bs=sorted(set(x["block"] for x in v))
            if bs:
                a=np.stack([np.mean([x["loss"] for x in v if x["block"]==b],axis=0) for b in bs])
                p=a.mean(0);g=a[:,0]-a[:,1]
                est=g.mean(0)
                np.testing.assert_allclose(est,p[0]-p[1],atol=1e-10)
                if len(bs)>=8:
                    draw=np.random.default_rng(SEED).integers(0,len(bs),size=(BOOT,len(bs)))
                    lo,hi=np.quantile(g[draw].mean(1),[.025,.975],axis=0)
                else:lo=hi=np.full(3,np.nan)
            else:
                p=np.full((2,3),np.nan);est=lo=hi=np.full(3,np.nan)
            for k,m in enumerate(NAMES):
                res.append(dict(species=sp,range_state=rg,validation=mode,metric=m,
                    blocks=len(bs),tiles=len(v),baseline_loss=p[0,k],field_loss=p[1,k],gain=est[k],lo=lo[k],hi=hi[k],
                    status="conditional_pointwise" if len(bs)>=8 else ("descriptive_only" if bs else "insufficient_support")))
    refs=[dict(species=sp,trait=t,low_q20_z=cut[0,j],high_q80_z=cut[1,j],
               native_reference_mean=nmu[j],native_reference_sd=np.sqrt(nvar[j]),
               native_low=nmarg[3*j],native_middle=nmarg[3*j+1],native_high=nmarg[3*j+2])
          for j,t in enumerate(TRAITS)]
    return res,summary,refs

def plot_maps(sp,rows,land):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D
    groups=[("native","o"),("introduced","s")]
    lon=land.longitude.to_numpy();lat=land.latitude.to_numpy()
    def draw(ax,metric,title,cmap,vmin,vmax):
        ax.scatter(lon,lat,s=.55,c="#d9dfdf",marker="s",linewidths=0,rasterized=True)
        norm=Normalize(vmin,vmax,clip=True)
        for rg,marker in groups:
            a=[x for x in rows if x["state"]==rg]
            if a:
                ax.scatter([x["lon"] for x in a],[x["lat"] for x in a],c=[metric(x) for x in a],
                           cmap=cmap,norm=norm,marker=marker,s=19,edgecolors="#26383b",linewidths=.22)
        ax.set(xlim=(-180,180),ylim=(-65,85),xticks=[-120,-60,0,60,120],yticks=[-60,-30,0,30,60],title=title)
        ax.set_aspect("equal");ax.tick_params(labelsize=6,length=2)
        ax.grid(alpha=.14);return plt.cm.ScalarMappable(norm=norm,cmap=cmap)
    def finish(fig,axs,name,heading):
        fig.suptitle(sp+" | "+heading,fontsize=18,y=.98,fontweight="semibold")
        legend=[Line2D([0],[0],marker=m,linestyle="",markerfacecolor="#c6cccc",markeredgecolor="#26383b",
                      label=r.title(),markersize=6) for r,m in groups]
        fig.legend(handles=legend,loc="lower center",bbox_to_anchor=(.5,.055),ncol=2,frameon=False)
        fig.text(.5,.026,"Observed 5° support only | climate-free 900 km compact kernel | grey land = no displayed estimate",
                 ha="center",fontsize=8)
        fig.subplots_adjust(top=.90,bottom=.12,hspace=.42,wspace=.20,**({"left":.06,"right":.88} if name=="frequency_fields.png" else {}))
        if name=="frequency_fields.png":
            fig.canvas.draw()
            cax=fig.axes[-1]
            assert not any(ax.get_position().overlaps(cax.get_position()) for ax in axs.ravel()), "frequency colorbar overlaps map"
        fig.savefig(OUT/name,dpi=185,facecolor="white",bbox_inches="tight")
        plt.close(fig)
    fig,axs=plt.subplots(3,3,figsize=(14,8.5))
    for j,t in enumerate(TRAITS):
        for k,cat in enumerate(("low","middle","high")):
            sm=draw(axs[j,k],lambda x,j=j,k=k:x["marginal"][3*j+k],t.title()+" · "+cat,"viridis",0,1)
    cax=fig.add_axes([.91,.28,.013,.45])
    cb=fig.colorbar(sm,cax=cax,orientation="vertical")
    cb.set_label("Observed phenotype probability")
    finish(fig,axs,"frequency_fields.png","marginal phenotype frequency")
    fig,axs=plt.subplots(2,3,figsize=(14,6))
    for j,t in enumerate(TRAITS):
        sm=draw(axs[0,j],lambda x,j=j:x["mean"][j],t.title()+" · mean","coolwarm",-2,2)
        fig.colorbar(sm,ax=axs[0,j],shrink=.65,pad=.02)
    sm=draw(axs[1,0],lambda x:x["trace"],"Joint variance trace","magma",0,6)
    fig.colorbar(sm,ax=axs[1,0],shrink=.65,pad=.02)
    sm=draw(axs[1,1],lambda x:x["joint_tv"],"27-class TV vs native","viridis",0,1)
    fig.colorbar(sm,ax=axs[1,1],shrink=.65,pad=.02)
    sm=draw(axs[1,2],lambda x:x["observer_half_tv"],"Observer-half disagreement","viridis",0,1)
    fig.colorbar(sm,ax=axs[1,2],shrink=.65,pad=.02)
    finish(fig,axs,"mean_variation_fields.png","means, variation and distribution")

def self_test():
    c=np.array([1,1,1,2,2,3]);u=np.array(["a","a","b","a","c","d"])
    w=localweights(c,u)
    np.testing.assert_allclose([w[c==k].sum() for k in (1,2,3)],np.ones(3)/3)
    np.testing.assert_allclose(w[:3],[1/12,1/12,1/6])
    np.testing.assert_allclose(kernel([0,R.chord(RADIUS)]),[1,0])
    np.testing.assert_allclose(tilecenter(cellid([1.],[179.],5)[0]),[2.5,177.5])
    p=np.r_[np.zeros(3),np.ones(3),np.ones(27)/27]
    a=error(p,p);assert (a>=0).all()
    q=np.r_[np.zeros(3),np.ones(3),1.,np.zeros(26)]
    assert error(q,p)[1]>a[1]
    print("PASS joint probability, observer/cell weights, kernel and score contracts",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    sn,si=B.load(sp)
    rows,valid,cov,nref,cut=sample_fields(sn,si)
    res,summ,ref=summarize(sp,rows,valid,cov,nref,cut)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (("coverage",cov),("validation",res),("field_summary",summ),("reference",ref)):
        df=pd.DataFrame(data);df["species"]=sp
        assert not set(df)&{"lat","lon","latitude","longitude","cell","block","obs_id","user_id","observer"}
        df.to_csv(OUT/(name+".csv"),index=False);print(name+"\n"+df.to_string(index=False),flush=True)
    auth=B.G.authority_source((B.ROOT/"private/authority350.zip").read_bytes())
    land=B.G.background_mesh(auth,step=1.)
    plot_maps(sp,rows,land)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,native=len(sn),introduced=len(si),
        displayed_tiles=len(rows),support_km=RADIUS,display_grain_degrees=5,min_tile_users=MIN_TILE_USERS,
        min_half_users=MIN_HALF_USERS,min_cells=MIN_CELLS,climate_predictors=False,
        joint_distribution="raw weighted phenotype vectors; maps 27-bin TV and nine marginals",
        limitations="observed photo phenotype distribution; fixed kernel not estimated spatial range; coarse figure tiles only; no source points exported",
        aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":main()
