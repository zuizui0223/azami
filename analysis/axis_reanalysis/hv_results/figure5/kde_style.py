"""Common graphical conventions for projected R1 and R3 densities."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
cmap=LinearSegmentedColormap.from_list('shared',['#ffffff','#e6e1ed','#b3a1cf','#76568f','#402256'])
def panel(ax,x,y,first,second,shared,colors,limits):
    # All inputs are probability masses on a 0.25 x 0.25 lattice.
    for coord in (x,y):
        np.testing.assert_allclose(np.diff(coord),.25)
    assert shared.min()>=0 and shared.max()<=.012
    ax.imshow(shared.T,extent=[x[0]-.125,x[-1]+.125,y[0]-.125,y[-1]+.125],
              origin='lower',aspect='auto',vmin=0,vmax=.012,cmap=cmap,interpolation='bilinear')
    for z,c,style in zip((first,second),colors,('-', (0,(3.4,2)))):
        v=np.sort(z.ravel())[::-1]
        np.testing.assert_allclose(v.sum(),1,atol=1e-6)
        thresholds=[v[np.searchsorted(v.cumsum(),q*v.sum())] for q in (.95,.50)]
        cs=ax.contour(x,y,z.T,levels=thresholds,colors=[c],linestyles=[style,style],linewidths=[.82,1.65])
        for segments in cs.allsegs:
            assert len(segments)>0
            for seg in segments:
                assert len(seg)>2 and np.allclose(seg[0],seg[-1])
                for a,(lo,hi) in enumerate(limits):
                    assert seg[:,a].min()>lo+.12 and seg[:,a].max()<hi-.12
    ax.set(xlim=limits[0],ylim=limits[1])
    ax.spines[['top','right']].set_visible(False)

