from pathlib import Path
import re, shutil
root=Path(__file__).resolve().parent
out=root/'final'
# Rebuild introductory figure using original source, in Lambert cylindrical equal-area.
s=(root/'redesign.py').read_text().split('# R2:')[0]
s=s.replace("out=Path(__file__).resolve().parent;src=out/'source'","out=Path(__file__).resolve().parent/'final';src=out.parent/'source'")
s=s.replace("'A  From", "'(a)  From").replace("'B  Native","'(b)  Native").replace("'C  Focal","'(c)  Focal")
start=s.index(" a=f.add_axes([x,.435")
end=s.index(" f.text(x,.666",start)
s=s[:start]+""" a=f.add_axes([x,.449,.445,.181])
 cos30=np.cos(np.deg2rad(30))
 def proj(xy):
  a=np.asarray(xy,float)
  return np.column_stack((a[:,0]*cos30,np.rad2deg(np.sin(np.deg2rad(a[:,1])))/cos30))
 limit=180*cos30; ylim=np.rad2deg(1)/cos30
 a.set_xlim(-limit,limit);a.set_ylim(-ylim,ylim);a.set_aspect('equal');a.set_facecolor('#F7FAFA')
 for part in land:a.add_patch(Polygon(proj(part),facecolor='#E4E8E5',edgecolor='#BCC6C1',lw=.25))
 patches=[];counts=[]
 for r in rows:
  if r['panel']!=pn:continue
  lon=-180+5*int(r['lon_bin']);lat=-90+5*int(r['lat_bin'])
  patches.append(Polygon(proj([[lon,lat],[lon+5,lat],[lon+5,lat+5],[lon,lat+5]])));counts.append(int(r['records']))
 pc=PatchCollection(patches,cmap=cmap,norm=norm,linewidth=0);pc.set_array(np.array(counts));a.add_collection(pc)
 # projected meridians/parallels provide geographic reference; equatorial scale bar.
 a.set_xticks(np.array([-120,0,120])*cos30,['120°W','0°','120°E'],fontsize=6)
 a.set_yticks(proj([[0,-60],[0,0],[0,60]])[:,1],['60°S','0°','60°N'],fontsize=6)
 a.tick_params(length=1,pad=1)
 [sp.set_visible(False) for sp in a.spines.values()]
 a.grid(color='#aab5b3',alpha=.35,lw=.35)
 x0=-limit+10; length=5000/111.195*cos30; y0=-ylim+8
 a.plot([x0,x0+length],[y0,y0],color='#34474C',lw=1.35)
 a.text(x0+length/2,y0+3,'5,000 km (equator)',ha='center',fontsize=6,color='#34474C')
"""+s[end:]
s=s.replace("a.tick_params(length=1,pad=1)","a.tick_params(length=1,pad=1); a.tick_params(labelleft=(j==0))")
s=s.replace("x0=-limit+10;","x0=-limit+29;").replace("y0=-ylim+8","y0=-ylim+16").replace("'5,000 km (equator)'","'5,000 km'")
# Cover only old archive panel-letter white corner, not measured pixels.
s=s.replace("if j==1: a.annotate", "if j in [1,2,3]: a.add_patch(Rectangle((0,.90),.105,.10,transform=a.transAxes,facecolor='white',edgecolor='none',zorder=4))\n if j==1: a.annotate")
s=s.replace("cax=f.add_axes([.28,.426,.43,.009])","cax=f.add_axes([.28,.417,.43,.009])").replace("f.text(.495,.39","f.text(.495,.384")
exec(compile(s,str(root/'redesign.py'),'exec'),{'__file__':str(root/'format_figures.py')})
# Rebuild four result figures using unchanged data and lower-case panel labels.
for f in ['r1_all_pairs.pdf','part2_density.pdf']:shutil.copy(root/f,out/f)
s=(root/'build_v28.py').read_text().split('# Scoped body edits')[0]
s=s.replace("out=Path(__file__).resolve().parent","out=Path(__file__).resolve().parent/'final'")
s=s.replace("'B  Most floral","'(b)  Most floral").replace("((8,12),'A'","((8,12),'(a)'").replace("'A  Annual rainfall','B  Solar radiation','C  Rainfall seasonality'","'(a)  Annual rainfall','(b)  Solar radiation','(c)  Rainfall seasonality'").replace("zip('ABCD',","zip(['(a)','(b)','(c)','(d)'],").replace("'A  Climatic breadth'","'(a)  Climatic breadth'").replace("'B  Frequency redistribution'","'(b)  Frequency redistribution'")
s=s.replace("b.legend(handles=[Patch(facecolor=navy,label='Inside shared region'),Patch(facecolor=gray,label='Outside')],frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.28),ncol=2)","b.text(.5,-.31,'Coloured: inside  |  Grey: outside',transform=b.transAxes,ha='center',fontsize=8)")
exec(compile(s,str(root/'build_v28.py'),'exec'),{'__file__':str(root/'format_figures.py')})
