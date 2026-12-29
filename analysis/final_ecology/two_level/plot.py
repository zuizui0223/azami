from pathlib import Path
import csv,math
root=Path(__file__).parent
a={(r['trait'],r['axis'],r['level']):r for r in csv.DictReader((root/'effects.csv').open())}
assert len(a)==45
lim=math.ceil(10*max(abs(float(r[k])) for r in a.values() for k in ['lo','hi']))/10
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1230" height="910" viewBox="0 0 1230 910"><rect width="100%" height="100%" fill="white"/>']
def label(x,y,s,size=16,col='#1c3746',bold=400,align='start'):
    out.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-family="Arial,sans-serif" font-weight="{bold}" font-size="{size}" fill="{col}">{s}</text>')
def line(x,y,X,Y,c,w=1):
    out.append(f'<path d="M{x},{y} L{X},{Y}" stroke="{c}" stroke-width="{w}" fill="none"/>')
label(32,39,'Climate associations across and within thistle taxa',26,bold=700)
label(32,69,'Full GrabCut cohort   /   158,607 native observations   /   242 taxa   /   95% block-based intervals',17)
levels=[('among_taxa','Among taxa','#006861'),('within_taxon','Within taxa','#365ca3'),('among_minus_within','Among minus within','#974819')]
for j,(key,name,c) in enumerate(levels):
    mid=397+j*323
    label(mid,113,name,18,c,700,'middle')
    for x in [-lim,0,lim]:
        xx=mid+138*x/lim
        line(xx,130,xx,815,'#94a6ad' if x==0 else '#e3eaed',1.3)
        label(xx,840,f'{x:g}',14,align='middle')
for i,(trait,title) in enumerate([('angle','Image angle'),('chroma','Corolla chroma'),('outline','Outline ratio')]):
    top=137+i*229
    line(32,top,1197,top,'#becdd2')
    label(32,top+25,title,18,bold=700)
    for k,(axis,name) in enumerate([('annual_rain','Annual precipitation'),('mean_temperature','Mean temperature'),('radiation','Solar radiation'),('temperature_seasonality','Temperature seasonality'),('precipitation_seasonality','Precipitation seasonality')]):
        y=top+51+k*37
        label(32,y+5,name,16)
        for j,(key,_,c) in enumerate(levels):
            r=a[trait,axis,key]
            l,m,h=[397+323*j+138*float(r[v])/lim for v in ['lo','estimate','hi']]
            line(l,y,h,y,c,2.5)
            fill=c if float(r['holm'])<.05 else 'white'
            out.append(f'<circle cx="{m}" cy="{y}" r="5" stroke="{c}" stroke-width="2" fill="{fill}"/>')
label(32,877,'Standardized slopes and direct contrasts. Filled points pass Holm correction for 30 slopes or 15 contrasts.',16)
out.append('</svg>')
(root/'coefficients.svg').write_text('\n'.join(out))
