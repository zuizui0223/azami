from pathlib import Path
import csv, math
folder=Path(__file__).parent
data={(r['axis'],r['trait'],r['spec']):r for r in csv.DictReader((folder/'results.csv').open())}
models=['v51','keyed3000','all_cells','coordinates']
labels=['v51, 24 draws','3,000 draws','All 1° cells','All coordinates']
focus=[('annual_rain','angle','Annual rain and angle'),('radiation','angle','Radiation and angle'),('precipitation_seasonality','chroma','Rain seasonality and chroma')]
lim=math.ceil(max(abs(float(data[a,t,m][k])) for a,t,_ in focus for m in models for k in ['lo','hi'])*10)/10
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="405" viewBox="0 0 1160 405"><rect width="1160" height="405" fill="white"/>']
def label(x,y,v,b=400,n=16,anchor='start'):
    s.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{n}" font-weight="{b}" text-anchor="{anchor}" fill="#18374a">{v}</text>')
def line(x,y,X,Y,c,w=1):
    s.append(f'<path d="M{x} {y} L{X} {Y}" fill="none" stroke="{c}" stroke-width="{w}"/>')
label(22,36,'Within-taxon climate slopes on the v51 observation panel',700,24)
label(22,66,'63 taxa   /   153,527 observations   /   standardized estimates with pointwise 95% intervals')
for i,name in enumerate(labels):label(22,151+48*i,name,600 if i==2 else 400)
for j,(a,t,title) in enumerate(focus):
    mid=335+j*325
    label(mid,108,title,600,17,'middle')
    x=lambda v:mid+float(v)*140/lim
    for v in [-lim,0,lim]:
        line(x(v),121,x(v),322,'#849baa' if v==0 else '#e4eaee')
        label(x(v),343,f'{v:g}',400,14,'middle')
    for i,m in enumerate(models):
        r=data[a,t,m];y=145+48*i
        color='#006858' if i>=2 else '#456390'
        line(x(r['lo']),y,x(r['hi']),y,color,2.7)
        fill=color if float(r['holm15'])<.05 else 'white'
        s.append(f'<circle cx="{x(r["beta"])}" cy="{y}" r="5" fill="{fill}" stroke="{color}" stroke-width="2.5"/>')
label(22,382,'Filled points pass Holm correction within method. The two draw-based fits retain climate matching. The other fits use all taxa.',400,15)
(folder/'comparison.svg').write_text('\n'.join(s+['</svg>']))
