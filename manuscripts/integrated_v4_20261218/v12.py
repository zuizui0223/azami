"""Generate the author-review copy from the merged v11 and the citation register."""
from docx import Document
from docx.shared import Pt, RGBColor
from docx.oxml import OxmlElement as E
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
import csv
d=Document('Cirsium_integrated_v11.docx')
def find(start):
 return next(x for x in d.paragraphs if x.text.startswith(start))
def change(src,dest):
 for par in d.paragraphs:
  for run in par.runs:
   if src in run.text:
    run.text=run.text.replace(src,dest)
    return
 raise RuntimeError(src)
def title(anchor,t,level=1):
 b=anchor.insert_paragraph_before(style='Heading '+str(level))
 b.paragraph_format.space_before=Pt(0 if level==1 else 3)
 if level==1:b.paragraph_format.page_break_before=True
 r=b.add_run(t);r.bold=True;r.font.name='Liberation Sans';r.font.size=Pt(18 if level==1 else 13)
 r.font.color.rgb=RGBColor.from_string('16354B' if level==1 else '19665F')
def link(b,name,url):
 a=E('w:hyperlink');a.set(qn('r:id'),b.part.relate_to(url,RT.HYPERLINK,is_external=True))
 r=b.add_run(name);r.font.color.rgb=RGBColor.from_string('19665F');r.font.size=Pt(9.5)
 a.append(r._r);b._p.append(a)
change('2020, online','2020')
change('Mogford 1974)','Mogford 1974a, 1974b)')
change('WorldClim and record weights','WorldClim (Fick & Hijmans 2017) and record weights')
change('using WCVP botanical distributions and TDWG regions','using the June 2026 WCVP distributions (Govaerts et al. 2021) and TDWG level 3 regions (Brummitt 2001)')
a=find('Methods   /   Comparing distributions')
title(a,'Methods   /   Measuring flower heads')
p=a.insert_paragraph_before
title(a,'From a photograph to a head',2)
p('We used archived measurements from iNaturalist photographs of thistles. A YOLO object detector located candidate capitula. Separate image-processing routines measured the angle, colour and outline of each candidate. The distinction matters for outline in particular. The detector supplied a crop, and the outline measurement used the foreground extracted inside that crop.')
p('The extraction routine estimated the background from the median colour along the crop border. It used colour contrast and a preference for central pixels to isolate a foreground component. Within that component, hue, saturation and brightness rules identified putative floral pixels. The head and floral masks served different purposes (Supplement S0).')
title(a,'Three continuous traits',2)
p('Head angle. Principal component analysis of foreground pixel coordinates gave an axis with two possible directions. The median projection of floral pixels onto this axis identified the end bearing the florets. We measured its angle from the top of the image after available EXIF orientation correction. A head pointing up scored 0°, a horizontal head 90° and a head pointing down 180°. Camera tilt can change this angle.')
p('Corolla chroma. We calculated C* = √(a*² + b*²) for each selected pixel in CIELAB space and took the median within the head. When red–magenta pixels formed the largest colour class, the routine used those pixels alone. Otherwise it used all floral pixels. Illumination and camera processing can affect C*, which describes the colour recorded in the photograph.')
p('Projected outline. We measured the height and width of the smallest axis-aligned rectangle enclosing the cleaned foreground after rotation based on its first principal axis. Height divided by width supplied the outline index. The viewing angle and rotation procedure can both affect its value.')
title(a,'From heads to observations',2)
p('We combined measurements from each crop and its horizontal reflection and retained heads separately for each trait according to the archived quality flags. The analysis used one archived median per trait and observation identifier. Each trait required a finite median and at least one usable head. Multiple photographs of one observation contributed a single analytical record. Thus a record can combine the colour of one set of heads with the angle and outline of others. Our three-dimensional space describes combinations recorded at the observation level. It does not require all three measurements to come from one capitulum.')
find('We analysed 157,822').text='We analysed 157,822 native observations of 242 accepted taxon concepts with complete photographic traits and five CHELSA variables (Karger et al. 2017, Brun et al. 2022). These were annual precipitation (BIO12), mean annual temperature (BIO1), mean surface downwelling shortwave radiation (RSDS), temperature seasonality (BIO4) and precipitation seasonality (BIO15). Annual climate normals describe site conditions and can differ from exposure during anthesis. Repeated observations may represent the same plant.'
a=find('Table S1   /')
dropping=False
for old in d.paragraphs:
 if old._p is a._p:break
 if old.text.startswith('References   /'):dropping=True
 if dropping:old._p.getparent().remove(old._p)
for i,(key,t,j,u) in enumerate(csv.reader(open('references12.psv'),delimiter='|')):
 if i in [0,10,21]:title(a,'References   /   '+{0:'Ackerfield to Carmona',10:'Chen to Ma',21:'Messier to Zhang'}[i])
 b=a.insert_paragraph_before();b.paragraph_format.keep_together=True;b.paragraph_format.line_spacing=1.04;b.paragraph_format.space_after=Pt(8)
 b.add_run(key+'  ').bold=True;b.add_run(t+(' ' if t.endswith('?') else '. '));b.add_run(j+'.').italic=True
 for r in b.runs:r.font.size=Pt(10.5)
 b.add_run().add_break()
 link(b,('Source document' if u.startswith('https') else 'doi.org/'+u),u if u.startswith('https') else 'https://doi.org/'+u)
title(a,'Supplement S0   /   Photographic measurements')
p=a.insert_paragraph_before
title(a,'Foreground and floral pixels',2)
p('The archived routine used a border strip 8% of the shorter crop dimension, rounded to the nearest pixel with a two-pixel minimum. It computed Euclidean distance from the median border colour in OpenCV Lab, rescaled distances to 0–255 and applied Otsu thresholding. Within a central ellipse it also retained distances at least as large as the greater of six Lab units and the local 42nd percentile. Closing and opening preceded selection of a central connected component.')
p('For colour, the routine intersected the foreground with an ellipse centred on the crop, with radii 0.52 times the width and height. In OpenCV HSV units (H 0–179, S and V 0–255), purple required H 105–164, S ≥ 35 and V ≥ 80. Red–magenta required H ≥ 165 or H ≤ 10, with S ≥ 25 and V ≥ 80. Yellow required H 11–38, S ≥ 45 and V ≥ 115. Remaining pixels qualified as white if V ≥ 170, S ≤ 58 and the absolute greyscale Laplacian reached the 45th percentile within the ellipse–foreground intersection.')
p('The colour routine required at least 20 foreground pixels inside the ellipse, at least 12 floral pixels and floral coverage of at least 3.5% of the intersection. It subtracted 128 from each encoded a and b channel before computing pixel chroma.')
title(a,'Angle and outline',2)
p('The angle routine matched each head crop to its context and rejected scores below 0.35. It required at least 30 foreground pixels and at least max(12, floor(0.025 × foreground count)) floral pixels. It rejected an absolute median floral projection below 0.004 times the crop diagonal. The angle was the inverse cosine of the dot product of the directed unit axis and the upward image vector (0, −1), expressed in degrees.')
p('For outline, opening and closing of the foreground preceded selection of a central component of at least 40 pixels. The routine rotated its mask by 90° minus the first principal axis angle measured in image coordinates, using nearest-neighbour interpolation on the original canvas. Each dimension of the cropped nonzero mask had to reach eight pixels.')
title(a,'Eligibility and aggregation',2)
p('For each trait the head value averaged finite estimates from the original and reflected crops. Confidence and reflection agreement determined eligibility separately by trait. Absolute differences above 12 chroma units or 0.14 aspect units failed the respective stability checks. The angle tolerance was configurable. We used stored flags rather than assigning new thresholds. The extraction code groups heads by observation, photograph, taxon and coordinates. The ecological analyses read a separate archive keyed by unique observation identifiers and restricted angles to 0–180°. Counts of usable heads refer to each trait separately.')
title(a,'Source records',2)
p('The range classification used iNaturalist metadata archived on 3 July 2026 and the 10 June 2026 distribution reference. These dates identify the source snapshots. The observation date and the climatic reference period describe different time intervals.')
find('This review draft draws').text='Before submission, verify detector weights and run settings, the rule linking multiple photographs to a single observation, and the data release identifiers. Expand abbreviated author lists to journal style and confirm authorship, declarations and figure permissions. The extraction description follows the archived code. No images were reprocessed.'
d.save('Cirsium_integrated_v12.docx')
