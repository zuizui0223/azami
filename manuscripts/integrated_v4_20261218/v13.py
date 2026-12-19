"""Build v13 from the v12 review copy and the aggregate verification receipt."""
from docx import Document
from docx.shared import Pt,RGBColor
import json
d=Document('Cirsium_integrated_v12.docx')
audit=json.load(open('audit13.json'))
def find(t):return next(x for x in d.paragraphs if x.text.startswith(t))
find('We used archived measurements').text='We screened medium-sized iNaturalist photographs with a YOLO11n detector trained to locate visible capitula. Its training boxes came from Grounding DINO, which proposed head locations from a text prompt. We retained detections at a confidence threshold of 0.25 and measured angle, colour and outline independently from the image pixels. The detector identified the regions to measure. Its confidence score did not enter the trait values.'
find('We combined measurements').text='For each detected head, we averaged the available measurements from the original and horizontally reflected crops. We then pooled all usable head measurements across all photographs of a single iNaturalist observation and took their median separately for each trait. Each usable detection contributed one value. A photograph with three usable heads therefore contributed three values, even if another photograph of the same observation contributed only one. Photo-level medians were computed separately for reporting. Each observation contributed at most one value per trait to the ecological analyses.'
a=find('Methods   /   Comparing distributions')
a.insert_paragraph_before('We required a finite median and at least one usable detection for each of the three traits. Because quality filters differed by trait, different heads could contribute to angle, colour and outline. Repeated views of a head could contribute more than once within an observation. Supplement S0 documents the detector, the quality filters and a check against the archived observation table.')
find('For each trait the head value').text='We averaged finite values across the original and horizontally reflected crops. Minimum confidence scores were 0.65 for angle, 0.55 for colour and 0.50 for outline. Both angle estimates had to be finite and agree within 20°. Colour checks allowed absolute differences of at most 12 chroma units, 15 lightness units and 30° of hue when hue differences were finite. Outline checks allowed differences up to 0.14 in aspect ratio and circularity and 0.12 in solidity. We retained only measurements flagged as usable in their own domain.'
a=find('Table S1   /')
def heading(t,level=2):
 b=a.insert_paragraph_before(style='Heading '+str(level))
 b.paragraph_format.space_before=Pt(3)
 if level==1:b.paragraph_format.page_break_before=True
 r=b.add_run(t);r.bold=True;r.font.name='Liberation Sans';r.font.size=Pt(18 if level==1 else 13);r.font.color.rgb=RGBColor.from_string('16354B' if level==1 else '19665F')
p=a.insert_paragraph_before
heading('Supplement S0   /   Detection and aggregation',1)
heading('Training and checkpoint identity')
p('Grounding DINO (IDEA-Research/grounding-dino-base) proposed 1,183 boxes in 320 images using the prompt “a thistle flower head .” with box and text thresholds of 0.20 and 0.15. A score threshold of 0.35 and a limit of eight boxes per image yielded 331 training and validation labels on 270 images. The training split contained 211 images with 255 boxes and the validation split 59 images with 76 boxes. Both splits used machine-generated labels. Agreement with those labels provides no independent estimate of detection accuracy against human annotations.')
p('The training run initialized YOLO11n from yolo11n.pt in Ultralytics 8.4.87 and used a CPU, 40 epochs, image size 640 and batches of eight. We verified the 5,457,498-byte best.pt checkpoint from artifact 8076736948 against the SHA-256 digest recorded at training and in the production manifest.')
b=p('SHA-256   '+audit['weight_sha256']);b.runs[0].font.name='Liberation Mono';b.runs[0].font.size=Pt(9)
heading('Screening and crop construction')
p('The screening script submitted up to 16 image paths per call on CPU at confidence 0.25. It left inference image size and the overlap threshold for non-maximum suppression to the installed library. The inference workflow did not pin the Ultralytics version. Each side of the head crop extended by 12% of the corresponding box dimension. A separate context crop used 1.5 times that dimension as padding per side. Both crops stopped at image boundaries.')
p('Of 777,766 queued photographs from 460,036 observations, 637,745 had detections, 139,797 had none and 224 failed screening. The latter two groups contributed no trait measurements. The 1,255,791 detections represented 406,582 observations before the geographic, taxonomic and completeness filters for Parts I and II.')
heading('Reconstructing the observation summaries')
p('We independently grouped the archived head records by observation identifier and retained usable values separately for each trait. In all 406,582 observations, usable counts and missingness matched the archived observation table. All nonmissing medians agreed to within 10⁻¹⁰. Of these observations, 137,492 had detections in more than one photograph.')
p('For angle, chroma and outline, respectively, 96,889, 113,104 and 102,552 observations had usable values in multiple photographs. Taking the median of photograph medians instead would change the corresponding values in 60,945, 75,475 and 66,222 observations. These counts describe the source archive. The ecological results use the original pooled medians.')
a=find('Agreement among photographs')
a.insert_paragraph_before('Detection determines which heads enter the analysis. The detector learned from machine-generated boxes. If detection varies with pigmentation, orientation or photographic context, the measured distribution could favour more conspicuous heads. Within observations, photographs with more usable heads contribute more values to the median. We cannot tell whether separate views show the same biological head.')
find('Before submission, verify detector').text='The checkpoint and observation summaries have been verified against archived files. Training used pseudo-labels. The inference package version remains unverified. Confirm data accessions, journal author lists, declarations and figure permissions before submission. No images were reprocessed.'
d.save('Cirsium_integrated_v13.docx')
