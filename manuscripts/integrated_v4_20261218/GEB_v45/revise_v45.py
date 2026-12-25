"""Reorganize figures only: v44 Fig1 split; prior Fig2–4 retained and renumbered.
Main and SI updated for exact cross-reference consistency."""
import argparse, re, zipfile, hashlib, json
from copy import deepcopy
from pathlib import Path
from docx import Document
from docx.shared import Inches
from docx.text.paragraph import Paragraph

def reset(p,text):
    proto=deepcopy(p.runs[0]._r.rPr) if p.runs else None
    for c in list(p._p):
        if not c.tag.endswith('}pPr'):p._p.remove(c)
    for s in re.split(r'(<i>.*?</i>)',text):
        if not s:continue
        r=p.add_run(s[3:-4] if s.startswith('<i>') else s)
        if proto is not None:r._r.insert(0,deepcopy(proto))
        if s.startswith('<i>'):r.italic=True
        elif r.italic:r.italic=False
def clone_after(anchor,template):
    e=deepcopy(template._p);anchor._p.addnext(e);return Paragraph(e,anchor._parent)
def picture(p,path):
    for c in list(p._p):
        if not c.tag.endswith('}pPr'):p._p.remove(c)
    p.add_run().add_picture(str(path),width=Inches(6.52))
def image_hashes(d):
    out=[]
    for shape in d.inline_shapes:
        blip=shape._inline.xpath('.//a:blip')[0]
        rid=blip.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')
        out.append(hashlib.sha256(d.part.related_parts[rid].blob).hexdigest())
    return out
def change_run_refs(p):
    # Single simultaneous substitution avoids cascading references.
    for r in p.runs:
        r.text=re.sub(r'\b(Fig\. |Figure )([234])(?![\d.])',lambda m:m.group(1)+str(int(m.group(2))+1),r.text) if re.search(r'\b(Fig\. |Figure )([234])(?![\d.])',r.text) else r.text

def main():
    a=argparse.ArgumentParser()
    for n in ('main_in','si_in','fig_dir','main_out','si_out'):a.add_argument(n,type=Path)
    a=a.parse_args();d=Document(a.main_in);s=Document(a.si_in);p=list(d.paragraphs)
    assert p[122].text=='Figure 1' and p[131].text=='Figure 4'
    oldh=image_hashes(d);oldsi=image_hashes(s)
    # Main citations, excluding figure section; references in numerical result paragraphs
    # are the only edits to those paragraphs.
    for q in p[:122]:
        if 'Fig.' in q.text or 'Figure ' in q.text:
            for r in q.runs:
                if re.search(r'\b(Fig\. |Figure )([234])(?![\d.])',r.text):change_run_refs(q);break
    for q in p[:122]:
        for r in q.runs:
            text=r.text.replace('Fig. 1a,b','Figs. 1, 2a').replace('Fig. 1a','Fig. 1').replace('Fig. 1b','Fig. 2a').replace('Fig. 1c,d','Fig. 2b,c')
            if text!=r.text:r.text=text
    # Caption of Fig1: retain credit and original numerical example. Fig2: geographic details.
    reset(p[124], 'Figure 1. Photographic pipeline for continuous floral trait extraction. An archived <i>C. pannonicum</i> example illustrates head detection, the image-referenced directed principal axis, floral-pixel chroma and aligned outline ratio. Photo © Bobo-X, CC BY 4.0 (https://www.inaturalist.org/photos/532420148; https://creativecommons.org/licenses/by/4.0), cropped and annotated; the white arrow is the image reference; example crops are not to physical scale. Original and reflected estimates are screened and averaged, and the eligible measurements are aggregated as trait-specific observation medians (Appendix S1).')
    picture(p[123],a.fig_dir/'Fig1.png')
    # Clone original figure structures; preserve style and page breaks.
    h=clone_after(p[124],p[125]);h.runs[0].text='Figure 2'
    im=clone_after(h,p[123]);picture(im,a.fig_dir/'Fig2.png')
    cap=clone_after(im,p[124])
    reset(cap,'Figure 2. Geographical coverage of photographic observations. (a) Native cohort (242 taxa, 157,822 observations); 5° cell counts ≥5; 157,708 observations mapped. (b,c) Native and introduced observations of the two focal species used in R3, respectively for <i>C. arvense</i> and <i>C. vulgare</i>. Cells with at least five records per range show 160,878 of 161,089 observations; cells qualifying in both range classes are split diagonally. All maps use Lambert cylindrical equal-area projection, Natural Earth land and equatorial scale bars; 5° cells are for visualization only.')
    for i in (125,128,131):change_run_refs(p[i])
    for i,n in ((127,2),(130,3),(133,4)):
        assert p[i].runs[0].text.startswith(f'Figure {n}.')
        p[i].runs[0].text=p[i].runs[0].text.replace(f'Figure {n}.',f'Figure {n+1}.',1)
    # Update SI reference to the same between-range overlap figure; SI figure S1.1 unchanged.
    si_changes=0
    for q in s.paragraphs:
        if 'Fig. 4' in q.text:
            before=q.text
            for r in q.runs:
                if 'Fig. 4' in r.text:r.text=r.text.replace('Fig. 4','Fig. 5')
            assert q.text==before.replace('Fig. 4','Fig. 5')
            si_changes+=1
    assert si_changes==1
    d.save(a.main_out);s.save(a.si_out);dd=Document(a.main_out);ss=Document(a.si_out)
    newh=image_hashes(dd)
    assert len(newh)==5 and oldh[1:]==newh[2:]
    assert image_hashes(ss)==oldsi
    assert [q.text for q in dd.paragraphs if re.match(r'^Figure [1-5]$',q.text)]==[f'Figure {i}' for i in range(1,6)]
    assert [re.match(r'^Figure ([1-5])\.',q.text).group(1) for q in dd.paragraphs if re.match(r'^Figure [1-5]\.',q.text)]==list('12345')
    for i in (46,48,49,52):
        old=Document(a.main_in).paragraphs[i].text
        new=dd.paragraphs[i].text
        assert re.sub(r'\b(Fig\. |Figure )([12345])(?:[abc,d]+)?',r'\1X',old)==re.sub(r'\b(Fig\. |Figure )([12345])(?:[abc,d]+)?',r'\1X',new),(old,new)
    print(json.dumps({'figures':len(newh),'original_R1_R2_R3_image_hashes_identical':True,'SI_images_identical':True,'SI_changed_paragraphs':si_changes,'main_caption_count':5},indent=2))
if __name__=='__main__':main()
