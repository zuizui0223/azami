"""Small, explicitly nonrepresentative real-photo stress audit for the supervisor.

Three already archived, licensed measurement examples; original detector
boxes, reconstructed crops using historical default padding. The historical
image bytes and crop JPEGs are not guaranteed identical. No biological
reorientation or colour correction is claimed. No new image assets exported.
"""
import hashlib
import importlib.util
import io
import json
from pathlib import Path
from urllib.parse import urlparse
import cv2
import numpy as np
import pandas as pd
import requests
from PIL import Image

ROOT=Path(__file__).resolve().parents[2]
ARCH=ROOT/"legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.csv"
RIGHTS=ROOT/"manuscripts/v4_s1_s2_frozen_20261025/FIGURE1_PHOTO_CREDITS_20261030.json"
ENGINE=ROOT/"legacy/ch1_global/v2/56_run_primary_traits_continuous_v2.py"
OUT=ROOT/"work/supervisor_photo_stress"
# Both signs fixed before seeing results. WB is a channel-gain stress, not a
# calibrated conversion between colour temperatures.
SCENARIOS={
    "baseline":(0,0,1,1),
    "roll_m10":(-10,0,1,1),"roll_p10":(10,0,1,1),
    "roll_m20":(-20,0,1,1),"roll_p20":(20,0,1,1),
    "exposure_m05EV":(0,-.5,1,1),"exposure_p05EV":(0,.5,1,1),
    "cool_cast":(0,0,1.10,.90),"warm_cast":(0,0,.90,1.10),
}
TRAITS=("angle","chroma","outline")

def engine():
    spec=importlib.util.spec_from_file_location("archived_production_v2",ENGINE)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod

def srgb_to_linear(x):
    return np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4)

def linear_to_srgb(x):
    x=np.clip(x,0,1)
    return np.where(x<=.0031308,x*12.92,1.055*x**(1/2.4)-.055)

def photometric(bgr,ev,bgain,rgain):
    if ev==0 and bgain==1 and rgain==1:return bgr.copy()
    x=srgb_to_linear(bgr.astype(float)/255.)
    x*=2.**ev*np.array([bgain,1.,rgain])
    return np.rint(255*linear_to_srgb(x)).astype(np.uint8)

def padded_box(box,w,h,pad):
    x1,y1,x2,y2=map(float,box)
    bw,bh=x2-x1,y2-y1
    a,b=max(0,int(x1-pad*bw)),max(0,int(y1-pad*bh))
    c,d=min(w,int(x2+pad*bw)),min(h,int(y2+pad*bh))
    if c-a<20 or d-b<20:raise ValueError("crop not usable")
    return a,b,c,d

def jpeg_roundtrip(bgr):
    # Historical crop generator uses PIL's default JPEG quality.
    image=Image.fromarray(cv2.cvtColor(bgr,cv2.COLOR_BGR2RGB))
    buf=io.BytesIO();image.save(buf,format="JPEG")
    return cv2.imdecode(np.frombuffer(buf.getvalue(),np.uint8),cv2.IMREAD_COLOR)

def rotate_photo_and_box(bgr,box,angle):
    if angle==0:return bgr.copy(),tuple(box)
    h,w=bgr.shape[:2]
    x1,y1,x2,y2=box
    center=((x1+x2)/2,(y1+y2)/2)
    m=cv2.getRotationMatrix2D(center,angle,1.)
    def points(coords):
        a=np.array(coords,float)
        return a@m[:,:2].T+m[:,2]
    full=points([[0,0],[w,0],[0,h],[w,h]])
    low=np.floor(full.min(0));high=np.ceil(full.max(0))
    m[:,2]-=low
    new=cv2.warpAffine(bgr,m,tuple((high-low).astype(int)),
                        flags=cv2.INTER_LINEAR,borderMode=cv2.BORDER_REFLECT_101)
    q=points([[x1,y1],[x1,y2],[x2,y1],[x2,y2]])
    return new,(*q.min(0),*q.max(0))

def crops(bgr,box):
    h,w=bgr.shape[:2]
    a,b,c,d=padded_box(box,w,h,.12)
    head=jpeg_roundtrip(bgr[b:d,a:c])
    a,b,c,d=padded_box(box,w,h,.8)
    context=jpeg_roundtrip(bgr[b:d,a:c])
    return head,context

def measure(mod,head,context):
    m=mod.MEASURE
    fhead=cv2.flip(head,1);fcontext=cv2.flip(context,1)
    ca,cb=mod.colour_measurement_v2(head),mod.colour_measurement_v2(fhead)
    sa,sb=m.shape_measurement(head),m.shape_measurement(fhead)
    oa,ob=mod.orientation_measurement_v2(head,context),mod.orientation_measurement_v2(fhead,fcontext)
    out={}
    for name,a,b,field,st in [
        ("chroma",ca,cb,"median_lab_chroma",m.status_colour(ca,cb,.55)),
        ("outline",sa,sb,"aspect_ratio",m.status_shape(sa,sb,.50)),
        ("angle",oa,ob,"angle_degrees",m.status_orientation(oa,ob,.65,20.)),
    ]:
        value=m.finite_mean(a.get(field),b.get(field))
        out[name]=float(value) if np.isfinite(value) else np.nan
        out[name+"_status"]=st[0] if np.isfinite(value) else "nonfinite"
    return out

def main():
    assert hashlib.sha256(ARCH.read_bytes()).hexdigest()=="f69be11eb4496cddfe7720f6371ff19dca85fac4356b43c2b0dcaac26e5e7c22"
    data=pd.read_csv(ARCH,dtype={"photo_id":str,"obs_id":str})
    rights=json.loads(RIGHTS.read_text())
    assert len(data)==3 and rights["rights_status"]=="source_photo_pages_and_api_verified"
    mod=engine();cv2.setNumThreads(1)
    rows=[];receipt=[]
    for i,row in data.iterrows():
        label=chr(65+i)
        credit=rights["photographs"][i]
        assert str(credit["photo_id"])==row.photo_id and credit["source_page_license_verified"]
        assert credit["verified_license"] in ("CC BY 4.0","CC0 1.0")
        url=row.medium_image_url
        assert urlparse(url).hostname=="inaturalist-open-data.s3.amazonaws.com"
        # Already archived source URLs only. No observation or other private metadata.
        r=requests.get(url,timeout=(15,45));r.raise_for_status()
        with Image.open(io.BytesIO(r.content)) as im:
            bgr=cv2.cvtColor(np.asarray(im.convert("RGB")),cv2.COLOR_RGB2BGR)
        box=[row[k] for k in ["bbox_x1","bbox_y1","bbox_x2","bbox_y2"]]
        h,w=bgr.shape[:2]
        assert 0<=box[0]<box[2]<=w and 0<=box[1]<box[3]<=h
        receipt.append(dict(example=label,photo_sha256=hashlib.sha256(r.content).hexdigest(),size=[w,h],
                            source_url=credit["source_page_url"],license=credit["verified_license"],credit=credit["source_display_name"]))
        for name,(angle,ev,bgain,rgain) in SCENARIOS.items():
            img,b=rotate_photo_and_box(bgr,box,angle)
            img=photometric(img,ev,bgain,rgain)
            head,context=crops(img,b)
            vals=measure(mod,head,context)
            rows.append(dict(example=label,scenario=name,roll_deg=angle,exposure_EV=ev,blue_gain=bgain,red_gain=rgain,**vals))
    t=pd.DataFrame(rows)
    assert len(t)==3*len(SCENARIOS)
    baseline=t[t.scenario=="baseline"].set_index("example")
    hist=data.set_index(pd.Index(list("ABC")))
    for trait,field in [("angle","orientation_angle_degrees"),("chroma","corolla_lab_chroma"),("outline","shape_aspect_ratio")]:
        t["baseline_"+trait]=t.example.map(baseline[trait])
        t["baseline_"+trait+"_status"]=t.example.map(baseline[trait+"_status"])
        t["archived_"+trait]=t.example.map(hist[field])
        t["delta_"+trait]=t[trait]-t["baseline_"+trait]
    sums=[]
    for scenario,g in t.groupby("scenario",sort=False):
        for trait in TRAITS:
            usable=g[trait+"_status"].eq("usable")
            pair=usable&g["baseline_"+trait+"_status"].eq("usable")
            d=g.loc[pair,"delta_"+trait]
            sums.append(dict(scenario=scenario,trait=trait,n_attempted=len(g),n_usable=int(usable.sum()),
                n_paired_usable=int(pair.sum()),mean_signed_difference=float(d.mean()) if len(d) else np.nan,
                median_absolute_difference=float(d.abs().median()) if len(d) else np.nan,
                maximum_absolute_difference=float(d.abs().max()) if len(d) else np.nan))
    s=pd.DataFrame(sums)
    OUT.mkdir(parents=True,exist_ok=True)
    t.to_csv(OUT/"photo_stress_examples.csv",index=False)
    s.to_csv(OUT/"photo_stress_summary.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(n=3,source_examples=receipt,
        status="illustrative_nonrepresentative_real_photo_perturbation",historical_pixel_identity_not_asserted=True,
        fixed_qc={"colour_floor":.55,"outline_floor":.5,"orientation_floor":.65,"flip_angle_tolerance":20},
        historical_padding_defaults=[.12,.8],no_new_images_released=True,stage_validation_not_performed=True,
        no_causal_or_population_error_estimate=True,opencv=cv2.__version__),indent=2)+"\n")
    for tag,v in [("EXAMPLES",t),("SUMMARY",s)]:
        print(tag+"_CSV_BEGIN\n"+v.to_csv(index=False,float_format="%.8g")+tag+"_CSV_END",flush=True)
    print("PASS 3 archived examples, 9 fixed photo scenarios, unchanged measurement functions",flush=True)
if __name__=="__main__":main()
