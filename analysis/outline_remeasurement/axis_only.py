"""Axis-only sensitivity arm; same archived heads and crop as production."""
import argparse, gzip, importlib.util, io, json, time
from pathlib import Path
from collections import Counter

import cv2
import numpy as np
import pandas as pd
import requests
from PIL import Image
from remeasure_outline import BOX, KEY, crop, projected, seal, unseal

METHOD = 'legacy_axis'
REVISION = 'legacy-mask-direct-pca-v1'

def legacy_mask(legacy, bgr):
    mask, _ = legacy.central_foreground(bgr)
    size = max(3, int(round(min(mask.shape) * .055)) | 1)
    element = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (size, size))
    body = cv2.morphologyEx(mask, cv2.MORPH_OPEN, element)
    body = cv2.morphologyEx(body, cv2.MORPH_CLOSE, element)
    return legacy.largest_central_component(body).astype(bool)


def make_legacy():
    spec = importlib.util.spec_from_file_location('legacy', 'legacy/ch1_global/v2/52_measure_primary_traits_continuous.py')
    legacy = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(legacy)
    return legacy

def measure(path, out, shard, limit=0):
    out.mkdir(parents=True, exist_ok=True)
    cv2.setNumThreads(1)
    legacy = make_legacy()
    raw = unseal(path, f'azami-outline-input-{shard}')
    frame = pd.read_csv(io.BytesIO(gzip.decompress(raw)), dtype=str)
    if limit:
        frame = frame.iloc[:limit]
    session = requests.Session()
    session.headers['User-Agent'] = 'Cirsium-photo-research/1.0 (original image replay)'
    rows = []
    start = time.perf_counter()
    timing = Counter()
    for _, photo in frame.groupby('photo_id', sort=False):
        tick = time.perf_counter()
        try:
            urls = photo.selected_image_url.unique()
            assert len(urls) == 1
            response = session.get(urls[0], timeout=(10, 40))
            response.raise_for_status()
            with Image.open(io.BytesIO(response.content)) as decoded:
                image = decoded.convert('RGB')
        except Exception:
            rows.extend({**{k: row[k] for k in KEY + ['photo_id', 'obs_id']},
                         'status': 'download_failed'} for row in photo.to_dict('records'))
            continue
        finally:
            timing['fetch_decode'] += time.perf_counter() - tick
        for row in photo.to_dict('records'):
            outrow = {k: row[k] for k in KEY + ['photo_id', 'obs_id']}
            tick = time.perf_counter()
            try:
                head, _ = crop(image, [row[k] for k in BOX])
                bgr = cv2.cvtColor(np.asarray(head), cv2.COLOR_RGB2BGR)
                mask = legacy_mask(legacy, bgr)
                ratio = projected(mask)
                outrow.update(status='measured' if np.isfinite(ratio) else 'mask_failed',
                              projected_axis_extent_ratio=ratio)
            except Exception:
                outrow['status'] = 'measurement_failed'
            finally:
                timing['measure'] += time.perf_counter() - tick
            rows.append(outrow)
    result = pd.DataFrame(rows, columns=KEY + ['photo_id', 'obs_id', 'status', 'projected_axis_extent_ratio'])
    assert len(result) == len(frame) and not result.duplicated(KEY).any()
    payload = gzip.compress(result.to_csv(index=False).encode(), mtime=0)
    seal(payload, out / f'outline-{shard:04d}.aesgcm', f'azami-outline-output-{shard}')
    receipt = dict(shard=shard, method=METHOD, model_revision=REVISION,
                   n_input=len(result), counts=result.status.value_counts().to_dict(),
                   seconds=time.perf_counter()-start, timing=dict(timing), limit=limit)
    (out/'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt))

if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('input', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--shard', type=int, required=True)
    p.add_argument('--limit', type=int, default=0)
    a = p.parse_args()
    measure(a.input, a.output, a.shard, a.limit)
