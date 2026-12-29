# Figure 3 | Side views

Open F3_pairwise_proof.pdf for the plate with caption and links to observations and photographs. Fig3.pdf is the standalone figure.

The two lateral views show spreading lilac florets and an elongated involucre. They were deliberately chosen for visual resemblance and close observation-level chroma in the native R1 cohort. C. nivale provides a low-chroma comparison. No rotation, recolouring or shape adjustment was applied. Crops are independently scaled. Each photograph illustrates a multi-image record. Neither the visible head alone nor the distance between the two plotted points is the model response.

All three pairwise comparisons remain visible. In particular, C. nivale and C. arvense have 73.3% distributional overlap despite the contrast between the chosen photographs. The climate association is estimated across the complete set of 28,920 pairs. These examples cannot establish independent evolutionary origins.

## Rebuild from this directory

Install numpy, matplotlib, Pillow and PyMuPDF. Use the parent directory's example.json and r1_display.npz. The plotting script checks source hashes, observation coordinates, pair overlaps and bin means. It reproduces stored coefficients without refitting the model. Array order in the key and checks is heterophyllum, nivale, arvense. Pair indices are (0,1), (0,2), (1,2). The display moves arvense beside heterophyllum.

```sh
mkdir -p originals
python - <<'PY'
import json, urllib.request
for row in json.load(open('photo_key.json'))['records']:
    p = row['photo']
    urllib.request.urlretrieve(p['url'], 'originals/%s.jpg' % p['pid'])
PY
python draw_pairwise.py .. .. originals rendered
```

## Photograph credits

Crops retain their respective licences. Follow the links for the original sources.

- [Alessia Guggisberg](https://www.inaturalist.org/photos/300532659), [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The cropped photograph is shared under the same licence.
- [Jono](https://www.inaturalist.org/photos/521822378), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- [Liliana Ramírez-Freire](https://www.inaturalist.org/photos/409963953), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
