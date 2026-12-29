# Figure 3 | Climatic affinity and overlap of flower-head distributions

[Proof with clickable photographs](F3_pairwise_proof.pdf) · [Plate](Fig3.pdf) · [Preview](Fig3.jpg) · [Observation and crop key](photo_key.json)

[Actions replay](https://github.com/zuizui0223/azami/actions/runs/52521509888) verified the archived input and axis join (157,493 observations, 241 taxa), 28,920 pair values against the published mean and ten bin summaries, and matched licensed iNaturalist observations by ID and taxon. The illustration uses the original R1 model and intervals. No parameters were fitted to the illustrations.

## How the examples were selected

All pairs were scored before photo selection. For matching public photographs, 234 taxa had unambiguous unique species names under the source-name check. Candidate pairs needed ≥50 observations per taxon, climatic affinity ≥0.50 and overlap ≥0.60. A third taxon needed ≥40 observations, maximum affinity ≤0.17 and maximum overlap ≤0.36 with the first two. The [screen](../../r1_trios.py) favoured high values on both dimensions and low maxima for the comparison taxon. It returned 20 candidate taxa with 539 matched records in the photo shortlist. Only the shortlisted species were queried for photographs.

We reviewed licensed photographs for the leading trio, including alternative views. We chose two pale heads with similar observation-level chroma (17.0 and 16.8) for comparison with a bright pink-purple head (46.5). The first two examples differ in angle and outline. The third shows intense pink-purple florets and an elongated green involucre. Crops preserve original proportions, colour and direction. Each number describes the corresponding multi-photo observation and cannot be assigned to the individual visible head alone.

| Pair in display order | Climatic affinity | Three-trait overlap |
|---|---:|---:|
| neomexicanum / mohavense | 0.860808 | 83.52% |
| neomexicanum / acaulon | 0.008878 | 33.33% |
| mohavense / acaulon | 0.004981 | 22.22% |

This is a deliberately strong contrast. The all-pairs panel shows its position in the actual distribution. The examples do not estimate the average effect or establish independent evolutionary convergence. Each overlap is the sum of pairwise minimum masses in three dimensions before projection. The two-dimensional contours alone do not define overlap.

## Reproduce

Install NumPy, Matplotlib, Pillow and PyMuPDF. From this directory run the following commands. The supplied grids, summaries and observation key allow plotting without the private archive. The renderer verifies photo hashes, standardized trait coordinates and the three overlap values against the pair array.

```sh
mkdir -p originals
python - <<'PY'
import json, urllib.request
for row in json.load(open('photo_key.json'))['records']:
    p = row['photo']
    urllib.request.urlretrieve(p['url'], 'originals/%s.jpg' % p['pid'])
PY
python draw_pairwise.py . originals rendered
```

Cropped iNaturalist photographs under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) by [Will Pearce](https://www.inaturalist.org/photos/608414848), [Jim Morefield](https://www.inaturalist.org/photos/13913433) and [Ondřej Křivan](https://www.inaturalist.org/photos/587826928).

## Reading the distribution

Panel c uses the ten original intervals. Each box spans the 25th–75th percentiles. Lines cover the 5th–95th percentiles. Points show arithmetic means. These ranges describe variation among pairs, not uncertainty about a trend. Each diamond is drawn at the bin centre and its true overlap. The 83.5% pair is third highest among 63 pairs in its bin. Panel d keeps the two adjusted slopes and their 95% block-deletion intervals on one scale. Neither panel reconstructs ancestral trajectories.

## Layout precedents

- [Graco-Roza et al., Figures 4–5](https://doi.org/10.1111/geb.13513) separate the distribution of similarities and the comparison of slopes.
- [Mammola et al., Figures 2 and 4](https://doi.org/10.1111/geb.13840) show density in trait space separately from model results.
- [Pigot et al., Figure 4](https://doi.org/10.1038/s41559-019-1070-4) link selected examples to a population of matched pairs. No phylogenetic links or null intervals from that study are used here.
