# Anatomical crown separation: three-image development pilot (2026-12-27)

Same crop for all three methods: legacy central foreground + v2 colour rule, adopted GrabCut + v2 colour rule, and GrabCut + anatomical split. The new method uses a signed frozen legacy axis, then chooses a boundary from longitudinal Lab/width contrasts; all distal foreground pixels are measured. Angle is the basal-to-crown centroid vector. No reference annotation enters the segmentation algorithm.

Reference polygons and approximate axes were drawn from the original crops, not from predicted masks. Reference C* is the median of GrabCut foreground within that crown envelope; conditional comparison only, not independent pixel-level ground truth. Regional inclusion and retention do not measure true pixel-level segmentation accuracy. Three selected development images are not independent validation. Fourth example (downward) excluded because the exact source bytes were not recoverable in this environment. Old angle and new angle use distinct definitions; no population-level change is accepted. Positive examples do not justify a whole-data replacement yet.

Reproduce: from repo root, python analysis/outline_ecology/run_corolla_pilot.py (OpenCV 5.1.0, numpy 2.3.5, Pillow 13.0.0; requests, pandas, matplotlib, cryptography). Source URL, attribution and hashes in Fig1 metadata and results. Credits: florawhite, りなべる, Spencer Hurt (CC BY 4.0), see results.json. The comparison JPEG is a downscaled version of the audit figure.

512-head prior pilot: https://github.com/zuizui0223/azami/actions/runs/52037998284/job/160899881928; completed, no anatomical truth, both old and new used same legacy colour rule. New method not part of that run.

Next: frozen method on independent annotated heads stratified by colour and orientation; compare anatomical inclusion, crown retention, conditional C* differences, angular coverage/error and camera-view repeatability. Do not change R1–R3 until validated.
