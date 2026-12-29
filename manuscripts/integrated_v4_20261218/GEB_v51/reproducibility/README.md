# GEB v51 — internal reproducibility candidate

Scientific lock: main commit `10232e998b77ea3972b320f5407104079ac6911d`. Adopted data: v42 aggregate tables with the v51 compact R2 verification, v51 figure receipts and the active SI sampling-seed summary. Original angle/chroma, legacy foreground mask and direct PCA-axis outline spans. No GrabCut, all-three remeasurement or experimental hierarchical model is adopted. Historical columns retained for provenance, not as current estimates.

## Build and verify

From a full Git checkout with the manifest's pinned commits available:
```sh
python manuscripts/integrated_v4_20261218/GEB_v51/reproducibility/build_candidate.py --repo . --output Cirsium_v51_internal_candidate.zip
unzip Cirsium_v51_internal_candidate.zip -d candidate
python -m pip install -r candidate/requirements-validation.txt
python candidate/validate_aggregates.py
```
All 50 source objects are checked by byte count, SHA-256 and Git blob ID. Source snapshot is selected production entry points, figure scripts, workflow specifications and key upstream modules at the exact historical refs, not a complete standalone dependency closure. The validator checks already computed aggregates; it does not fit the biological models or independently validate the photographs. The internal ZIP is not a public deposit or a substitute for sufficient review data. Keep it within author custody until rights assessment and anonymization are complete.

## Protected replay (existing executions; no new source fit claimed)

| Evidence | Verified execution |
|---|---|
| Legacy-mask direct-axis outline remeasurement | [51772169116](https://github.com/zuizui0223/azami/actions/runs/51772169116) |
| R1 / R2 locked-cohort replay | [52437120076](https://github.com/zuizui0223/azami/actions/runs/52437120076) |
| R3 locked-cohort replay | [52437120025](https://github.com/zuizui0223/azami/actions/runs/52437120025) |
| R2 compact projection and figures | [52455841669](https://github.com/zuizui0223/azami/actions/runs/52455841669) |
| R2 sampling seed sensitivity in SI | [52456547358](https://github.com/zuizui0223/azami/actions/runs/52456547358) |
| v51 document validation | [52505525524](https://github.com/zuizui0223/azami/actions/runs/52505525524) |

The original workflows restore authenticated private inputs under owner credentials. Preserve their historical refs, source hashes and exclusion rules. Do not substitute newer cohorts or models. No full image-to-trait replay, historical exterior-volume result, or complete stand-alone package is certified. Do not export private data, encrypted credentials, or precise locations. See SOURCE_ACCESS.md for access gates and retention.

## Deposit gates

1. Audit licenses on observation-level derived traits, taxonomy/range and climate data, model weights and displayed photos; identify exactly what can be distributed or shared confidentially.
2. Prepare sufficient de-identified analysis inputs and a complete dependency/environment closure. Test actual refits in a clean review environment, including all active SI endpoints, not only primary aggregates.
3. Secure author approval and arrange an archival repository with anonymized reviewer access. Document any necessary restrictions and obtain editorial agreement. Do not publish a DOI or reviewer link before verification.
4. Keep the scientific manuscript and SI unchanged here. Update the actual availability statement only at authorized submission finalization, after the review link exists.
