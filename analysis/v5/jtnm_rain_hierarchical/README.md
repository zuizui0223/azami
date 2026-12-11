# Part II continuous precipitation interaction
The validated solver and source adapter now live in this directory. See [model checkpoint](../../../docs/JTNM_PART2_RAIN_HIERARCHICAL_MODEL_CHECKPOINT_20261211.md) and [input adapter checkpoint](../../../docs/JTNM_PART2_RAIN_AUTHORIZED_RUNNER_CHECKPOINT_20261211.md).

## GitHub Actions
`JTNM Part II rain interaction — synthetic validation` executes both source-free tests on pushes affecting this directory. It uses no original source access, secrets, private data retrieval, or data restoration. It publishes only explicitly synthetic receipts. A successful validation run is not an empirical fit.

## Empirical execution inside the authorized data environment
The original authenticated S2 loader must already have supplied an approved local canonical CSV/Parquet. No protected source retrieval is implemented in this module. A prior access refusal must not be bypassed. Run from an already authorized job/environment (after approval and original-source verification, not in the synthetic CI job):

```sh
OPENBLAS_NUM_THREADS=1 python analysis/v5/jtnm_rain_hierarchical/run_authorized.py --input AUTHORIZED_S2.parquet --expected-input-sha256 VERIFIED_INPUT_SHA256 --output posterior.json
```

Canonical columns: observation_id,species,range,latitude,longitude,BIO12,BIO15,BIO01,BIO04,RSDS,chroma,angle,outline. Original counts CA 45875/40577 and CV 30560/44077; original physical units, complete measurements, unique original observation IDs. The two reference CSVs are previously exported PR258 aggregates, not private observation data. No new data export, and publish only results explicitly approved for disclosure. File digest and archived marginal-moment replay are necessary QC, not proof of original row identity.

The model uses a geographic block random intercept, range-specific climate slopes, product and quadratic terms, not observer random effects or a full fine-resolution spatial process. Local 2D support is not exact five-axis matching. No causal inference.

Status: solver and adapter synthetic validation; empirical input not available. Do not label synthetic receipts as biological results. No Part I, main or manuscript changes.
