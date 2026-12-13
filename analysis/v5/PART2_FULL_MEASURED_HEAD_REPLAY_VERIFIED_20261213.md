# Full measured-head source recovered and numerically replayed — 2026-12-13

## Verified sources and execution
The prior opaque-format run 49076110648 was successful (aggregate16660137403, SHA256 d7f04fe2d86ed8a6b5dad38b98d6c761c5d0facff363177e45b61e6ddd3d03ad). Instead of pursuing the two SQLite files, recovered the exact upstream exhaustive source via the authenticated, private Drive archive. All 20 raw chunks independently verified against the original reassembly manifest and byte-compared to the assembled 923684917-byte ZIP. Final SHA256 5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b. Original metadata ZIP recovered separately (artifact8066010557, SHA256 2f216652602a0b3c42b64780d9b31a3ecb2e7fc1300b28b303e8c369b31884ae). No sharing settings changed; no original sources, photos, IDs or raw rows committed or published.

The exact observation CSV in the reconstructed archive is 122107588 bytes, SHA256 b49a093c849928c456d6747ec51772b5a6b78debb2ae5eb5dbe2a91b08f66dd7, identical to the decrypted original measurement input of the prior S2 pipeline. Head source has obs_id, photo_id, annotation_unit_id, all three raw trait values/status fields, bounding boxes and measurement provenance. Full head table contains 1255791 unique annotation units. Original metadata 1122854 photos/665115 observations; all777766 queued photo keys, and all head observation/photo/taxon keys, matched this independent source; all637745 detector-positive photo counts and all406582 observation head counts reproduced. The first local string-join attempt timed out; the numeric-index implementation subsequently completed. No new model or parameter fit.

## Full original numerical replay (not restricted to S2)
For all406582 original observation rows, replayed the original legacy per-trait usability status and numeric nonmissing rule. Counts matched exactly, missing medians matched, and all finite observation medians had maximum absolute error 0 for orientation_angle_degrees, corolla_lab_chroma and shape_aspect_ratio. Total contributing heads per endpoint respectively 863191,1053623,952578. Full original joint measured observations295479;290581 have at least one actually common head; 37072 have an archived-license-eligible common head. Of64316 observations with exactly one contributor for each endpoint,941 have different contributing heads, demonstrating that a per-trait count of one does not prove same-head identity.

| Species | Joint original observations | Actual common-head observations | Archive-eligible common-head observations | Common heads | Archive-eligible common heads |
|---|---:|---:|---:|---:|---:|
| C. arvense |93790|92869|12752|289521|39088|
| C. vulgare |87159|85177|11004|210159|27830|
| total focal |180949|178046|23756|499680|66918|

These broad original measured scopes precede the WCVP/climate-filtered S2 roster. Among original focal one-archived-photo/one-contributor-per-trait/archived-license-eligible records,3658/3700 actually share one head (CA2010/2029, CV1648/1671). Original metadata historical annotation-summary presence flags were read, not validated as stage or sex. No new live observation or image requests.

## Exact deterministic S2 subset bounds
Because the exact S2 observation measurement source is the same byte-verified observation CSV and the earlier verified S2 restrictions select a subset of the corresponding broad joint/eligibility scopes, use lower=max(0,target_n-(broad_n-success_n)), upper=min(target_n,success_n). These are counting bounds conditional on the earlier verified cohort restrictions, not intervals, exact S2 membership, or extrapolated sample proportions. 
| Scope | CA lower–upper | CV lower–upper | combined lower–upper |
|---|---:|---:|---:|
| S2 any actual common head |85531–86452|72655–74637|158186–161089|
| S2 archive-eligible observation with eligible common head |11787–11921|9223–9513|21010–21434|
| S2 one archived photo/one donor per trait/archive eligible with actual same head |1828–1847|1386–1409|3214–3256|

The exact S2 membership and head-count stratification were not reconstructed in the local environment. Prior S2 analysis and all original scope results remain unchanged. Archive-eligible is historical licensing/attribution, not current permission; exact photographed head can now be linked, but actual image pixels, developmental stage and sex still need direct validation. Next scientific gate is a fixed observer-balanced pilot of currently permission-verified head crops, independent morphological labels, ambiguity handling, and evaluation of within-head developmental-state associations on the stated support; no unvalidated classifier or causal evolutionary inference.

## Artifact and reproducibility receipt
Local aggregate-only bundle azami_full_head_replay_verified.zip SHA256 348958b4ff9763b45382826d885672e5dd0abd91bf2aacf838ad576454ef49eb, eight ZIP members verified. It contains both exact executed numerical scripts, source recovery and replay receipts, aggregate summary and subset bounds. Local preparation script SHA256 140162da0fb436e8255cb179b9280b44cce2f6dbf1eb48fcdc821ed81da7e4f0; numeric-index replay script SHA256 4950d2170bf87617112992fa683bf65776739f87aaf13567dd8cf3761b08252d. Replay receipt SHA256 e6bf090d56b39a626742cdfa6cec1884ad9e7c9657d104be194196a2e8de3e36. Recovery receipt SHA256 8cff11b41234169391fecf3e5891e5bd62222ae089b497c3efeb972a13e37d3b. Summary CSV SHA256 ad75dc40221940f44e6599c907bdc1a9299868d046fef662ffff5e5080b73659. Main and manuscript unchanged.
