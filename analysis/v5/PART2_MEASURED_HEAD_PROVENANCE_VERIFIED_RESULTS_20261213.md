# Measured-head provenance inventory — verified outcome (2026-12-13)

Run [49073755901](https://github.com/zuizui0223/azami/actions/runs/49073755901) SUCCESS at 2a4568e6. Actual artifact16658449998 SHA256 962e9d680b9dcbef4f2d1fd065334a6a9e445b496035f3665d43a270094be099; four CRC members pass. Independent aggregate audit 173 checks (roster/scope, inclusion and intersection bounds, schema flags, member accounting). Original 406582 measurement rows, 35 columns, observation ID and original trait medians/counts, but no photo_id, annotation_unit_id or head_id. In the original authorized run all 161089 scan values matched their raw medians, all three usable-head counts were positive integers. No raw head-level identity has been established.

| Species/range | Full S2 | Archive-eligible S2 | One usable head for every trait, eligible | One archived photo and one usable head for every trait, eligible |
|---|---:|---:|---:|---:|
| CA native |45875|7538|1510|1268|
| CA introduced |40577|4383|764|579|
| CV native |30560|4958|982|827|
| CV introduced |44077|4555|769|582|
| Total |161089|21434|4025|3256|

Full S2 one photo 94887, one usable head per trait 30360, both 25699. Archive-eligible one photo 11167, one usable head per trait 4025, both3256 (2.021% of original S2). These are candidates only; three donors may still be different annotation units, one photo may contain multiple heads, no current permission/sex/stage validation. No image/observation requests. The previous exact eligibility selection bias still applies; further restricted sample not representative by design.

The authenticated internal numerical source asset550019482 (705331143 bytes, original SHA256 d2cfc1787796782ceb763a0bea7c0bfa19d385e246eb1270ae8c4c3122348fe5) contains 873 regular members under the bounded filename-extension inventory: one JSON and 872 other-format members. Zero recognized CSV/TSV/gzip-text tables and no nested ZIP by that extension test. This is not proof that none of the opaque members contains a head table. Original archive format/manifest diagnosis is needed before any extraction; no unsupported decoder or invented join.

## Actual upstream archive location verified
Original artifact catalog identifies 8269246732 (run29216617585) as exhaustive detector-positive merged source used for continuous-trait universe, exact original size923684917 bytes and SHA256 5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b. GitHub original artifact list currently empty; old catalog expiration 2026-10-11. Exact legacy source code 73_merge_exhaustive_continuous_shards.py emits exhaustive_continuous_head_level.csv with observation/photo/annotation-unit keys, trait values and usability statuses. This is provenance for the candidate archive, not evidence that the preserved member has been re-opened.

Verified private Drive folder metadata and listing against pinned legacy/v3/reproducibility/durable_archive_manifest.json: all20 exact matching part IDs and reassembly-manifest ID present, each private (shared=false). Parts 00–18 each 47186074 bytes, part19 27152591 bytes; combined wrapped files923687997 bytes. This is provider metadata verification only, not downloaded raw byte/hash verification. Existing verifier defines exact reconstruction by concatenating the sole raw member of each part in numerical order and checking all raw chunk SHA256 and final source SHA256. No change to Drive sharing, no private raw data moved into chat or new public destination. Need authenticated private file access for the 20 part ZIPs in the original analysis environment. Current connected Drive metadata access does not by itself establish that the GitHub runner has authenticated access. No credential inference or public-link workaround. Preserve all existing S2 results.