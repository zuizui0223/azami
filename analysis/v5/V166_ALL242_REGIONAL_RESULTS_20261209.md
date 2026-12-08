# V16.6 — full 242-taxon candidate extension and all-region decomposition (2026-12-09 JST)

Author requested use of all 242 eligible accepted taxa; interrupted to emphasize statistical support. Removed the arbitrary >=40 same-head observation gate, retained five climate axes, original numerical scales, original occupied-region allocation, 32.09923159127022-km Gaussian kernel, original 80-taxon draws, regional representation and R1/R2 eligibility rules. New sparse taxa use independent fixed streams; 24 draws, 499 permutations and taxon bootstraps. No new bandwidth, predictor or estimator chosen by significance. This remains a partially gridded anchor-allocation design, not fully grid-free.

Original 157822 three-domain and 155209 same-head observations from 242 taxa, 7747 allocated regions, 7718 joint-usable regions. The 162 newly included taxa account for 1713 same-head observations; 63 taxa have one usable joint region and 38 have two. All original 7183 center/median values and 16 R1 permutation rows plus 30 R2 reference coefficient/interval rows reproduced to 1e-10 (max errors below 1e-16). All original results, including nulls, retained.

| Endpoint | 80 candidates | 242 candidates |
|---|---|---|
| R1 within joint, fixed labels | .096528, Holm .004 | .107318, Holm .004 |
| R1 among joint, fixed labels | -.003023, Holm .848 | -.010427, Holm .292 |
| R1 within joint, reclassified | .132387, Holm .004 | .126800, Holm .004 |
| R1 among joint, reclassified | -.028539, Holm .090 | -.008509, Holm .400 |
| Endpoint-specific R2 rain/angle | .033255 [-.061262,.124301] | .002478 [-.133824,.135288] |
| Endpoint-specific R2 BIO15/chroma | .150689 [.028746,.262962] | .201762 [.039254,.362626] |

Intervals pointwise, conditional taxon bootstrap. Permutations not spatially calibrated. Actual contributing taxa: fixed-label within R1 114, fixed-label among R1 and endpoint-specific R2 136. R2 pairs/draw 128.9167 -> 474, dyads 7695.333 -> 22751.667. Angle/chroma/outline eligible counts 170064/186436/176047; fixed center union covers 170010/186310/175969, not independent sample sizes. Single-region taxa cannot inform within-taxon slopes.

Separate all-region decomposition uses all 7747 endpoint-usable regional summaries and equal taxon/equal region-within-taxon weights. Exact WLS identity tested; 499 original-style taxon bootstrap draws. All 242 taxa contribute to between-taxon means, 176 to within-taxon angle slopes. Rain/angle between .096578 [.036143,.157441], within .070359 [-.065771,.201446]; BIO15/chroma between .119071 [.010565,.237822], within .072577 [-.019230,.174297]. These are different estimands from the original screened signed-pair R2. Positive between-taxon support is not restoration of original significance. Original V14.3 remains archived. Part I readiness OPEN, no manuscript or Part II changes.

Executed aggregate-only ZIP azami_v166_all242_regional_analysis.zip, 58557 bytes, SHA256 12be8ba030692f8c826257e712f105d7cea6d35a3a984c98e866c8168cb3d2d6, 22 members. Includes 32 R1, 60 R2, 60 within/between results, supporting counts, code, receipts and reference tables. Requires existing authenticated private inputs. No original records or private identifiers, coordinates, keys included.