# 2026-12-29 — independent validity and flowering-state audit

## Completed, no main adoption

Separating organ detection validity from viewpoint reduces the directional selection induced by the strict rotation/view gate. The primary candidate for comparability with the existing all-stage head phenotype is validity-only; flowering-only is a distinct biological target (open flowers). Neither score determines whether the projected axis is resolvable. Preserve continuous view/coherence scores as uncertainty information, not a gravity correction. Main v51 R1–R3 remain unchanged.

## Frozen sources

- 447 prior reference crops repurposed as development: 294 unequivocal stage labels (151 flowering incl. frontal, 59 buds, 45 senescent, 39 definite nonhead), 153 ambiguous omitted. Two class-balanced logistic axes, frozen rotation-averaged ResNet18 features, C=.01, threshold .5. No view, angle, climate or R2 result target. Model SHA df031a080c14a82c35a905ab3d2fef0e801fbfbb79f5b7404250defdd6df7cb8; frozen commit 78ad2a20ec557b1b91ed09e2bccb6d68a57c4ef9.
- [Fresh blinded panel](https://github.com/zuizui0223/azami/actions/runs/52472487377), 360 unique observations/photos from 173 taxa, all ready, excludes former 447 observations/photos and previous reference manifests. Fixed archived-angle strata 100 up, 100 lateral, 160 down; archived angle is NOT truth. No replacement. All 360 crops annotated by one blinded AI visual assessor; 52 image-plane reference axes (46 taxa), 308 nonreferences, 53 definite vegetative/nonhead. Reference-label SHA 7d7554000c1abfbd69884dd6ece3c941dc702aa437802df8bb2ad3bf1c8bb02f. True reference directions 32 up, 8 lateral, 12 down. This stratified challenge panel is not representative of the whole native photo population and its errors cannot be compared directly to the earlier panel as if the samples were identical.
- [Production validity replay](https://github.com/zuizui0223/azami/actions/runs/52472913519), 11,790/11,790 heads scored, 16/16 shards complete; aggregate artifact 18123904136 (SHA256 229ca868b1e6e50c78271db76936cc65cee9a54a0822580cf4d1bc01cccb8ed4). Original rotation-axis predictions unchanged.
- [Independent matched precision score](https://github.com/zuizui0223/azami/actions/runs/52473737055), 360 matched, artifact 18124447225 (SHA256 9e585c5b2a423adcd562e1fdd727a18c2ee0ee7e57d8b7f1103366bb038137d2). Local exact-crop validity inference reproduced production gate counts.

## Independent image-reference result

| Method | Reference kept (of 52) | Median angle error (deg) | MAE (deg) | Definite nonhead accepted (of 53) | Production observations (of 3020) |
|---|---:|---:|---:|---:|---:|
| legacy_replay | 46 | 48.49 | 52.69 | 28 | 2978 |
| pose | 52 | 9.14 | 18.12 | 53 | 3020 |
| view_gate | 35 | 7.82 | 9.85 | 16 | 2290 |
| tta_pose | 52 | 8.55 | 15.03 | 53 | 3020 |
| tta_gate | 27 | 5.61 | 9.83 | 0 | 1658 |
| validity_only | 52 | 8.55 | 15.03 | 9 | 2909 |
| flowering_only | 47 | 7.51 | 14.30 | 0 | 2106 |

Paired taxon-equal change in MAE, validity-only vs legacy: -38.61 degrees (95% taxon bootstrap interval -52.81, -24.25), same 46 references across 42 taxa. Flowering-only: -35.97 degrees (interval -51.19, -20.88), 41 common refs, 37 taxa. Both new gates retained all 12 reference downward heads; strict gate kept 6. 110 strict nonrefs were retained by flowering-only and 243 by validity-only; many are real heads but nonreferenceable, so this is not a nonhead false positive count. Definite nonhead: 0/53 flowering-only, 9/53 validity-only, 28/53 legacy. Uncertainty remains on views with no axis landmark, and one >90-degree error remains with both new gates. No physical-camera attitude metadata in the archived copies. No claim of 3D/physical roll correction or human ground truth.

## Production and exploratory climate diagnostic

Archived angle strata (not measured truth): validity-only 1258/1289 up, 1265/1315 lateral, 386/416 down. Flowering-only 905/1289, 933/1315, 268/416. Strict view gate 774/1289, 694/1315, 190/416. Validity-only retains 240/241 taxa, 1734/1773 taxon-cell supports; flowering-only 228/241, 1365/1773. 

Within-taxon exploratory 1-degree analysis uses identical 2868 observation rows before collapse, 1580 cells across 140 taxa, all five climate predictors, equal taxon weights, taxon-cluster SE. Legacy / ungated ensemble / validity-only: annual rainfall beta +0.109 / +0.063 / +0.086; radiation beta -0.008 / -0.071 / -0.075. Validity-only conditional 95% CI rainfall [-0.0034,0.1763], radiation [-0.1404,-0.0105]. These are NOT the locked R2 covariance/24-rarefaction estimates. Changing gates also changes ecological analysis support; the smaller all-gate common cohort gives less resolved comparisons. Do not select a gate by significance.

## Next

Predeclare which biological target is intended (all-stage capitulum orientation primary for existing historical comparability, open-flower sensitivity), quantify direction-specific uncertainty or multiphoto repeated measurements without treating frontal/occluded axes as known, and restore exact 63-taxon/7112-cell/153527-observation R2 cohort with original 24 rarefactions, spatial/section covariance and unchanged covariates. Audit compute cost for all original archived detections or deterministic union of exact rarefaction draws before execution; never label this 3020-observation pilot as full R2. Human expert labels and calibrated multi-view physical gravity measurements remain a separate validation requirement. No main change.

## Pooled receipts
```json
{
  "fresh": {
    "n": 360,
    "n_ref": 52,
    "ref_taxa": 46,
    "n_taxa": 173,
    "label_source": "single blinded AI visual assessor; not independent human reference; approximate image-plane axes only",
    "label_sha256": "7d7554000c1abfbd69884dd6ece3c941dc702aa437802df8bb2ad3bf1c8bb02f",
    "view_counts": {
      "blurred": 54,
      "bud": 54,
      "senescent": 51,
      "vegetative": 49,
      "side": 48,
      "multiple": 43,
      "frontal": 27,
      "truncated": 24,
      "not_head": 4,
      "oblique": 4,
      "uncertain": 2
    },
    "method_stats": {
      "legacy_replay": {
        "n": 360,
        "ref_n": 52,
        "ref_accepted": 46,
        "reference_retention": 0.8846153846153846,
        "retention_ci95": [
          0.7702833565509827,
          0.9460303079691258
        ],
        "nonref_n": 308,
        "nonref_accepted": 221,
        "nonref_acceptance": 0.7175324675324676,
        "nonref_ci95": [
          0.664813624961073,
          0.764891907160135
        ],
        "strict_reference_fraction_of_accepted": 0.17228464419475656,
        "median_absolute_error": 48.48786126296267,
        "mean_absolute_error": 52.68943354789996,
        "p90_absolute_error": 111.00764452947301,
        "median_signed_error": 18.92633979060883,
        "error_gt90": 8,
        "error_le15": 13,
        "mean_abs_error_taxon_equal": 53.71901152081612
      },
      "pose": {
        "n": 360,
        "ref_n": 52,
        "ref_accepted": 52,
        "reference_retention": 1,
        "retention_ci95": [
          0.9312077638761411,
          1
        ],
        "nonref_n": 308,
        "nonref_accepted": 308,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.9876813723382984,
          0.9999999999999998
        ],
        "strict_reference_fraction_of_accepted": 0.14444444444444443,
        "median_absolute_error": 9.137450204839691,
        "mean_absolute_error": 18.116363949336627,
        "p90_absolute_error": 45.91587987516529,
        "median_signed_error": 5.600875995093414,
        "error_gt90": 3,
        "error_le15": 35,
        "mean_abs_error_taxon_equal": 18.147459811153855
      },
      "view_gate": {
        "n": 360,
        "ref_n": 52,
        "ref_accepted": 35,
        "reference_retention": 0.6730769230769231,
        "retention_ci95": [
          0.5375618936197433,
          0.7847792554143056
        ],
        "nonref_n": 308,
        "nonref_accepted": 109,
        "nonref_acceptance": 0.3538961038961039,
        "nonref_ci95": [
          0.30259281049655956,
          0.4087989962877037
        ],
        "strict_reference_fraction_of_accepted": 0.24305555555555555,
        "median_absolute_error": 7.822816891777508,
        "mean_absolute_error": 9.848890022533512,
        "p90_absolute_error": 19.785993724632824,
        "median_signed_error": 3.893686753808299,
        "error_gt90": 0,
        "error_le15": 28,
        "mean_abs_error_taxon_equal": 9.25243170630273
      },
      "tta_pose": {
        "n": 360,
        "ref_n": 52,
        "ref_accepted": 52,
        "reference_retention": 1,
        "retention_ci95": [
          0.9312077638761411,
          1
        ],
        "nonref_n": 308,
        "nonref_accepted": 308,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.9876813723382984,
          0.9999999999999998
        ],
        "strict_reference_fraction_of_accepted": 0.14444444444444443,
        "median_absolute_error": 8.546743530143955,
        "mean_absolute_error": 15.025573909618563,
        "p90_absolute_error": 37.18687640907379,
        "median_signed_error": 0.47301251127885235,
        "error_gt90": 1,
        "error_le15": 38,
        "mean_abs_error_taxon_equal": 15.163928574949411
      },
      "tta_gate": {
        "n": 360,
        "ref_n": 52,
        "ref_accepted": 27,
        "reference_retention": 0.5192307692307693,
        "retention_ci95": [
          0.38685682768056384,
          0.6489588555454414
        ],
        "nonref_n": 308,
        "nonref_accepted": 55,
        "nonref_acceptance": 0.17857142857142858,
        "nonref_ci95": [
          0.1398388375504009,
          0.22522313737497848
        ],
        "strict_reference_fraction_of_accepted": 0.32926829268292684,
        "median_absolute_error": 5.613238662857796,
        "mean_absolute_error": 9.828916942307593,
        "p90_absolute_error": 20.07170236435936,
        "median_signed_error": 1.248205750437387,
        "error_gt90": 0,
        "error_le15": 24,
        "mean_abs_error_taxon_equal": 9.584990532030545
      },
      "validity_only": {
        "n": 360,
        "ref_n": 52,
        "ref_accepted": 52,
        "reference_retention": 1,
        "retention_ci95": [
          0.9312077638761411,
          1
        ],
        "nonref_n": 308,
        "nonref_accepted": 243,
        "nonref_acceptance": 0.788961038961039,
        "nonref_ci95": [
          0.73997301949876,
          0.830829851527919
        ],
        "strict_reference_fraction_of_accepted": 0.17627118644067796,
        "median_absolute_error": 8.546743530143955,
        "mean_absolute_error": 15.025573909618563,
        "p90_absolute_error": 37.18687640907379,
        "median_signed_error": 0.47301251127885235,
        "error_gt90": 1,
        "error_le15": 38,
        "mean_abs_error_taxon_equal": 15.163928574949411
      },
      "flowering_only": {
        "n": 360,
        "ref_n": 52,
        "ref_accepted": 47,
        "reference_retention": 0.9038461538461539,
        "retention_ci95": [
          0.7939036987986873,
          0.9582256489474265
        ],
        "nonref_n": 308,
        "nonref_accepted": 110,
        "nonref_acceptance": 0.35714285714285715,
        "nonref_ci95": [
          0.30569219914531104,
          0.4121131230437464
        ],
        "strict_reference_fraction_of_accepted": 0.29936305732484075,
        "median_absolute_error": 7.512830129991279,
        "mean_absolute_error": 14.296697331548872,
        "p90_absolute_error": 35.33387493777908,
        "median_signed_error": 0.4527782550312045,
        "error_gt90": 1,
        "error_le15": 34,
        "mean_abs_error_taxon_equal": 14.25892697425664
      }
    },
    "paired": {
      "pose": {
        "n_common": 46,
        "n_taxa": 42,
        "median_abs_a": 48.48786126296267,
        "median_abs_b": 9.648231679577634,
        "mean_abs_a": 52.68943354789996,
        "mean_abs_b": 19.029541913429924,
        "mean_change_photo_equal": -33.659891634470036,
        "mean_change_taxon_equal": -34.94377518553655,
        "cluster_bootstrap_ci95": [
          -48.62477476221011,
          -21.73641158814497
        ],
        "n_improved": 37,
        "n_worse": 9
      },
      "view_gate": {
        "n_common": 32,
        "n_taxa": 29,
        "median_abs_a": 43.377954530893824,
        "median_abs_b": 7.989675334493044,
        "mean_abs_a": 48.07514870393689,
        "mean_abs_b": 9.891893443684161,
        "mean_change_photo_equal": -38.183255260252736,
        "mean_change_taxon_equal": -40.94350170101395,
        "cluster_bootstrap_ci95": [
          -57.03309440289651,
          -26.185086909298285
        ],
        "n_improved": 26,
        "n_worse": 6
      },
      "tta_pose": {
        "n_common": 46,
        "n_taxa": 42,
        "median_abs_a": 48.48786126296267,
        "median_abs_b": 7.554296873516944,
        "mean_abs_a": 52.68943354789996,
        "mean_abs_b": 15.115134600012638,
        "mean_change_photo_equal": -37.57429894788732,
        "mean_change_taxon_equal": -38.609774688312164,
        "cluster_bootstrap_ci95": [
          -52.805079489401024,
          -24.248292686952688
        ],
        "n_improved": 38,
        "n_worse": 8
      },
      "tta_gate": {
        "n_common": 25,
        "n_taxa": 23,
        "median_abs_a": 45.592773306101236,
        "median_abs_b": 5.613238662857796,
        "mean_abs_a": 50.25483699516837,
        "mean_abs_b": 10.306938638999446,
        "mean_change_photo_equal": -39.94789835616892,
        "mean_change_taxon_equal": -41.24149792595444,
        "cluster_bootstrap_ci95": [
          -60.505943629280836,
          -23.69144016451312
        ],
        "n_improved": 21,
        "n_worse": 4
      },
      "validity_only": {
        "n_common": 46,
        "n_taxa": 42,
        "median_abs_a": 48.48786126296267,
        "median_abs_b": 7.554296873516944,
        "mean_abs_a": 52.68943354789996,
        "mean_abs_b": 15.115134600012638,
        "mean_change_photo_equal": -37.57429894788732,
        "mean_change_taxon_equal": -38.609774688312164,
        "cluster_bootstrap_ci95": [
          -52.805079489401024,
          -24.248292686952688
        ],
        "n_improved": 38,
        "n_worse": 8
      },
      "flowering_only": {
        "n_common": 41,
        "n_taxa": 37,
        "median_abs_a": 45.592773306101236,
        "median_abs_b": 7.099967025015928,
        "mean_abs_a": 49.360735429096735,
        "mean_abs_b": 14.29051519227349,
        "mean_change_photo_equal": -35.070220236823246,
        "mean_change_taxon_equal": -35.974913919352616,
        "cluster_bootstrap_ci95": [
          -51.19333773888817,
          -20.876720254828495
        ],
        "n_improved": 33,
        "n_worse": 8
      }
    },
    "definite_no_head": {
      "legacy_replay": {
        "n": 53,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 53,
        "nonref_accepted": 28,
        "nonref_acceptance": 0.5283018867924528,
        "nonref_ci95": [
          0.3966008127870664,
          0.656177565218035
        ],
        "strict_reference_fraction_of_accepted": 0,
        "median_absolute_error": null,
        "mean_absolute_error": null,
        "p90_absolute_error": null,
        "median_signed_error": null,
        "error_gt90": 0,
        "error_le15": 0,
        "mean_abs_error_taxon_equal": null
      },
      "pose": {
        "n": 53,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 53,
        "nonref_accepted": 53,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.9324180114234616,
          0.9999999999999999
        ],
        "strict_reference_fraction_of_accepted": 0,
        "median_absolute_error": null,
        "mean_absolute_error": null,
        "p90_absolute_error": null,
        "median_signed_error": null,
        "error_gt90": 0,
        "error_le15": 0,
        "mean_abs_error_taxon_equal": null
      },
      "view_gate": {
        "n": 53,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 53,
        "nonref_accepted": 16,
        "nonref_acceptance": 0.3018867924528302,
        "nonref_ci95": [
          0.19518302727579145,
          0.4353683266884973
        ],
        "strict_reference_fraction_of_accepted": 0,
        "median_absolute_error": null,
        "mean_absolute_error": null,
        "p90_absolute_error": null,
        "median_signed_error": null,
        "error_gt90": 0,
        "error_le15": 0,
        "mean_abs_error_taxon_equal": null
      },
      "tta_pose": {
        "n": 53,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 53,
        "nonref_accepted": 53,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.9324180114234616,
          0.9999999999999999
        ],
        "strict_reference_fraction_of_accepted": 0,
        "median_absolute_error": null,
        "mean_absolute_error": null,
        "p90_absolute_error": null,
        "median_signed_error": null,
        "error_gt90": 0,
        "error_le15": 0,
        "mean_abs_error_taxon_equal": null
      },
      "tta_gate": {
        "n": 53,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 53,
        "nonref_accepted": 0,
        "nonref_acceptance": 0,
        "nonref_ci95": [
          0,
          0.0675819885765384
        ],
        "strict_reference_fraction_of_accepted": null,
        "median_absolute_error": null,
        "mean_absolute_error": null,
        "p90_absolute_error": null,
        "median_signed_error": null,
        "error_gt90": 0,
        "error_le15": 0,
        "mean_abs_error_taxon_equal": null
      },
      "validity_only": {
        "n": 53,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 53,
        "nonref_accepted": 9,
        "nonref_acceptance": 0.16981132075471697,
        "nonref_ci95": [
          0.09199945379619132,
          0.29225280281095667
        ],
        "strict_reference_fraction_of_accepted": 0,
        "median_absolute_error": null,
        "mean_absolute_error": null,
        "p90_absolute_error": null,
        "median_signed_error": null,
        "error_gt90": 0,
        "error_le15": 0,
        "mean_abs_error_taxon_equal": null
      },
      "flowering_only": {
        "n": 53,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 53,
        "nonref_accepted": 0,
        "nonref_acceptance": 0,
        "nonref_ci95": [
          0,
          0.0675819885765384
        ],
        "strict_reference_fraction_of_accepted": null,
        "median_absolute_error": null,
        "mean_absolute_error": null,
        "p90_absolute_error": null,
        "median_signed_error": null,
        "error_gt90": 0,
        "error_le15": 0,
        "mean_abs_error_taxon_equal": null
      }
    }
  },
  "directions": {
    "up": {
      "legacy_replay": {
        "n": 32,
        "accepted": 28,
        "median_absolute_error": 57.39781698127445,
        "median_signed_error": 57.39781698127445
      },
      "pose": {
        "n": 32,
        "accepted": 32,
        "median_absolute_error": 7.817060956348723,
        "median_signed_error": 5.152947149794484
      },
      "view_gate": {
        "n": 32,
        "accepted": 20,
        "median_absolute_error": 6.139810496433569,
        "median_signed_error": 3.8682025651630823
      },
      "tta_pose": {
        "n": 32,
        "accepted": 32,
        "median_absolute_error": 7.554296873516944,
        "median_signed_error": 2.694040402212207
      },
      "tta_gate": {
        "n": 32,
        "accepted": 18,
        "median_absolute_error": 5.506416966793882,
        "median_signed_error": 4.4353175797515405
      },
      "validity_only": {
        "n": 32,
        "accepted": 32,
        "median_absolute_error": 7.554296873516944,
        "median_signed_error": 2.694040402212207
      },
      "flowering_only": {
        "n": 32,
        "accepted": 28,
        "median_absolute_error": 6.651676067643155,
        "median_signed_error": 1.1124998381476494
      }
    },
    "lateral": {
      "legacy_replay": {
        "n": 8,
        "accepted": 7,
        "median_absolute_error": 57.828953182726096,
        "median_signed_error": -22.982510972013444
      },
      "pose": {
        "n": 8,
        "accepted": 8,
        "median_absolute_error": 14.436672936418312,
        "median_signed_error": 12.999056314903044
      },
      "view_gate": {
        "n": 8,
        "accepted": 7,
        "median_absolute_error": 13.190215192212449,
        "median_signed_error": 10.314981949181913
      },
      "tta_pose": {
        "n": 8,
        "accepted": 8,
        "median_absolute_error": 15.434945191478747,
        "median_signed_error": -1.5476510272833792
      },
      "tta_gate": {
        "n": 8,
        "accepted": 3,
        "median_absolute_error": 14.708194441422847,
        "median_signed_error": -7.099967025015928
      },
      "validity_only": {
        "n": 8,
        "accepted": 8,
        "median_absolute_error": 15.434945191478747,
        "median_signed_error": -1.5476510272833792
      },
      "flowering_only": {
        "n": 8,
        "accepted": 7,
        "median_absolute_error": 16.161695941534646,
        "median_signed_error": 4.00466497044917
      }
    },
    "down": {
      "legacy_replay": {
        "n": 12,
        "accepted": 11,
        "median_absolute_error": 15.100253396611947,
        "median_signed_error": -7.873111987942707
      },
      "pose": {
        "n": 12,
        "accepted": 12,
        "median_absolute_error": 12.148175955222506,
        "median_signed_error": 3.120417353887433
      },
      "view_gate": {
        "n": 12,
        "accepted": 8,
        "median_absolute_error": 9.963201562446336,
        "median_signed_error": 4.183074935922349
      },
      "tta_pose": {
        "n": 12,
        "accepted": 12,
        "median_absolute_error": 5.5441657715026835,
        "median_signed_error": -5.5441657715026835
      },
      "tta_gate": {
        "n": 12,
        "accepted": 6,
        "median_absolute_error": 5.42288499133538,
        "median_signed_error": -2.4028190887604666
      },
      "validity_only": {
        "n": 12,
        "accepted": 12,
        "median_absolute_error": 5.5441657715026835,
        "median_signed_error": -5.5441657715026835
      },
      "flowering_only": {
        "n": 12,
        "accepted": 12,
        "median_absolute_error": 5.5441657715026835,
        "median_signed_error": -5.5441657715026835
      }
    }
  },
  "production": {
    "n_heads": 11790,
    "n_photos": 6759,
    "n_observations": 3020,
    "n_taxa": 241,
    "model_sha": "df031a080c14a82c35a905ab3d2fef0e801fbfbb79f5b7404250defdd6df7cb8",
    "head_statuses": {
      "measured": 11790
    },
    "methods": {
      "legacy_replay": {
        "n": 2978,
        "n_heads": 8600,
        "n_taxa": 241,
        "n_cells": 1758,
        "median_difference": 0,
        "median_abs_difference": 0.17557620396867613
      },
      "pose": {
        "n": 3020,
        "n_heads": 11790,
        "n_taxa": 241,
        "n_cells": 1773,
        "median_difference": -2.90500395908132,
        "median_abs_difference": 32.92289317900095
      },
      "view_gate": {
        "n": 2290,
        "n_heads": 5206,
        "n_taxa": 232,
        "n_cells": 1415,
        "median_difference": -11.817529606798566,
        "median_abs_difference": 34.408196707728955
      },
      "tta_pose": {
        "n": 3020,
        "n_heads": 11790,
        "n_taxa": 241,
        "n_cells": 1773,
        "median_difference": -11.254747514775495,
        "median_abs_difference": 30.901372040804638
      },
      "tta_gate": {
        "n": 1658,
        "n_heads": 3071,
        "n_taxa": 221,
        "n_cells": 1102,
        "median_difference": -18.148356495868818,
        "median_abs_difference": 31.801773382423264
      },
      "validity_only": {
        "n": 2909,
        "n_heads": 10109,
        "n_taxa": 240,
        "n_cells": 1734,
        "median_difference": -13.322635810094198,
        "median_abs_difference": 31.01381048594847
      },
      "flowering_only": {
        "n": 2106,
        "n_heads": 5118,
        "n_taxa": 228,
        "n_cells": 1365,
        "median_difference": -15.40386972972641,
        "median_abs_difference": 31.548983592982147
      }
    },
    "by_archived_direction": {
      "up": {
        "n": 1289,
        "retained": {
          "legacy_replay": 1275,
          "pose": 1289,
          "view_gate": 978,
          "tta_pose": 1289,
          "tta_gate": 774,
          "validity_only": 1258,
          "flowering_only": 905
        }
      },
      "lateral": {
        "n": 1315,
        "retained": {
          "legacy_replay": 1296,
          "pose": 1315,
          "view_gate": 1015,
          "tta_pose": 1315,
          "tta_gate": 694,
          "validity_only": 1265,
          "flowering_only": 933
        }
      },
      "down": {
        "n": 416,
        "retained": {
          "legacy_replay": 407,
          "pose": 416,
          "view_gate": 297,
          "tta_pose": 416,
          "tta_gate": 190,
          "validity_only": 386,
          "flowering_only": 268
        }
      }
    },
    "climate_balance": {
      "legacy_replay": {
        "chelsa_bio12": 0.0003094849688691997,
        "chelsa_bio01": 0.0005016797466141447,
        "chelsa_rsds_mean": -0.0027391946001198817,
        "chelsa_bio04": 0.000524860975661843,
        "chelsa_bio15": -0.000980801327966486
      },
      "pose": {
        "chelsa_bio12": 0,
        "chelsa_bio01": 0,
        "chelsa_rsds_mean": 0,
        "chelsa_bio04": 0,
        "chelsa_bio15": 0
      },
      "view_gate": {
        "chelsa_bio12": 0.006535117162770199,
        "chelsa_bio01": 0.008114824072334282,
        "chelsa_rsds_mean": -0.006484115853266572,
        "chelsa_bio04": -0.003595749478478372,
        "chelsa_bio15": -0.01738123999988033
      },
      "tta_pose": {
        "chelsa_bio12": 0,
        "chelsa_bio01": 0,
        "chelsa_rsds_mean": 0,
        "chelsa_bio04": 0,
        "chelsa_bio15": 0
      },
      "tta_gate": {
        "chelsa_bio12": -0.021468534974755524,
        "chelsa_bio01": 0.08556560404309375,
        "chelsa_rsds_mean": 0.013558927629806906,
        "chelsa_bio04": -0.023718387913636788,
        "chelsa_bio15": -0.011669539506504933
      },
      "validity_only": {
        "chelsa_bio12": 0.004348458722864774,
        "chelsa_bio01": 0.004253982021218255,
        "chelsa_rsds_mean": -0.0023157850777883746,
        "chelsa_bio04": -0.007831701598966475,
        "chelsa_bio15": 0.009543009977424811
      },
      "flowering_only": {
        "chelsa_bio12": 0.020916510834218888,
        "chelsa_bio01": 0.10454237306354809,
        "chelsa_rsds_mean": -0.0448778598547796,
        "chelsa_bio04": -0.01546208797054788,
        "chelsa_bio15": 0.003770631434522154
      }
    },
    "matched_sample_diagnostic": {
      "primary_validity_vs_legacy": {
        "n_observations_before_cell_collapse": 2868,
        "n_cells": 1580,
        "n_taxa": 140,
        "method_results": {
          "legacy_replay": {
            "chelsa_bio12": {
              "beta": 0.10905025888568162,
              "ci95": [
                0.0057984137269420505,
                0.21230210404442118
              ],
              "deg_per_climate_sd": 3.7305985477354318
            },
            "chelsa_bio01": {
              "beta": -0.0062147766812145995,
              "ci95": [
                -0.07345297604026678,
                0.06102342267783758
              ],
              "deg_per_climate_sd": -0.2126068942738053
            },
            "chelsa_rsds_mean": {
              "beta": -0.00789948426881135,
              "ci95": [
                -0.07530242768047034,
                0.059503459142847645
              ],
              "deg_per_climate_sd": -0.27024057386218564
            },
            "chelsa_bio04": {
              "beta": -0.02251642833314603,
              "ci95": [
                -0.08158805976775564,
                0.03655520310146358
              ],
              "deg_per_climate_sd": -0.7702847815141936
            },
            "chelsa_bio15": {
              "beta": -0.04327145576891515,
              "ci95": [
                -0.10389009644735377,
                0.017347184909523472
              ],
              "deg_per_climate_sd": -1.4803122129140447
            }
          },
          "tta_pose": {
            "chelsa_bio12": {
              "beta": 0.06298966540402763,
              "ci95": [
                -0.03585274030204151,
                0.1618320711100968
              ],
              "deg_per_climate_sd": 1.913630743695833
            },
            "chelsa_bio01": {
              "beta": 0.008544053229917074,
              "ci95": [
                -0.06004381483832374,
                0.07713192129815788
              ],
              "deg_per_climate_sd": 0.2595689758259543
            },
            "chelsa_rsds_mean": {
              "beta": -0.07054018802339809,
              "ci95": [
                -0.14282645017010998,
                0.0017460741233138038
              ],
              "deg_per_climate_sd": -2.1430161853031198
            },
            "chelsa_bio04": {
              "beta": 0.006801198357962593,
              "ci95": [
                -0.06864629787513955,
                0.08224869459106475
              ],
              "deg_per_climate_sd": 0.20662091453082465
            },
            "chelsa_bio15": {
              "beta": 0.02218717504139735,
              "ci95": [
                -0.05174880444068419,
                0.09612315452347889
              ],
              "deg_per_climate_sd": 0.6740480363349258
            }
          },
          "validity_only": {
            "chelsa_bio12": {
              "beta": 0.08645379540945924,
              "ci95": [
                -0.003363521882225065,
                0.17627111270114354
              ],
              "deg_per_climate_sd": 2.706123262522065
            },
            "chelsa_bio01": {
              "beta": 0.015417973696180542,
              "ci95": [
                -0.054349609546799946,
                0.08518555693916104
              ],
              "deg_per_climate_sd": 0.48260388202253984
            },
            "chelsa_rsds_mean": {
              "beta": -0.07545324706389717,
              "ci95": [
                -0.14039234052896493,
                -0.010514153598829415
              ],
              "deg_per_climate_sd": -2.3617908981945757
            },
            "chelsa_bio04": {
              "beta": 0.008837570651932077,
              "ci95": [
                -0.06200054852773479,
                0.07967568983159895
              ],
              "deg_per_climate_sd": 0.2766281736054238
            },
            "chelsa_bio15": {
              "beta": 0.017993019356674602,
              "ci95": [
                -0.05397312124623714,
                0.08995915995958635
              ],
              "deg_per_climate_sd": 0.5632063695237078
            }
          }
        }
      },
      "all_gates": {
        "n_observations_before_cell_collapse": 1368,
        "n_cells": 806,
        "n_taxa": 111,
        "method_results": {
          "legacy_replay": {
            "chelsa_bio12": {
              "beta": 0.00867447876882529,
              "ci95": [
                -0.07822739284127365,
                0.09557635037892424
              ],
              "deg_per_climate_sd": 0.29008667875687777
            },
            "chelsa_bio01": {
              "beta": -0.06297215193462538,
              "ci95": [
                -0.15779345235167383,
                0.03184914848242307
              ],
              "deg_per_climate_sd": -2.1058766636837096
            },
            "chelsa_rsds_mean": {
              "beta": 0.042000688959551946,
              "ci95": [
                -0.05144316554062242,
                0.1354445434597263
              ],
              "deg_per_climate_sd": 1.4045616676778196
            },
            "chelsa_bio04": {
              "beta": -0.11151886434165074,
              "ci95": [
                -0.19696262109908924,
                -0.026075107584212234
              ],
              "deg_per_climate_sd": -3.7293464930561098
            },
            "chelsa_bio15": {
              "beta": -0.005057198228793032,
              "ci95": [
                -0.10748727140091799,
                0.09737287494333194
              ],
              "deg_per_climate_sd": -0.16911976812693294
            }
          },
          "tta_pose": {
            "chelsa_bio12": {
              "beta": 0.06149806573219613,
              "ci95": [
                -0.05106651589458207,
                0.1740626473589743
              ],
              "deg_per_climate_sd": 1.5087720487125997
            },
            "chelsa_bio01": {
              "beta": -0.012100111287238879,
              "ci95": [
                -0.11282838089695037,
                0.0886281583224726
              ],
              "deg_per_climate_sd": -0.2968599008625423
            },
            "chelsa_rsds_mean": {
              "beta": -0.006968620415448284,
              "ci95": [
                -0.10746227266916769,
                0.09352503183827113
              ],
              "deg_per_climate_sd": -0.17096569746927703
            },
            "chelsa_bio04": {
              "beta": -0.02799340146009525,
              "ci95": [
                -0.12079749112295483,
                0.06481068820276432
              ],
              "deg_per_climate_sd": -0.6867803266415666
            },
            "chelsa_bio15": {
              "beta": -0.0026340913531193335,
              "ci95": [
                -0.10198150663895544,
                0.09671332393271678
              ],
              "deg_per_climate_sd": -0.06462387654025617
            }
          },
          "validity_only": {
            "chelsa_bio12": {
              "beta": 0.10051456831784013,
              "ci95": [
                -0.025185950969663876,
                0.22621508760534415
              ],
              "deg_per_climate_sd": 2.46279228583424
            },
            "chelsa_bio01": {
              "beta": 0.020306820731535582,
              "ci95": [
                -0.08062467846815219,
                0.12123831993122336
              ],
              "deg_per_climate_sd": 0.4975545563634303
            },
            "chelsa_rsds_mean": {
              "beta": 0.007889407990832134,
              "ci95": [
                -0.0881921313448679,
                0.10397094732653218
              ],
              "deg_per_climate_sd": 0.19330504487847266
            },
            "chelsa_bio04": {
              "beta": -0.01987958866940046,
              "ci95": [
                -0.11264697431071462,
                0.07288779697191371
              ],
              "deg_per_climate_sd": -0.4870865829691628
            },
            "chelsa_bio15": {
              "beta": -0.005897055677065652,
              "ci95": [
                -0.10669164753435281,
                0.09489753618022151
              ],
              "deg_per_climate_sd": -0.1444887390322165
            }
          },
          "flowering_only": {
            "chelsa_bio12": {
              "beta": 0.12204511128821849,
              "ci95": [
                0.015763969565722985,
                0.228326253010714
              ],
              "deg_per_climate_sd": 3.256803750023989
            },
            "chelsa_bio01": {
              "beta": 0.024494654987879016,
              "ci95": [
                -0.0666159802103471,
                0.11560529018610514
              ],
              "deg_per_climate_sd": 0.6536458804292075
            },
            "chelsa_rsds_mean": {
              "beta": 0.012722721268067321,
              "ci95": [
                -0.0795812426064614,
                0.10502668514259605
              ],
              "deg_per_climate_sd": 0.33950893975997826
            },
            "chelsa_bio04": {
              "beta": -0.011962690970690937,
              "ci95": [
                -0.09369773443207,
                0.06977235249068811
              ],
              "deg_per_climate_sd": -0.3192273447292545
            },
            "chelsa_bio15": {
              "beta": 0.009665197322306245,
              "ci95": [
                -0.07802921188138459,
                0.0973596065259971
              ],
              "deg_per_climate_sd": 0.25791816281499397
            }
          },
          "tta_gate": {
            "chelsa_bio12": {
              "beta": 0.06209165033639615,
              "ci95": [
                -0.08252380755583358,
                0.2067071082286259
              ],
              "deg_per_climate_sd": 1.6453560299839023
            },
            "chelsa_bio01": {
              "beta": 0.006945445850739718,
              "ci95": [
                -0.08579218600839351,
                0.09968307770987296
              ],
              "deg_per_climate_sd": 0.18404618253064367
            },
            "chelsa_rsds_mean": {
              "beta": 0.05067401280276193,
              "ci95": [
                -0.06005943424038224,
                0.1614074598459061
              ],
              "deg_per_climate_sd": 1.3428020044046562
            },
            "chelsa_bio04": {
              "beta": -0.04655763458861157,
              "ci95": [
                -0.139779921461994,
                0.046664652284770854
              ],
              "deg_per_climate_sd": -1.2337228016511002
            },
            "chelsa_bio15": {
              "beta": -0.013583686257761457,
              "ci95": [
                -0.11566573862799916,
                0.08849836611247623
              ],
              "deg_per_climate_sd": -0.3599517805136582
            }
          }
        }
      }
    }
  }
}
```
