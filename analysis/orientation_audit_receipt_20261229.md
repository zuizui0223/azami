# Production orientation audit — 2026-12-29

## Status and decision

Completed native production replay and blocked real-image precision comparison. The organ-specific axis estimator substantially improves image-referenced angle accuracy, especially for truly downward-facing heads in the blinded panel. Do not replace the current main R1–R3 manuscript or orientation estimator yet: strict view/rotation gating creates direction-dependent missingness, and ungated estimates include non-head detections. The rotation ensemble corrects prediction instability under image rotations, NOT physical camera attitude or 3D projection.

## Provenance

- Native source: 157,493 observations, 241 taxa. Fixed taxon-balanced sample: 3,020 observations, 1,773 taxon × 1° cells, 6,759 photos, 11,790 original detector head crops. All 16 shards completed. [Production run](https://github.com/zuizui0223/azami/actions/runs/52469375030), commit 22a09c9d4465049bc1585fe7c6d6c357f770cb20, aggregate artifact 18123571167.
- [Blinded crop extraction](https://github.com/zuizui0223/azami/actions/runs/52470214501), 447 preselected crops, all available, no replacements; zero archived photos contained EXIF or GPS heading/XMP attitude information. Raw record identifiers, coordinates, URLs and protected detail remain out of public outputs.
- [Blinded score run](https://github.com/zuizui0223/azami/actions/runs/52471527577), commit 3d9260c8348ca39305314ff8bbd2bceb7f402fae, aggregate artifact 18122933333. Frozen label SHA256 45f1b48f561b3a6fb2acd6bfe61f0e845199779f85fd099e1de676309f931a7e. A single AI visual assessor annotated approximate 2D base/crown landmarks without prediction values. 105 flowering axes (94 side, 11 oblique) across 91 taxa; 342 strict nonreferences; 39 definite vegetative/not-head crops. This is not independent human annotation, calibrated camera gravity, or true 3D angle. Nonreference does not necessarily mean no biological axis. Stratified sample, not population prevalence.

## Frozen comparison

| Method | Reference retained | Median absolute error (deg) | MAE (deg) | Nonreference accepted | Definite vegetative/not-head accepted | Native observations retained |
|---|---:|---:|---:|---:|---:|---:|
| legacy_replay | 90/105 | 17.14 | 35.14 | 241/342 | 18/39 | 2978/3020 |
| pose | 105/105 | 6.74 | 17.32 | 342/342 | 39/39 | 3020/3020 |
| view_gate | 71/105 | 5.39 | 8.36 | 134/342 | 18/39 | 2290/3020 |
| tta_pose | 105/105 | 6.31 | 12.90 | 342/342 | 39/39 | 3020/3020 |
| tta_gate | 72/105 | 4.41 | 7.12 | 57/342 | 2/39 | 1658/3020 |

Paired taxon-equal change in absolute error, rotation ensemble vs legacy, same 90 reference heads / 81 taxa: -21.23 deg (95% taxon bootstrap CI -29.49, -13.65). Comparing rotation ensemble to unrotated pose on all 105 reference heads: -4.71 deg (CI -8.93, -0.72).

**Direction-stratified reference error (conditional on accepted head):**

| Direction | Reference N | Legacy median absolute error | Ungated rotation ensemble median absolute error | Strict ensemble retained |
|---|---:|---:|---:|---:|
| up | 71 | 15.43 | 5.15 | 52/71 |
| lateral | 14 | 12.33 | 10.62 | 9/14 |
| down | 20 | 60.54 | 7.33 | 11/20 |

Native observations classified by ARCHIVED (not gold-standard) orientation: strict ensemble retained 774/1289 up, 694/1315 lateral, 190/416 down. Legacy replay median absolute observation difference from archived values 0.176 deg; ungated rotation ensemble 30.90 deg, strict 31.80 deg, which are differences NOT ground-truth errors. Large downward differences are consistent with the legacy estimator having large errors on the 20 annotated downward heads, but sample sizes and selection prohibit extrapolating directly.

## Next frozen gate

1. Separate flowering-head validity from viewpoint/axis uncertainty. Train a validity model with explicit vegetative/not-head, bud, senescent, mixed/truncated and flowering categories. Do not tune thresholds to the now-used 447-head panel; obtain a fresh stratified holdout with adequate downward, lateral and upward reference counts and preferably two independent expert annotators.
2. Compare ungated rotation ensemble + validity-only screen with strict view gate. Report direction-conditional retention and error, including no-head false acceptance, against predeclared acceptance criteria. Do not use archived angle as true direction.
3. Physical tilt/3D correction requires known gravity or independently validated scene verticals and camera/view geometry. Report image-referenced axis unless this is measured; repeat calibrated multi-view photos of known same heads as a distinct validation experiment.
4. Recompute the native R1–R3 relevant analyses on the unchanged observation cohort with comparable aggregation and documented missingness; separately sample introduced focal cohort for R3. Do not choose the estimator according to the significance of ecological outcomes. No main merge in this audit.

## Machine-readable compact evidence

```json
{
  "reference": {
    "label_source": "single blinded AI visual assessor, approximate 2D landmarks; human expert validation pending",
    "n": 447,
    "reference_n": 105,
    "nonreference_n": 342,
    "reference_taxa": 91,
    "label_sha256": "45f1b48f561b3a6fb2acd6bfe61f0e845199779f85fd099e1de676309f931a7e",
    "view_counts": {
      "side": 94,
      "multiple": 61,
      "bud": 59,
      "frontal": 46,
      "senescent": 45,
      "truncated": 38,
      "blurred": 38,
      "vegetative": 35,
      "uncertain": 16,
      "oblique": 11,
      "not_head": 4
    },
    "method_stats": {
      "legacy_replay": {
        "n": 447,
        "ref_n": 105,
        "ref_accepted": 90,
        "reference_retention": 0.8571428571428571,
        "retention_ci95": [
          0.7776004677299985,
          0.9114751916063529
        ],
        "nonref_n": 342,
        "nonref_accepted": 241,
        "nonref_acceptance": 0.7046783625730995,
        "nonref_ci95": [
          0.6542724659640731,
          0.7505372999830018
        ],
        "strict_reference_fraction_of_accepted": 0.2719033232628399,
        "median_absolute_error": 17.1392453535635,
        "mean_absolute_error": 35.13563681640133,
        "p90_absolute_error": 84.06390077388339,
        "median_signed_error": 8.306262689463132,
        "error_gt90": 7,
        "error_le15": 43,
        "mean_abs_error_taxon_equal": 34.74827307644167
      },
      "pose": {
        "n": 447,
        "ref_n": 105,
        "ref_accepted": 105,
        "reference_retention": 1,
        "retention_ci95": [
          0.9647059230708919,
          0.9999999999999998
        ],
        "nonref_n": 342,
        "nonref_accepted": 342,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.98889242824214,
          1.0000000000000002
        ],
        "strict_reference_fraction_of_accepted": 0.2348993288590604,
        "median_absolute_error": 6.738071452412328,
        "mean_absolute_error": 17.321531257787676,
        "p90_absolute_error": 38.96208901100441,
        "median_signed_error": 2.639534103500907,
        "error_gt90": 5,
        "error_le15": 71,
        "mean_abs_error_taxon_equal": 17.552629104283152
      },
      "view_gate": {
        "n": 447,
        "ref_n": 105,
        "ref_accepted": 71,
        "reference_retention": 0.6761904761904762,
        "retention_ci95": [
          0.5818439542505378,
          0.758100037688729
        ],
        "nonref_n": 342,
        "nonref_accepted": 134,
        "nonref_acceptance": 0.391812865497076,
        "nonref_ci95": [
          0.34155264459854384,
          0.4444764791151452
        ],
        "strict_reference_fraction_of_accepted": 0.3463414634146341,
        "median_absolute_error": 5.390333934210812,
        "mean_absolute_error": 8.358711035960019,
        "p90_absolute_error": 17.475159867074964,
        "median_signed_error": 1.3674082629143316,
        "error_gt90": 0,
        "error_le15": 60,
        "mean_abs_error_taxon_equal": 8.324076888075787
      },
      "tta_pose": {
        "n": 447,
        "ref_n": 105,
        "ref_accepted": 105,
        "reference_retention": 1,
        "retention_ci95": [
          0.9647059230708919,
          0.9999999999999998
        ],
        "nonref_n": 342,
        "nonref_accepted": 342,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.98889242824214,
          1.0000000000000002
        ],
        "strict_reference_fraction_of_accepted": 0.2348993288590604,
        "median_absolute_error": 6.312846744941979,
        "mean_absolute_error": 12.901069439801947,
        "p90_absolute_error": 32.3798872388931,
        "median_signed_error": 2.3746921964648466,
        "error_gt90": 0,
        "error_le15": 76,
        "mean_abs_error_taxon_equal": 12.842863942706817
      },
      "tta_gate": {
        "n": 447,
        "ref_n": 105,
        "ref_accepted": 72,
        "reference_retention": 0.6857142857142857,
        "retention_ci95": [
          0.5916999853411516,
          0.7666193575137511
        ],
        "nonref_n": 342,
        "nonref_accepted": 57,
        "nonref_acceptance": 0.16666666666666666,
        "nonref_ci95": [
          0.13091761288523657,
          0.20982076828667023
        ],
        "strict_reference_fraction_of_accepted": 0.5581395348837209,
        "median_absolute_error": 4.412442326284035,
        "mean_absolute_error": 7.120686055801973,
        "p90_absolute_error": 17.636253060402012,
        "median_signed_error": 2.260813893973811,
        "error_gt90": 0,
        "error_le15": 62,
        "mean_abs_error_taxon_equal": 7.1207529441377755
      }
    },
    "paired": {
      "pose": {
        "n_common": 90,
        "n_taxa": 81,
        "median_abs_a": 17.1392453535635,
        "median_abs_b": 6.822711417127465,
        "mean_abs_a": 35.13563681640133,
        "mean_abs_b": 17.508077004333764,
        "mean_change_photo_equal": -17.627559812067563,
        "mean_change_taxon_equal": -17.031993178761073,
        "cluster_bootstrap_ci95": [
          -26.243607386586156,
          -8.168348427453033
        ],
        "n_improved": 56,
        "n_worse": 34
      },
      "view_gate": {
        "n_common": 62,
        "n_taxa": 56,
        "median_abs_a": 20.347216167162028,
        "median_abs_b": 5.797326973178522,
        "mean_abs_a": 37.159046074355714,
        "mean_abs_b": 9.102704504433785,
        "mean_change_photo_equal": -28.056341569921923,
        "mean_change_taxon_equal": -29.241948625774537,
        "cluster_bootstrap_ci95": [
          -40.941379508766595,
          -18.394082034162057
        ],
        "n_improved": 43,
        "n_worse": 19
      },
      "tta_pose": {
        "n_common": 90,
        "n_taxa": 81,
        "median_abs_a": 17.1392453535635,
        "median_abs_b": 7.055723421777522,
        "mean_abs_a": 35.13563681640133,
        "mean_abs_b": 13.636687789429606,
        "mean_change_photo_equal": -21.49894902697172,
        "mean_change_taxon_equal": -21.227155302439357,
        "cluster_bootstrap_ci95": [
          -29.493138007052448,
          -13.649478493481306
        ],
        "n_improved": 61,
        "n_worse": 29
      },
      "tta_gate": {
        "n_common": 61,
        "n_taxa": 56,
        "median_abs_a": 14.683051441354522,
        "median_abs_b": 4.4359699186038775,
        "mean_abs_a": 28.984626966180244,
        "mean_abs_b": 7.216782833625189,
        "mean_change_photo_equal": -21.767844132555055,
        "mean_change_taxon_equal": -22.252419895883488,
        "cluster_bootstrap_ci95": [
          -32.10153130200943,
          -13.467019721522465
        ],
        "n_improved": 43,
        "n_worse": 18
      }
    },
    "paired_tta_vs_pose": {
      "n_common": 105,
      "n_taxa": 91,
      "median_abs_a": 6.738071452412328,
      "median_abs_b": 6.312846744941979,
      "mean_abs_a": 17.321531257787676,
      "mean_abs_b": 12.901069439801947,
      "mean_change_photo_equal": -4.420461817985722,
      "mean_change_taxon_equal": -4.709765161576332,
      "cluster_bootstrap_ci95": [
        -8.925904480492099,
        -0.7162931976864382
      ],
      "n_improved": 63,
      "n_worse": 42
    },
    "definite_no_flower_head": {
      "legacy_replay": {
        "n": 39,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 39,
        "nonref_accepted": 18,
        "nonref_acceptance": 0.46153846153846156,
        "nonref_ci95": [
          0.31566885606728207,
          0.6143055172948386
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
        "n": 39,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 39,
        "nonref_accepted": 39,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.9103331462924331,
          1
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
        "n": 39,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 39,
        "nonref_accepted": 18,
        "nonref_acceptance": 0.46153846153846156,
        "nonref_ci95": [
          0.31566885606728207,
          0.6143055172948386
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
        "n": 39,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 39,
        "nonref_accepted": 39,
        "nonref_acceptance": 1,
        "nonref_ci95": [
          0.9103331462924331,
          1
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
        "n": 39,
        "ref_n": 0,
        "ref_accepted": 0,
        "reference_retention": null,
        "retention_ci95": null,
        "nonref_n": 39,
        "nonref_accepted": 2,
        "nonref_acceptance": 0.05128205128205128,
        "nonref_ci95": [
          0.014177955415274557,
          0.16885640047613165
        ],
        "strict_reference_fraction_of_accepted": 0,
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
  "by_ref_direction": {
    "up": {
      "legacy_replay": {
        "ref_n": 71,
        "ref_accepted": 59,
        "median_absolute_error": 15.427265358333251,
        "median_signed_error": 15.427265358333251
      },
      "pose": {
        "ref_n": 71,
        "ref_accepted": 71,
        "median_absolute_error": 6.7762350747680955,
        "median_signed_error": 5.602589488627025
      },
      "view_gate": {
        "ref_n": 71,
        "ref_accepted": 48,
        "median_absolute_error": 5.573037634100564,
        "median_signed_error": 1.2895926023304898
      },
      "tta_pose": {
        "ref_n": 71,
        "ref_accepted": 71,
        "median_absolute_error": 5.149772772221076,
        "median_signed_error": 4.031257252026666
      },
      "tta_gate": {
        "ref_n": 71,
        "ref_accepted": 52,
        "median_absolute_error": 4.298021090829861,
        "median_signed_error": 2.593137986027863
      }
    },
    "lateral": {
      "legacy_replay": {
        "ref_n": 14,
        "ref_accepted": 13,
        "median_absolute_error": 12.330074008404708,
        "median_signed_error": 9.140023951503238
      },
      "pose": {
        "ref_n": 14,
        "ref_accepted": 14,
        "median_absolute_error": 3.5530599164040595,
        "median_signed_error": -0.4238167228290024
      },
      "view_gate": {
        "ref_n": 14,
        "ref_accepted": 10,
        "median_absolute_error": 3.5530599164040595,
        "median_signed_error": 0.04783117567368578
      },
      "tta_pose": {
        "ref_n": 14,
        "ref_accepted": 14,
        "median_absolute_error": 10.6173201739566,
        "median_signed_error": 2.260813893973811
      },
      "tta_gate": {
        "ref_n": 14,
        "ref_accepted": 9,
        "median_absolute_error": 2.3216929962233053,
        "median_signed_error": 2.3216929962233053
      }
    },
    "down": {
      "legacy_replay": {
        "ref_n": 20,
        "ref_accepted": 18,
        "median_absolute_error": 60.5406904289242,
        "median_signed_error": -60.5406904289242
      },
      "pose": {
        "ref_n": 20,
        "ref_accepted": 20,
        "median_absolute_error": 7.6156144390187706,
        "median_signed_error": -2.4634802306944152
      },
      "view_gate": {
        "ref_n": 20,
        "ref_accepted": 13,
        "median_absolute_error": 5.838912612366727,
        "median_signed_error": 4.202249190535298
      },
      "tta_pose": {
        "ref_n": 20,
        "ref_accepted": 20,
        "median_absolute_error": 7.330540038718851,
        "median_signed_error": -2.739008266233398
      },
      "tta_gate": {
        "ref_n": 20,
        "ref_accepted": 11,
        "median_absolute_error": 6.123356945087636,
        "median_signed_error": -1.231327526138756
      }
    }
  },
  "production": {
    "source": 157493,
    "source_taxa": 241,
    "selected": 3020,
    "photos": 6759,
    "heads": 11790,
    "methods": {
      "legacy_replay": {
        "n": 2978,
        "median_delta": 0,
        "median_abs_delta": 0.17557620396867613,
        "selected_original_angle_median": 70.20021753163768,
        "heads": 8600,
        "photos": 5484,
        "taxa_with_any": 241,
        "taxa_with_ge3": 190,
        "taxon_retention_quantiles": [
          0.8,
          0.95,
          1,
          1,
          1,
          1,
          1
        ],
        "photo_equal_median_abs_delta": 0.9266037429244065,
        "occupied_sample_cells_with_any": 1758,
        "cell_retention_quantiles": [
          0,
          1,
          1,
          1,
          1,
          1,
          1
        ],
        "taxon_median_abs_delta_quantiles": [
          0,
          0,
          0.16008706027009367,
          1.501433396201307,
          5.419053469722272,
          10.018885804642203,
          64.34792405749135
        ]
      },
      "pose": {
        "n": 3020,
        "median_delta": -2.90500395908132,
        "median_abs_delta": 32.92289317900095,
        "selected_original_angle_median": 70.37122404302991,
        "heads": 11790,
        "photos": 6759,
        "taxa_with_any": 241,
        "taxa_with_ge3": 190,
        "taxon_retention_quantiles": [
          1,
          1,
          1,
          1,
          1,
          1,
          1
        ],
        "photo_equal_median_abs_delta": 32.52258930860282,
        "occupied_sample_cells_with_any": 1773,
        "cell_retention_quantiles": [
          1,
          1,
          1,
          1,
          1,
          1,
          1
        ],
        "taxon_median_abs_delta_quantiles": [
          0.08356045151563762,
          3.6776902263029143,
          9.513074555793587,
          18.1584978167117,
          32.992780214533525,
          54.674250598476945,
          101.08593844599264
        ]
      },
      "view_gate": {
        "n": 2290,
        "median_delta": -11.817529606798566,
        "median_abs_delta": 34.408196707728955,
        "selected_original_angle_median": 70.12784497418755,
        "heads": 5206,
        "photos": 3884,
        "taxa_with_any": 232,
        "taxa_with_ge3": 185,
        "taxon_retention_quantiles": [
          0,
          0.5,
          0.6666666666666666,
          0.8,
          1,
          1,
          1
        ],
        "photo_equal_median_abs_delta": 34.496718797698655,
        "occupied_sample_cells_with_any": 1415,
        "cell_retention_quantiles": [
          0,
          0,
          0.5833333333333334,
          1,
          1,
          1,
          1
        ],
        "taxon_median_abs_delta_quantiles": [
          0.47727580671668335,
          8.118136206303507,
          17.90902619955161,
          30.49751744960399,
          46.99680389832906,
          61.947661751339986,
          141.96887779739848
        ]
      },
      "tta_pose": {
        "n": 3020,
        "median_delta": -11.254747514775495,
        "median_abs_delta": 30.901372040804638,
        "selected_original_angle_median": 70.37122404302991,
        "heads": 11790,
        "photos": 6759,
        "taxa_with_any": 241,
        "taxa_with_ge3": 190,
        "taxon_retention_quantiles": [
          1,
          1,
          1,
          1,
          1,
          1,
          1
        ],
        "photo_equal_median_abs_delta": 30.43818709476057,
        "occupied_sample_cells_with_any": 1773,
        "cell_retention_quantiles": [
          1,
          1,
          1,
          1,
          1,
          1,
          1
        ],
        "taxon_median_abs_delta_quantiles": [
          0.24904745017183672,
          5.19476465814094,
          12.067925018969113,
          23.188819396082643,
          37.98774677261582,
          52.45306198889142,
          103.11651447670852
        ]
      },
      "tta_gate": {
        "n": 1658,
        "median_delta": -18.148356495868818,
        "median_abs_delta": 31.801773382423264,
        "selected_original_angle_median": 65.46801796514771,
        "heads": 3071,
        "photos": 2409,
        "taxa_with_any": 221,
        "taxa_with_ge3": 164,
        "taxon_retention_quantiles": [
          0,
          0.11764705882352941,
          0.35,
          0.6,
          0.7857142857142857,
          1,
          1
        ],
        "photo_equal_median_abs_delta": 31.897046687384357,
        "occupied_sample_cells_with_any": 1102,
        "cell_retention_quantiles": [
          0,
          0,
          0,
          0.75,
          1,
          1,
          1
        ],
        "taxon_median_abs_delta_quantiles": [
          0.7128473157290784,
          10.880818007408052,
          23.402290802651407,
          39.31498726130296,
          53.86420626561613,
          68.98775564807482,
          109.53845954216699
        ]
      }
    },
    "by_original_direction": {
      "up": {
        "n": 1289,
        "methods": {
          "legacy_replay": {
            "n": 1275,
            "median_delta": 0,
            "median_abs_delta": 0.20828106790989676,
            "selected_original_angle_median": 33.83859033725892
          },
          "pose": {
            "n": 1289,
            "median_delta": 14.002776969222317,
            "median_abs_delta": 23.90135767023555,
            "selected_original_angle_median": 33.86651276402323
          },
          "view_gate": {
            "n": 978,
            "median_delta": 0.41678115658857884,
            "median_abs_delta": 21.060490332346795,
            "selected_original_angle_median": 33.833727699000136
          },
          "tta_pose": {
            "n": 1289,
            "median_delta": 5.3995284693415755,
            "median_abs_delta": 19.28380739724544,
            "selected_original_angle_median": 33.86651276402323
          },
          "tta_gate": {
            "n": 774,
            "median_delta": -5.894206092633426,
            "median_abs_delta": 17.022737701313716,
            "selected_original_angle_median": 33.36778665381612
          }
        }
      },
      "lateral": {
        "n": 1315,
        "methods": {
          "legacy_replay": {
            "n": 1296,
            "median_delta": 0,
            "median_abs_delta": 0.19861829763675587,
            "selected_original_angle_median": 86.02670258852586
          },
          "pose": {
            "n": 1315,
            "median_delta": -18.071156406185146,
            "median_abs_delta": 36.782071592401195,
            "selected_original_angle_median": 86.05366069169892
          },
          "view_gate": {
            "n": 1015,
            "median_delta": -32.29540808397755,
            "median_abs_delta": 48.164417717681644,
            "selected_original_angle_median": 85.94011200256656
          },
          "tta_pose": {
            "n": 1315,
            "median_delta": -29.172338562065065,
            "median_abs_delta": 39.030645747402176,
            "selected_original_angle_median": 86.05366069169892
          },
          "tta_gate": {
            "n": 694,
            "median_delta": -46.881980799827886,
            "median_abs_delta": 53.86248765601866,
            "selected_original_angle_median": 85.3080596192136
          }
        }
      },
      "down": {
        "n": 416,
        "methods": {
          "legacy_replay": {
            "n": 407,
            "median_delta": 0,
            "median_abs_delta": 0.05054332286367469,
            "selected_original_angle_median": 143.52251955313972
          },
          "pose": {
            "n": 416,
            "median_delta": -51.72099497497569,
            "median_abs_delta": 51.72099497497569,
            "selected_original_angle_median": 143.59717073769662
          },
          "view_gate": {
            "n": 297,
            "median_delta": -52.5493996754567,
            "median_abs_delta": 53.17171244712031,
            "selected_original_angle_median": 143.8951891066656
          },
          "tta_pose": {
            "n": 416,
            "median_delta": -64.22184590502641,
            "median_abs_delta": 64.22184590502641,
            "selected_original_angle_median": 143.59717073769662
          },
          "tta_gate": {
            "n": 190,
            "median_delta": -54.612473739405225,
            "median_abs_delta": 55.30764287992191,
            "selected_original_angle_median": 142.66348212045915
          }
        }
      }
    }
  }
}
```
