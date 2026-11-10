# SignalAlign configuration reference

## Purpose

```matlab
config = signalalign.defaultConfig();
```

returns the complete configuration used by `signalalign.runTwoStageAlignment`.

The defaults are intended as a stable starting point. Most routine analyses only need:

```matlab
config.input_file
config.output_folder
```

Change advanced parameters only after inspecting the corresponding diagnostic stage.

## General options

| Field | Default | Meaning |
|---|---:|---|
| `config.input_file` | `''` | Input CSV containing one chromatogram per row |
| `config.output_folder` | `results/default_run` | Root output folder |
| `config.verbose` | `true` | Print pipeline progress |
| `config.debug` | `false` | Enable additional internal diagnostics |
| `config.show_plots` | `true` | Create the standard overview figures |
| `config.diagnostics.enable` | `false` | Enable optional advanced figures |
| `show_lambda_selection` | `false` | Show the advanced $$\lambda_2$$ diagnostic |
| `show_identity_competition` | `false` | Show identity-competition diagnostics |

## Peak-detection preprocessing

These settings affect peak detection and anchor selection. They do not replace the original intensities used by NPTW.

| Field | Default |
|---|---:|
| `anchor.preprocessing.enable` | `true` |
| `baseline_correction_enable` | `true` |
| `baseline_method` | `"movmedian"` |
| `baseline_window` | `301` |
| `rectify_enable` | `true` |
| `lower_percentile` | `5` |
| `smoothing_enable` | `true` |
| `smoothing_method` | `"movmean"` |
| `smooth_window` | `7` |
| `sgolay_order` | `3` |
| `sgolay_min_window` | `15` |
| `sgolay_window_factor` | `2.0` |

Savitzky–Golay settings are used only when the selected smoothing method requests them.

## Peak detection

| Field | Default | Meaning |
|---|---:|---|
| `anchor.min_peak_prominence_rel` | `0.005` | Minimum prominence relative to signal scale |
| `anchor.min_peak_distance` | `10` | Minimum peak separation in index points |
| `anchor.min_peak_width` | `2` | Minimum detected peak width |

## Anchor candidate selection

| Field | Default | Meaning |
|---|---:|---|
| `candidate_policy` | `"prominent_edge"` | Candidate-generation policy |
| `candidate_pool_size_early` | `12` | Initial early candidate pool |
| `candidate_pool_size_late` | `12` | Initial late candidate pool |
| `n_early_peaks` | `4` | Final early candidates |
| `n_late_peaks` | `4` | Final late candidates |
| `early_candidate_max_idx_fraction` | `0.55` | Latest allowed early candidate |
| `late_candidate_min_idx_fraction` | `0.45` | Earliest allowed late candidate |
| `candidate_min_prominence_rel_to_max` | `0.01` | Relative prominence filter |
| `candidate_min_width` | `4` | Width filter |
| `ignore_edge_mode` | `"signal"` | Edge-exclusion definition |
| `ignore_edge_fraction` | `0.02` | Excluded edge fraction |
| `candidate_score_prominence_weight` | `1.0` | Prominence ranking weight |
| `candidate_score_edge_weight` | `0.25` | Preference for informative edge coverage |
| `min_warp_slope` | `1e-6` | Minimum local monotonic slope |

Temporal stratification is available through:

```matlab
candidate_temporal_stratification_enable
candidate_temporal_stratification_bins
```

and is disabled by default.

## Reference selection and affine geometry

| Field | Default | Meaning |
|---|---:|---|
| `geometry.n_training_samples` | `20` | Representative cohort samples used to evaluate reference/anchor candidates |
| `geometry.n_reference_candidates` | `12` | Reference candidates retained |
| `geometry.n_ref_blocks` | `12` | Blocks used during reference selection |
| `geometry.n_eval_blocks` | `12` | Blocks used for affine quality summaries |
| `min_ref_anchor_separation` | `[]` | Absolute minimum separation; empty uses the fraction |
| `min_ref_anchor_separation_fraction` | `0.25` | Minimum early–late span |
| `min_affine_slope_absolute` | `0.40` | Absolute lower slope limit |
| `max_affine_slope_absolute` | `2.50` | Absolute upper slope limit |
| `max_anchor_shift_fraction` | `0.45` | Maximum anchor displacement |
| `bad_block_nrmse_threshold` | `1.50` | Threshold defining a bad block |
| `max_bad_block_fraction` | `0.40` | Maximum tolerated bad-block fraction |
| `slope_band_quantile_low` | `0.25` | Lower robust slope quantile |
| `slope_band_quantile_high` | `0.75` | Upper robust slope quantile |
| `slope_band_iqr_factor` | `1.50` | IQR expansion of the slope band |

`n_training_samples` is a historical field name. These samples are a representative evaluation subset for initialization; they are not related to predictive training or cross-validation.

## Anchor consensus

| Field | Default |
|---|---:|
| `anchor_consensus_enable` | `true` |
| `anchor_consensus_tol_fraction` | `0.03` |
| `anchor_consensus_min_tol` | `80` |
| `anchor_consensus_use_in_sorting` | `true` |

Consensus measures how consistently peaks near a candidate reference landmark are observed across representative samples.

## Cohort-geometry anchor-pair selection

The default method is:

```matlab
config.geometry.reference_anchor_pair_selection_method = ...
    "cohort_geometry";
```

It combines affine quality with cohort activity geometry.

| Field | Default |
|---|---:|
| `cohort_geometry_activity_baseline_fraction` | `0.03` |
| `cohort_geometry_activity_smooth_fraction` | `0.003` |
| `cohort_geometry_activity_scale_percentile` | `90` |
| `cohort_geometry_active_mass_limits` | `[0.01 0.99]` |
| `cohort_geometry_ridge_min_prominence_relative` | `0.05` |
| `cohort_geometry_ridge_spacing_divisor` | `30` |
| `cohort_geometry_ridge_min_half_width` | `8` |

`"legacy"` remains available for comparison with the earlier ranking.

## Identity screening and affine safety

Identity screening rejects reference/anchor candidates whose basic identity relationship is already implausible:

| Field | Default |
|---|---:|
| `identity_candidate_max_global_nrmse` | `0.60` |
| `identity_candidate_min_global_corr` | `0.80` |
| `identity_candidate_max_block_nrmse` | `1.20` |

Identity safety prevents a selected affine candidate from replacing a safer identity initialization without adequate evidence:

| Field | Default |
|---|---:|
| `identity_safety_enable` | `true` |
| `identity_safety_logic` | `'either'` |
| `identity_safety_nrmse_factor` | `1.00` |
| `identity_safety_corr_drop` | `0.00` |
| `identity_safety_max_global_nrmse` | `0.45` |
| `identity_safety_min_global_corr` | `0.90` |
| `identity_safety_max_block_nrmse` | `1.00` |

## Soft affine selection

Candidate affine transformations are ranked with fit terms and geometric penalties.

Fit weights:

```matlab
soft_weight_block_nrmse = 1.00
soft_weight_global_nrmse = 0.35
```

Penalties:

```matlab
soft_penalty_slope_band = 0.10
soft_penalty_max_shift = 0.10
soft_penalty_bad_blocks = 0.25
soft_penalty_worse_than_identity = 0.25
```

Acceptance thresholds compare the soft candidate with identity and legacy alternatives using NRMSE, correlation and blockwise NRMSE.

These are affine candidate-ranking weights. They are unrelated to `nptw` data weights.

## Affine rescue

Late-anchor rescue is enabled and applied by default:

```matlab
geometry.rescue_enable = true;
geometry.rescue_apply = true;
```

It is triggered for clearly inadequate identity/affine relationships and accepts a replacement only when correlation and NRMSE improve sufficiently.

Early-anchor rescue is evaluated by default but not applied:

```matlab
geometry.early_rescue_enable = true;
geometry.early_rescue_apply = false;
```

This makes it a diagnostic mechanism unless the user explicitly changes the policy.

## Cohort-wide $$\lambda_2$$ selection

| Field | Default | Meaning |
|---|---:|---|
| `lambda_selection.enable` | `true` | Run automatic cohort selection |
| `lambda_values` | `logspace(-4,7,12)` | Candidate grid |
| `alpha` | `0.05` | Significance level for paired comparisons |
| `n_bootstrap` | `3000` | Paired-bootstrap replications |
| `random_seed` | `1` | Reproducible bootstrap seed |

When automatic selection is disabled, the manual value is:

```matlab
config.nptw.lambda2 = 10;
```

See `lambda2_selection.md` for the complete method.

## NPTW refinement

| Field | Default | Meaning |
|---|---:|---|
| `nptw.lambda2` | `10` | Manual value used only when automatic selection is disabled |
| `nptw.max_it` | `200` | Maximum iterations |
| `nptw.tol_rel_rms` | `1e-6` | Relative RMS convergence tolerance |
| `nptw.max_step` | `5` | Maximum pointwise update |
| `nptw.damping` | `true` | Enable damped-step acceptance |

The low-level solver also supports `opts.data_weights`. The standard pipeline does not set this field, so all time points receive unit weight. This option should be regarded as an advanced low-level mechanism for down-weighting or masking explicitly unreliable regions, not as part of the current automatic $$\lambda_2$$ selector.

## Identity competition

| Field | Default | Meaning |
|---|---:|---|
| `identity_competition.enable` | `true` | Enable final sample-level competition |
| `identity_competition.n_alternatives` | `2` | Number of admissible alternative initializations considered |

Identity competition is applied once after global $$\lambda_2$$ selection.

## Practical tuning order

When adapting SignalAlign to a new dataset:

1. verify input orientation and signal quality;
2. inspect peak detection;
3. inspect reference and fixed anchors;
4. inspect affine slopes, shifts and rescued samples;
5. inspect the final $$\lambda_2$$ candidates and ambiguity flag;
6. inspect NPTW convergence and affine retention;
7. inspect identity competition and difficult samples.

Avoid changing many stages simultaneously. Each configuration group corresponds to a distinct diagnostic question.
