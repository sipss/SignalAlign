# SignalAlign pipeline overview

SignalAlign is organized around a two-stage alignment model followed by explicit safety decisions:

```text
Raw signals
    ↓
Reference and fixed-anchor selection
    ↓
Constrained affine prewarp
    ↓
Cohort-wide sweep of candidate λ2 values
    ↓
Cohort-geometry selection and ambiguity resolution
    ↓
NPTW with the selected λ2
    ↓
Identity competition
    ↓
Final accepted alignment
```

The affine stage removes the dominant global deformation. NPTW then estimates a smooth local correction. The final stages prevent the most flexible candidate from being accepted blindly.

## Main user-facing functions

### `signalign.defaultConfig`

```matlab
config = signalalign.defaultConfig();
```

Creates the complete configuration structure. For routine use, the most commonly modified fields are:

```matlab
config.input_file
config.output_folder
```

### `signalign.runTwoStageAlignment`

```matlab
out = signalalign.runTwoStageAlignment(config);
```

Runs the complete pipeline and returns the detailed internal result structure.

### `signalign.exportAlignmentResults`

```matlab
exported = signalalign.exportAlignmentResults(out, config);
```

Builds a stable, user-facing representation of the run. Plotting functions use this compact representation when appropriate.

### `signalign.saveAlignmentResults`

```matlab
saved = signalalign.saveAlignmentResults(out, config);
```

Saves numerical results, aligned signals, warps, diagnostic tables, configuration and registered figures. Figure folders are created only when valid graphics handles are present in `out.figures`.

## Pipeline stages

### 1. Input data

`signalign.loadMatrixCsv` loads a matrix containing one signal per row. The time axis is represented internally by sample indices unless an explicit axis is available in the loaded structure.

### 2. Peak detection

Each chromatogram is preprocessed for peak detection. The default sequence includes local baseline correction, rectification and smoothing. Detected peak locations, prominence and width are retained in one table per signal.

Peak detection supports anchor selection; it does not replace the original chromatographic intensities used by the alignment objective.

### 3. Reference candidate selection

SignalAlign identifies a set of representative reference candidates. The default strategy uses blockwise similarity so that the selected candidates reflect the global cohort rather than a single dominant region.

### 4. Reference and fixed-anchor selection

For each reference candidate, SignalAlign detects plausible early and late peak candidates. Valid early–late combinations are evaluated on a representative subset of cohort samples.

The default `cohort_geometry` strategy combines:

- affine-prewarp quality and geometric plausibility;
- anchor consensus across representative samples;
- activity-ridge coherence after candidate prewarping;
- active-domain coverage;
- edge control and minimum anchor separation.

The selected pair defines two fixed landmarks in the reference. Sample-specific anchor correspondences are then searched relative to those landmarks.

The representative samples used here are evaluation samples for reference and anchor ranking. They are not a predictive-model training set and are unrelated to cross-validation.

### 5. Global slope-band estimation

Candidate affine mappings across representative samples provide an empirical distribution of slopes. Robust quantiles and an IQR expansion define a data-driven band of plausible global stretch or compression.

Absolute slope limits remain in place as a final geometric safeguard.

### 6. Affine prewarping

For each sample, SignalAlign searches compatible early and late anchors and constructs a candidate affine warp. Candidate selection uses global and blockwise fit, slope plausibility, anchor shifts, bad-block fraction and comparisons with the identity transformation.

The affine stage also includes safety and rescue mechanisms:

- identity screening prevents a weak affine candidate from replacing a better identity initialization;
- soft selection balances fit and geometric penalties;
- late-anchor rescue can replace a clearly inadequate initialization;
- early-anchor rescue is diagnostic by default and is not applied unless explicitly enabled.

The output of this stage is one affine warp and one prewarped signal per sample.

### 7. Cohort-wide selection of $$\lambda_2$$

SignalAlign evaluates every configured candidate value on the complete cohort. The sweep is performed after the affine stage, which is therefore computed only once.

The selector does not minimize one scalar score. Instead, it analyzes fixed activity ridges defined from the affine-prewarped cohort and compares candidate values using paired sample-level evidence.

The decision proceeds through:

1. exclusion of values with significantly worse outlier behaviour;
2. a non-dominated front based on upper-tail ridge offsets and worst-region offsets;
3. a regional non-dominated front based on early, middle and late offsets;
4. selection of a unique evidence leader when justified;
5. conservative selection of the largest admissible value when several candidates remain.

The largest admissible value is chosen in an ambiguous case because it imposes the strongest regularization among solutions that have not been shown to be inferior.

A manual value can be used by setting:

```matlab
config.lambda_selection.enable = false;
config.nptw.lambda2 = 10;
```

### 8. Non Parametric Time Warping (NPTW)

NPTW starts from the sample-specific affine warp. Its objective combines a data-fitting term with a second-difference curvature penalty.

Small $$\lambda_2$$ values allow more flexible local deformation. Large values produce smoother and more conservative warps.

After optimization, the candidate warp is repaired to enforce monotonicity. The candidate signal is compared with the affine-prewarped signal. When the candidate is worse in both NRMSE and correlation beyond the internal tolerances, the affine result is retained.

### 9. Identity competition

Identity competition is applied once, after the global $$\lambda_2$$ has been selected.

For difficult samples, SignalAlign can compare the selected result with NPTW solutions started from safer identity-like alternatives. This is a sample-level safety mechanism; it does not participate in global $$\lambda_2$$ selection.

### 10. Final output

The Final signal for each sample is the accepted end of the complete pipeline. Depending on the sample, it may originate from:

- the selected affine initialization followed by accepted NPTW;
- the affine result when the NPTW candidate is rejected;
- a safer alternative retained by identity competition;
- the unchanged reference signal.

## Output structures

Important fields in `out` include:

| Field | Meaning |
|---|---|
| `data` | Input signals and axis |
| `peak_tables` | Detected peaks for every signal |
| `ref_candidates` | Candidate reference information |
| `ref_model` | Selected reference and fixed anchors |
| `slope_model` | Estimated global affine slope band |
| `prewarp_model` | Affine signals, warps and diagnostics |
| `lambda_sweep` | Compact cohort sweep summary |
| `lambda_diagnostics` | Cohort-geometry analysis |
| `lambda_selection` | Statistical selection evidence |
| `lambda_resolution` | Final candidate set and ambiguity decision |
| `selected_lambda2` | Global regularization value used |
| `nptw_model_before_identity` | Selected NPTW model before identity competition |
| `nptw_model` / `final_model` | Final accepted model |
| `alternative_lambda_models` | Models for unresolved admissible alternatives |
| `stage_metrics` | Raw/Affine/Final per-sample metrics |
| `summary` | Run-level summary |
| `exported` | Stable user-facing export |
| `figures` | Graphics handles created during the run |

The full per-$$\lambda_2$$ models are used during selection but removed from the compact `out.lambda_sweep` structure. Alternative admissible models are preserved in `out.alternative_lambda_models`.

## Minimal complete workflow

```matlab
config = signalalign.defaultConfig();
config.input_file = 'data/ric1.csv';
config.output_folder = 'results/my_dataset';

out = signalalign.runTwoStageAlignment(config);

exported = signalalign.exportAlignmentResults(out, config);
figs = signalalign.plotFinalAlignmentOverview(exported);

out.figures.overview = figs;
saved = signalalign.saveAlignmentResults(out, config);
```

## Next steps

Read `affine_prewarp.md` for reference and anchor selection, and `lambda2_selection.md` for the current regularization-selection method.
