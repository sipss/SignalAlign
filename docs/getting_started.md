# Getting started with SignalAlign

SignalAlign aligns one-dimensional chromatographic signals with a two-stage strategy:

1. a constrained affine prewarp removes the dominant global shift and stretch;
2. regularized non-parametric time warping (NPTW) corrects the remaining smooth local misalignment.

The regularization parameter $$\lambda_2$$ is selected once for the complete cohort. SignalAlign evaluates a configured grid of candidate values, compares their cohort-level alignment geometry, retains the statistically admissible candidates and resolves any remaining ambiguity conservatively.

## Package structure

```text
signal-align/
├── +signalalign/     MATLAB package and public API
├── apps/             SignalAlign app
├── data/             example datasets
├── docs/             editable Markdown documentation
├── examples/         standard scripts and Live Scripts
├── html/             generated HTML documentation
└── results/       analyses created by the user

```

Add only the project root to the MATLAB path:

```matlab
addpath('path/to/signal-align');
```

Do not add `+signalalign` or its internal subfolders individually.

## Minimal workflow

```matlab
config = signalalign.defaultConfig();

config.input_file = fullfile( ...
    'path', 'to', 'signal-align', 'data', 'ric.csv');

config.output_folder = fullfile( ...
    'path', 'to', 'signal-align', 'results', 'my_run');

out = signalalign.runTwoStageAlignment(config);
saved = signalalign.saveAlignmentResults(out, config);
```

The input CSV must contain one chromatogram per row and one time point per column.

The default pipeline performs peak detection, reference and fixed-anchor selection, affine prewarping, cohort-wide $$\lambda_2$$ selection, NPTW refinement, identity competition and final sample-level validation.

## Recommended first example

The main worked example is available in both formats:

```text
examples/scripts/SignalAlign_Example.m
examples/livescripts/SignalAlign_Example.mlx
```

The standard `.m` script is intended for reproducible execution and figure export. It displays ordinary MATLAB figures, registers their handles in `out.figures` and saves them together with the numerical results.

The `.mlx` version is a guided tutorial. It saves numerical results before plotting and keeps its figures embedded in the Live Editor rather than exporting separate PNG and FIG files.

## Main user-facing functions

```matlab
signalalign.defaultConfig
signalalign.runTwoStageAlignment
signalalign.saveAlignmentResults
signalalign.loadMatrixCsv

signalalign.plotFinalAlignmentOverview
signalalign.plotMetricImprovement
signalalign.plotConvergenceSummary
signalalign.plotSampleAlignmentDiagnostics
signalalign.plotRejectedSamples
```

Advanced diagnostics are available under:

```matlab
signalalign.diagnostics
```

Lower-level functions in `+signalalign` support the pipeline but are not considered part of the stable public API.

## First results to inspect

After a run, inspect:

1. the Raw, Affine and Final overview;
2. the selected reference and fixed anchors;
3. the selected $$\lambda_2$$ and any alternative admissible candidates;
4. Raw/Affine/Final NRMSE;
5. NPTW convergence and final affine-retention decisions;
6. identity-competition decisions for difficult samples.

The Final result is not simply the raw NPTW candidate. It already includes sample-level safety decisions and may retain a safer affine or identity-initialized alternative when that option is more reliable.

## Recommended reading order

1. `getting_started.md`
2. `pipeline_overview.md`
3. `theoretical_background.md`
4. `affine_prewarp.md`
5. `lambda2_selection.md`
6. `configuration_reference.md`
7. `examples_and_diagnostics.md`
8. `visualization_guide.md`
9. `signalalign_app.md`

## Documentation formats

The Markdown files in `docs/` are the editable source documents. HTML versions can be regenerated from them and stored in `html/`.
