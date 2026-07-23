# Cohort-wide selection of the NPTW regularization parameter

## Purpose

The NPTW regularization parameter $$\lambda_2$$ controls the balance between local flexibility and warp smoothness.

- small values permit stronger local deformation;
- large values penalize curvature more strongly and produce more conservative warps.

SignalAlign selects one global value for the complete cohort. The current method is based on a cohort-wide sweep and paired geometric comparisons. 

## Configuration

The candidate grid is defined by:

```matlab
config.lambda_selection.lambda_values
```

The defaults are:

```matlab
config.lambda_selection.enable = true;
config.lambda_selection.lambda_values = logspace(-4, 7, 12);
config.lambda_selection.alpha = 0.05;
config.lambda_selection.n_bootstrap = 3000;
config.lambda_selection.random_seed = 1;
```

`alpha` is used by the paired statistical comparisons. `n_bootstrap` controls the paired-bootstrap confidence intervals, and `random_seed` makes the bootstrap reproducible.

## Why selection is performed after affine prewarping

The affine stage removes the dominant shift and stretch before local flexibility is compared. Every candidate $$\lambda_2$$ is therefore evaluated from the same set of sample-specific affine initializations.

This has two important consequences:

1. differences between candidate values reflect the NPTW refinement rather than repeated changes in reference or anchor selection;
2. the expensive affine stage is computed once rather than once per candidate value.

## Cohort-wide sweep

`signalign.runLambda2CohortSweep` runs NPTW for every configured candidate value:

```matlab
sweep = signalalign.runLambda2CohortSweep( ...
    signals, prewarp_model, ref_model, ...
    lambda_values, config.nptw);
```

The sweep stores:

- the NPTW model for each candidate;
- a per-candidate summary table;
- sample-level metrics;
- convergence and final-gate outcomes.

Identity competition is not applied independently inside the sweep. It is applied once after the global value has been selected.

## Fixed cohort ridges

`signalign.analyzeLambda2CohortGeometry` constructs a non-saturated activity representation from the affine-prewarped signals. A cohort consensus profile defines fixed activity ridges and their windows.

The same ridges are reused for every candidate value. This makes the comparisons paired: each sample and each chromatographic region are evaluated at corresponding locations across all values.

The analysis measures quantities including:

- upper-tail ridge offsets;
- maximum ridge offsets;
- maximum regional offsets;
- median offsets in early, middle and late regions;
- convergence;
- final-gate rejection;
- persistent and candidate-sensitive sample outliers.

## Persistent and candidate-sensitive outliers

For each candidate value, robust outer fences identify samples with unusually poor geometric agreement.

SignalAlign distinguishes:

- **persistent outliers**, which are flagged for every candidate value;
- **candidate-sensitive outliers**, whose status changes with $$\lambda_2$$;
- **stable evaluable samples**, which are not flagged for any candidate.

Persistent outliers are not allowed to dominate the comparison between values. The common evaluable set excludes only samples that are persistently problematic across the complete sweep.

## Selection stages

`signalign.selectLambda2FromCohortGeometry` applies three successive filters.

### 1. Outlier admissibility

Candidate values are compared with those attaining the minimum outlier count using exact one-sided paired tests. A candidate is excluded when it produces significantly more sample outliers than an attainable minimum-outlier solution.

Minimum-outlier candidates are always retained as a defensive safeguard.

### 2. Core geometric front

Among outlier-admissible candidates, paired-bootstrap comparisons evaluate:

- sample-level 90th-percentile ridge offset;
- sample-level maximum regional offset.

A candidate is considered to dominate another only when it is not worse on all core metrics and is significantly better on at least one.

Dominated candidates are removed.

### 3. Regional front

The remaining candidates are compared using median offsets in the early, middle and late chromatographic regions.

This stage prevents an apparent global improvement from being accepted when it is obtained by sacrificing one broad region.

The surviving values form the final admissible set.

## Unique and ambiguous decisions

A unique value is returned when:

- only one candidate remains; or
- one evidence leader is uniquely supported and has no dominance loss inside the final front.

When several non-dominated candidates remain, selection is declared ambiguous.

`signalign.resolveLambda2Selection` then chooses the largest admissible value:

```text
largest admissible λ2
= strongest regularization among solutions not shown to be inferior
```

This is a conservative default, not evidence that the smaller candidates are invalid. The alternative admissible models are retained in:

```matlab
out.alternative_lambda_models
```

The final decision is summarized in:

```matlab
out.lambda_resolution.selected_lambda2
out.lambda_resolution.source
out.lambda_resolution.ambiguous
out.lambda_resolution.final_candidates
out.lambda_resolution.alternatives
```

## Manual override

Automatic selection can be bypassed:

```matlab
config.lambda_selection.enable = false;
config.nptw.lambda2 = 10;
```

This is useful for strict reproducibility, debugging or an externally justified choice. It should not be confused with the automatic cohort selector.

## Interpreting the diagnostic figure

The advanced figure:

```matlab
fig = signalalign.diagnostics.plotLambda2SelectionOverview(out);
```

summarizes several components of the selection evidence. It is not an objective-function curve and should not be interpreted by looking for a single visual minimum.

For routine use, the most useful outputs are usually:

- the final candidate table;
- the selected value;
- the ambiguity flag;
- the alternative admissible values;
- the Raw/Affine/Final overview.

## Summary

SignalAlign treats $$\lambda_2$$ selection as a cohort-geometry problem. It compares complete aligned chromatograms at fixed cohort ridges, removes statistically inferior candidates, preserves non-dominated alternatives and resolves unresolved ambiguity toward stronger regularization.
