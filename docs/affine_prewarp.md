# Affine prewarping and anchor-based initialization

## Purpose

SignalAlign uses a constrained affine transformation before NPTW. Its role is to remove the dominant global shift and stretch and place each chromatogram inside a useful basin for local refinement.

The affine prewarp is not expected to solve the complete alignment problem. A near-identity or imperfect initialization can still be useful when it is chromatographically plausible and sufficiently close for NPTW to recover the remaining local deformation.

## Affine model

Two corresponding landmarks define:

$$
w_{\mathrm{aff}}(t)=a t+b.
$$

For sample anchors $$s_1,s_2$$ and fixed reference anchors $$r_1,r_2$$:

$$
a=\frac{r_2-r_1}{s_2-s_1},
\qquad
b=r_1-a s_1.
$$

The slope represents global stretch or compression, and the intercept represents global shift.

## Peak detection for anchor selection

SignalAlign detects peaks after configurable baseline correction, rectification and smoothing. This processed representation is used only to detect and rank landmarks. The alignment objective continues to use the chromatographic signals.

Useful anchor candidates should be:

- reproducibly detected;
- sufficiently separated;
- away from unstable edges;
- prominent enough to be informative;
- compatible with plausible affine slopes and shifts.

## Reference candidates

The toolbox first identifies representative reference candidates using blockwise cohort similarity. This reduces the risk that the final reference is chosen because of one dominant chromatographic region.

For each candidate reference, early and late peak candidates are generated and filtered.

## Fixed reference-anchor selection

The default method is `cohort_geometry`.

Every valid early–late reference pair is evaluated on a representative subset of cohort samples. The field controlling its size is historically named:

```matlab
config.geometry.n_training_samples
```

These are evaluation samples for initialization. They are not a training set for a predictive model and are unrelated to cross-validation.

Pair evaluation combines:

- temporal order and minimum separation;
- availability of compatible sample peaks;
- global and blockwise affine fit;
- affine slope and anchor-shift plausibility;
- bad-block fraction;
- anchor consensus;
- cohort activity-ridge coherence;
- coverage of the active chromatographic domain.

The selected pair becomes fixed at cohort level. Every sample then searches for its own corresponding early and late anchors.

## Cohort activity geometry

For anchor-pair ranking, SignalAlign constructs a non-saturated activity representation from baseline-corrected absolute signal variation. Activity is smoothed and scaled without converting broad chromatographic regions into binary plateaus.

Candidate prewarps are evaluated by how coherently they align cohort activity ridges and how well their anchors cover the active temporal domain.

This criterion complements signal-level NRMSE. It prevents pair selection from being driven only by the largest peaks.

## Global slope band

Affine mappings observed across representative samples define an empirical slope distribution. SignalAlign estimates a robust band from configurable quantiles and an IQR expansion.

The band is combined with absolute slope limits. It acts as a data-driven geometric constraint rather than as a free tuning target.

## Sample-specific affine search

For each non-reference sample, SignalAlign searches compatible sample anchors relative to the fixed reference landmarks.

Candidate mappings are evaluated using:

- blockwise and global NRMSE;
- correlation;
- slope-band membership;
- maximum anchor shift;
- fraction of poor temporal blocks;
- comparison with identity and legacy alternatives.

Soft selection balances fit and geometric penalties rather than relying on one metric.

## Identity safety

Identity is a valid affine initialization. SignalAlign retains it when a proposed affine mapping is not sufficiently supported.

This protects samples that are already globally aligned and samples for which peak correspondence is uncertain.

An identity or near-identity affine result should not automatically be interpreted as failure. The relevant question is whether it remains a plausible starting point for NPTW.

## Rescue mechanisms

### Late-anchor rescue

Late-anchor rescue is enabled and applied by default. It is evaluated for samples with clearly poor initial relationships and can replace the original affine mapping when correlation and NRMSE improve by the configured margins.

### Early-anchor rescue

Early-anchor rescue is enabled as a diagnostic but is not applied by default. It records whether alternative early landmarks might improve a difficult sample without silently changing the selected prewarp.

## Output diagnostics

The affine stage returns:

- `prewarped_signals`;
- sample-specific affine `warps`;
- per-sample `details`;
- identity and safety decisions;
- rescue decisions;
- slope, shift and fit diagnostics.

The selected reference and fixed anchors are stored in `out.ref_model`. The global slope band is stored in `out.slope_model`.

## Role in the complete pipeline

The affine prewarp:

1. initializes NPTW;
2. defines the cohort state from which candidate $$\lambda_2$$ values are compared;
3. provides the fallback retained when NPTW worsens both principal fit metrics;
4. provides the baseline used by sample-level diagnostics.

Identity competition is a later mechanism. It compares final NPTW solutions from safer alternative initializations after the global $$\lambda_2$$ has been selected.

![Affine prewarping workflow in SignalAlign](affine_prewarp/figure1.png)

<p style="font-size: 0.9em;">
<strong>Figure 1. Affine prewarping workflow.</strong>
<em>A representative reference and two fixed landmarks are selected at cohort level. Sample-specific peak correspondences then define constrained affine initializations before NPTW.</em>
</p>

## Interpreting the affine stage

A useful affine prewarp usually:

- reduces the dominant global displacement;
- leaves mainly local residual misalignment;
- uses plausible slope and anchor shifts;
- reduces the amount of correction required from NPTW.

Potential warning signs include:

- anchors that are too close;
- large shifts unsupported by visible features;
- slopes outside the cohort band;
- high bad-block fraction;
- rescue activation;
- many samples reverting to identity;
- poor NPTW behaviour following a specific initialization.

These signs require interpretation rather than automatic rejection. Missing peaks, unusual chemistry, noise and partially prealigned data can all produce legitimate edge cases.

## Summary

The affine stage is the structural initialization of SignalAlign. Its purpose is not perfection, but a robust and chromatographically plausible starting point from which regularized local refinement can succeed.
