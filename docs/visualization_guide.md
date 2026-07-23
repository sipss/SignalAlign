# Visualization guide

SignalAlign separates routine user-facing figures from advanced diagnostics. Figures should support, not replace, the numerical tables and the chromatographic interpretation.

## Recommended sequence

1. Raw/Affine/Final overview;
2. Raw/Affine/Final NRMSE;
3. convergence and final status;
4. identity competition;
5. one or more difficult samples;
6. affine-retained samples.

## Global alignment overview

```matlab
exported = signalalign.exportAlignmentResults(out, config);

figs = signalalign.plotFinalAlignmentOverview(exported);
```

The function returns two figures:

- `figs.maps`: cohort intensity maps;
- `figs.curves`: overlaid chromatographic profiles.

A useful result generally shows clearer vertical bands and reduced peak dispersion from Raw to Affine and from Affine to Final, without implausible compression or smearing.

For Live Scripts, rebuild a clean export structure immediately before plotting rather than relying on an older stored graphics state.

## Metric improvement

```matlab
[figs, stage_metrics] = ...
    signalalign.plotMetricImprovement(out);
```

The principal figure is:

```matlab
figs.nrmse
```

It compares Raw, Affine and Final NRMSE. Final already includes sample-level safety decisions.

Interpret the distribution together with the number of affine-retained and identity-competition samples. A lower median alone is not sufficient evidence of a plausible alignment.

## Convergence summary

```matlab
figs = signalalign.plotConvergenceSummary(out);
```

The returned structure includes iteration and status summaries.

Non-convergence means that the formal stopping tolerance was not reached before the iteration limit. It does not automatically mean that the candidate was rejected.

A systematic concentration of non-convergence can indicate:

- weak affine initialization;
- excessive local flexibility;
- poor signal quality;
- an unsuitable cohort-wide $$\lambda_2$$;
- difficult or atypical samples.

## Identity competition

```matlab
fig = ...
    signalalign.diagnostics.plotIdentityCompetitionOverview(out);
```

This advanced figure is useful only when identity competition changes at least one sample.

It shows the sample-level alternatives considered after global $$\lambda_2$$ selection. Identity competition should not be interpreted as part of the regularization-selection procedure.

## $$\lambda_2$$ selection overview

```matlab
fig = ...
    signalalign.diagnostics.plotLambda2SelectionOverview(out);
```

This is an advanced development-oriented diagnostic. It summarizes multiple criteria and is not a scalar objective curve.

For routine interpretation, prefer the candidate table and:

```matlab
out.lambda_resolution
```

## Sample-level diagnostics

```matlab
figs = ...
    signalalign.plotSampleAlignmentDiagnostics(out, sample_idx);
```

Use this view to compare:

- Raw;
- Affine;
- NPTW candidate;
- Final;
- affine, fine and total warps;
- local slope behaviour.

Large deformation in a flat or noisy region deserves scrutiny. A large correction supported by a coherent chromatographic feature may be legitimate.

## Affine-retained samples

```matlab
[figs, rejected_idx] = ...
    signalalign.plotRejectedSamples(out);
```

Despite the historical function name, these are samples for which the NPTW candidate was rejected and the affine result was retained.

This is desirable when the local candidate worsens both principal fit metrics.

## Reference peak detection

```matlab
fig = signalalign.diagnostics.plotPeakDetection( ...
    reference_signal, axis, reference_peak_table);
```

This helps verify that the fixed reference anchors originate from well-defined chromatographic landmarks.

## Saving figures in standard scripts

Create each figure once, register its handle and use the standard saver:

```matlab
out.figures.overview = ...
    signalalign.plotFinalAlignmentOverview(exported);

out.figures.metrics = ...
    signalalign.plotMetricImprovement(out);

saved = signalalign.saveAlignmentResults(out, config);
```

Do not call `exportgraphics`, `saveas`, `print` or `savefig` separately when `saveAlignmentResults` is responsible for export.

The saver creates figure directories lazily: no figures folder is created when no valid handle is registered.

## Figures in Live Scripts

For a tutorial-style `.mlx`:

```matlab
config.show_plots = false;
config.diagnostics.enable = false;

out = signalalign.runTwoStageAlignment(config);

saved = signalalign.saveAlignmentResults(out, config);

exported = signalalign.exportAlignmentResults(out, config);
figs = signalalign.plotFinalAlignmentOverview(exported);
```

Save the numerical results before creating figures, do not add the handles to `out.figures`, and allow the Live Editor to preserve the figures inside the document.

Use the standard `.m` example or the app when separate PNG and FIG files are required.

## Summary

A reliable visual assessment combines cohort maps, metric distributions, convergence, safety decisions and sample-level warps. No single figure is sufficient to validate an alignment.
