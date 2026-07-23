# Examples and diagnostics

## Main worked example

SignalAlign provides one complete user-facing workflow in two formats:

```text
examples/scripts/SignalAlign_Example.m
examples/livescripts/SignalAlign_Example.mlx
```

Both versions run the complete `ric` workflow and cover:

- portable project-root detection;
- configuration;
- affine reference and anchor inspection;
- cohort-wide $$\lambda_2$$ selection;
- Raw/Affine/Final overview;
- NRMSE improvement;
- convergence and final validation;
- identity competition;
- one informative sample;
- samples retaining the affine result;
- result saving.

The `.m` script is intended for reproducible execution and export. The `.mlx` file is intended for guided interpretation.

Additional numbered files may remain in the repository as development examples, but the unnumbered complete example is the recommended user entry point.

## Standard script and Live Script behaviour

### Standard `.m`

The standard script:

1. runs the pipeline with automatic plotting disabled;
2. creates each desired figure explicitly;
3. stores the handles in `out.figures`;
4. calls `signalign.saveAlignmentResults`;
5. saves PNG and FIG files in the corresponding output subfolders.

### Live Script `.mlx`

The Live Script:

1. runs the pipeline with automatic plotting disabled;
2. computes and saves numerical results before plotting;
3. creates each figure once;
4. leaves figures embedded in the Live Editor;
5. does not register the handles in `out.figures`;
6. therefore does not create a figures folder.

This separation avoids duplicated figures and Live Editor graphics warnings.

## Main diagnostic questions

### Was the global initialization plausible?

Inspect:

```matlab
out.ref_model
out.slope_model
out.prewarp_model.details
```

and the reference peak-detection figure.

Questions:

- Are the fixed anchors temporally well separated?
- Do they cover informative regions?
- Are sample slopes and shifts plausible?
- Were identity safety or rescue mechanisms activated?

### How was $$\lambda_2$$ selected?

Inspect:

```matlab
out.lambda_sweep.summary
out.lambda_selection.summary
out.lambda_resolution
```

The most important fields are:

```matlab
selected_lambda2
source
ambiguous
final_candidates
alternatives
```

Do not interpret the advanced diagnostic as a single objective-function curve. The selector combines several paired geometric criteria.

### Did NPTW improve the cohort?

Use:

```matlab
[figs, stage_metrics] = signalalign.plotMetricImprovement(out);
```

and compare the Raw, Affine and Final distributions.

The Affine stage measures the effect of global initialization. Final includes the selected NPTW solution, affine retention and identity competition.

### Did the solver converge?

Use:

```matlab
figs = signalalign.plotConvergenceSummary(out);
```

A sample can reach the iteration limit and still produce an accepted result. Convergence and final acceptance answer different questions.

### Which samples retained the affine result?

Use:

```matlab
[figs, rejected_idx] = signalalign.plotRejectedSamples(out);
```

These are samples for which the NPTW candidate was worse than the affine result in both NRMSE and correlation beyond the internal tolerances.

Affine retention is a safety decision, not necessarily a pipeline failure.

### What did identity competition change?

Use:

```matlab
fig = signalalign.diagnostics.plotIdentityCompetitionOverview(out);
```

and inspect:

```matlab
out.nptw_model.identity_competition
```

Identity competition occurs after global $$\lambda_2$$ selection and compares safer sample-level alternatives.

### What happened to one difficult sample?

Use:

```matlab
figs = signalalign.plotSampleAlignmentDiagnostics(out, sample_idx);
```

This view combines signals, warps and local slope behaviour.

Questions:

- Was the affine starting point useful?
- Did the NPTW candidate add a plausible local correction?
- Which solution became Final?
- Are large movements associated with chromatographic activity?
- Is the total warp smooth and monotonic?

## Numerical outputs

`signalign.computeAlignmentStageMetrics` provides one table comparing:

- `nrmse_raw`;
- `nrmse_affine`;
- `nrmse_final`;
- corresponding correlations and stage decisions when available.

`signalign.summarizeAlignmentResults` provides run-level counts and medians.

Per-sample NPTW details are stored in:

```matlab
out.nptw_model.details
```

The identity-competition table is stored separately in:

```matlab
out.nptw_model.identity_competition
```

## Recommended diagnostic workflow

1. inspect the complete overview;
2. verify reference and fixed anchors;
3. compare Raw/Affine/Final NRMSE;
4. inspect the $$\lambda_2$$ candidate set and ambiguity;
5. review convergence and affine retention;
6. review identity competition;
7. inspect representative difficult samples;
8. save the complete session before changing parameters.

## Development validation scripts

The `validation/` folder contains scripts used to study preprocessing and methodological behaviour. They are not the recommended user tutorial and should not be treated as an alternative public workflow.
