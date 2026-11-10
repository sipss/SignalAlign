# SignalAlign app

## Purpose

The SignalAlign app provides a graphical interface to the same pipeline implemented by:

```matlab
signalalign.runTwoStageAlignment
```

It is intended for interactive configuration, execution, visual inspection and export without requiring the user to write a complete script.

## Relationship with the MATLAB API

The app is an interface, not a separate algorithm. It uses the same:

- default configuration;
- reference and fixed-anchor selection;
- affine prewarp;
- cohort-wide $$\lambda_2$$ selector;
- NPTW implementation;
- identity competition;
- final validation;
- result-saving functions.

A result produced by the app should therefore be interpreted with the same Raw/Affine/Final definitions as a result produced by a script.

## Typical workflow

1. select the input CSV;
2. select the output folder;
3. review or modify configuration options;
4. run the complete pipeline;
5. inspect the overview and diagnostics;
6. save the numerical results and figures.

The app should not be used to search manually for a visually attractive result without preserving the configuration that produced it.

## Automatic $$\lambda_2$$ selection

By default, the app runs the cohort-wide candidate sweep and selects one global value using cohort geometry.

The selected value is not obtained from temporal cross-validation. It is based on paired comparisons of complete aligned chromatograms.

When several admissible candidates remain, the conservative ambiguity rule selects the largest value and retains the alternatives in the result structure.

## Relationship with the worked example

The main example:

```text
examples/scripts/SignalAlign_Example.m
examples/livescripts/SignalAlign_Example.mlx
```

provides the most complete explanation of the outputs displayed by the app.

Use the example to understand:

- reference and anchor selection;
- cohort-wide regularization selection;
- convergence;
- affine retention;
- identity competition;
- sample diagnostics.

## When scripts are preferable

Use a standard `.m` script when:

- strict reproducibility is required;
- many datasets must be processed;
- the configuration must be version controlled;
- custom figures or downstream analyses are needed;
- the run must be integrated into a larger workflow.

Use the app when interactive exploration and immediate visual review are more important.

## Saving

The app should save through `signalalign.saveAlignmentResults`, which exports:

- aligned signals;
- affine, fine and total warps;
- configuration;
- run summary;
- $$\lambda_2$$ selection tables;
- per-sample diagnostics;
- MATLAB session files;
- valid registered figures.

Figure folders are created only when figures are actually available for export.

## Interpretation

The main stages are:

- **Raw**: original signals;
- **Affine**: signals after constrained global initialization;
- **Final**: accepted result after NPTW, affine retention and identity competition.

Final should not be interpreted as “NPTW always accepted.” It is the end of the complete safety-aware pipeline.

## Summary

The app offers interactive access to the same reproducible algorithm exposed by the MATLAB functions. Its outputs and decisions should be interpreted using the same documentation as the script workflow.
