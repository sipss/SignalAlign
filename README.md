# SignalAlign

SignalAlign is a MATLAB toolbox for chromatographic signal alignment. It combines constrained affine initialization with regularized non-parametric time warping (NPTW). The workflow includes reference and anchor selection, cohort-wide selection of the curvature-regularization parameter (λ₂), sample-level assessment, and diagnostic visualization.

## Software requirements

- MATLAB R2024b (version used to develop and evaluate the toolbox).
- Parallel Computing Toolbox for parallel execution of alignment computations.
- Signal Processing Toolbox when Savitzky–Golay smoothing is selected as a preprocessing option.

The default peak-detection preprocessing uses a moving-mean smoother; Savitzky–Golay smoothing is optional. The exact toolbox requirements of individual configurations should be checked against the functions they invoke.

## Installation

Clone or download the repository and add its **root directory** to the MATLAB path:

```matlab
addpath('path/to/signal-align');
```

Do not add `+signalalign` or its internal directories individually. Check that MATLAB resolves the package:

```matlab
which signalalign.runTwoStageAlignment -all
```

## Quick start

Input data must be supplied as a CSV matrix with one chromatogram per row and one time point per column. From the repository root, the included example data can be processed as follows:

```matlab
project_root = pwd;  % Run from the signal-align repository root
addpath(project_root);

config = signalalign.defaultConfig();
config.input_file = fullfile(project_root, 'data', 'ric.csv');
config.output_folder = fullfile(project_root, 'results', 'my_run');

out = signalalign.runTwoStageAlignment(config);
saved = signalalign.saveAlignmentResults(out, config);
```

The pipeline selects a reference chromatogram and fixed anchors, estimates a constrained affine initialization, selects a cohort-level λ₂, performs NPTW refinement, and applies sample-level validation and identity-competition decisions. The final output may retain an affine or alternative accepted alignment rather than an NPTW estimate for every sample.

## Complete worked example

The recommended first run is:

```text
examples/scripts/SignalAlign_Example.m
```

From the repository root, execute:

```matlab
addpath(pwd);
run(fullfile('examples', 'scripts', 'SignalAlign_Example.m'));
```

The example locates the installed package using `which('signalalign.defaultConfig')`, reads `data/ric.csv`, and creates a timestamped directory under `results/`. It reports the selected reference and anchors, λ₂ selection, Raw/Affine/Final NRMSE, convergence and final validation, identity competition, and sample-level diagnostics. It registers MATLAB figure handles and exports numerical results and figures using `signalalign.saveAlignmentResults`.

An interactive version is available at:

```text
examples/livescripts/SignalAlign_Example.mlx
```

The Live Script retains figures in the Live Editor, whereas the conventional script saves figures alongside its numerical outputs.

## MATLAB application

The interactive interface is provided in:

```text
apps/SignalAlignApp.mlapp
```

Open the `.mlapp` file in MATLAB App Designer or run the application in MATLAB. The application uses the same alignment pipeline as the programmatic interface. See [SignalAlign app](docs/signalalign_app.md) for usage and interpretation.

## Main API

| Function | Purpose |
|---|---|
| `signalalign.defaultConfig` | Create the pipeline configuration |
| `signalalign.runTwoStageAlignment` | Run the complete alignment workflow |
| `signalalign.saveAlignmentResults` | Save numerical results and registered figures |
| `signalalign.loadMatrixCsv` | Load chromatographic data from CSV |
| `signalalign.plotFinalAlignmentOverview` | Display Raw, Affine, and Final alignment overviews |
| `signalalign.plotMetricImprovement` | Compare stage-level performance metrics |
| `signalalign.plotConvergenceSummary` | Inspect convergence and validation |
| `signalalign.plotSampleAlignmentDiagnostics` | Inspect individual aligned samples |
| `signalalign.plotRejectedSamples` | Inspect samples for which an alternative alignment was retained |

Additional diagnostic and internal functions reside in `+signalalign/+diagnostics/` and other package files. They are documented separately where relevant.

## Documentation

The editable documentation is in `docs/`, with locally browsable HTML files in `html/`. Recommended starting points:

- [Getting started](docs/getting_started.md)
- [Pipeline overview](docs/pipeline_overview.md)
- [Configuration reference](docs/configuration_reference.md)
- [Affine initialization](docs/affine_prewarp.md)
- [Cohort-wide λ₂ selection](docs/lambda2_selection.md)
- [Examples and diagnostics](docs/examples_and_diagnostics.md)
- [Visualization guide](docs/visualization_guide.md)
- [MATLAB app](docs/signalalign_app.md)
- [Theoretical background](docs/theoretical_background.md)

## Repository layout

```text
+signalalign/          MATLAB package and alignment functions
apps/                  MATLAB application
data/                  Example chromatographic data
docs/                  Markdown documentation
examples/scripts/      Executable MATLAB example
examples/livescripts/  Interactive Live Script
html/                  HTML documentation
results/               Generated results
```

## Citation

Software citation metadata is provided in `CITATION.cff`. Cite the accompanying research article when applicable. The software citation metadata should be checked for the final release version and date before publication.

## License

SignalAlign is distributed under the BSD 3-Clause License. See [LICENSE.txt](LICENSE.txt).
