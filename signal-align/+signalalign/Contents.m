% SignalAlign Toolbox
%
% Main workflow
%   defaultConfig                  - Create the default configuration structure.
%   runTwoStageAlignment           - Run affine prewarp, cohort λ2 selection, NPTW and final safety.
%   saveAlignmentResults           - Save numerical results, configuration and figures.
%   loadMatrixCsv                  - Load a chromatogram matrix from a CSV file.
%
% Public visualization
%   plotFinalAlignmentOverview     - Compare raw, affine and final alignments.
%   plotMetricImprovement          - Plot Raw/Affine/Final NRMSE improvement.
%   plotConvergenceSummary         - Summarize final NPTW convergence.
%   plotSampleAlignmentDiagnostics - Inspect one sample and its warps.
%   plotRejectedSamples            - Inspect samples that retained the affine result.
%
% Advanced namespaces
%   signalalign.diagnostics        - Optional advanced diagnostic plots.
%   signalalign.dev                - Development and benchmarking utilities.
%
% Lower-level functions in this package support the main workflow and are not
% considered part of the stable user-facing API.
