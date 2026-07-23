function results = benchmarkPeakDetectionParameters(base_config, grid)
%BENCHMARKPEAKDETECTIONPARAMETERS Benchmark peak-detection parameters.
%
% results = signalalign.dev.benchmarkPeakDetectionParameters(base_config, grid)
% evaluates combinations of peak-detection parameters by running the full
% two-stage SignalAlign pipeline for each parameter combination.
%
% This function is intended for development, sensitivity analysis and
% parameter tuning. It is not part of the standard alignment workflow and
% may be computationally expensive because each grid point triggers a full
% call to signalalign.runTwoStageAlignment.
%
% The benchmark summarizes how different peak-detection settings affect
% peak counts, affine prewarp behavior, lambda2 selection, NPTW convergence,
% rejection counts and final alignment quality.
%
% Inputs:
%   base_config - Baseline SignalAlign configuration structure. For each
%                 benchmark run, this structure is copied and selected
%                 peak-detection parameters are overwritten.
%
%   grid        - Optional structure defining the parameter grid. Required
%                 fields are:
%                   smooth_window
%                   min_peak_prominence_rel
%                   min_peak_distance
%
%                 Optional field:
%                   min_peak_width
%
%                 If grid is missing or empty, a small default grid is used.
%
% Output:
%   results     - Table with one row per benchmark run. It contains the
%                 tested parameter values, selected lambda2 and ambiguity status, peak-count
%                 summaries, affine-prewarp diagnostics, NPTW diagnostics
%                 and final alignment metrics.
%
% Notes:
%   Failed runs are retained in the output table with status = "failed" and
%   the corresponding error message. Successful runs have status = "ok".
%
%   This function does not modify base_config. It creates a local copy of
%   the configuration for each parameter combination.
%
%   Because this function runs the complete pipeline repeatedly, it is best
%   used on reduced test datasets or during development, not as a routine
%   user-facing analysis step.
%
% See also:
%   signalalign.runTwoStageAlignment,
%   signalalign.recommendPeakDetectionParameters,
%   signalalign.detect_peak_table,
%   signalalign.detectPeaksAll

if nargin < 2 || isempty(grid)

    grid = struct();

    grid.smooth_window = [5 7 9];
    grid.min_peak_prominence_rel = [0.0025 0.005 0.01];
    grid.min_peak_distance = [8 10 15];
    grid.min_peak_width = base_config.anchor.min_peak_width;

end

if ~isfield(grid, 'min_peak_width') || isempty(grid.min_peak_width)
    grid.min_peak_width = base_config.anchor.min_peak_width;
end

rows = {};

counter = 0;

nTotal = ...
    numel(grid.smooth_window) * ...
    numel(grid.min_peak_prominence_rel) * ...
    numel(grid.min_peak_distance) * ...
    numel(grid.min_peak_width);

fprintf('\nBenchmarking peak detection parameters\n');
fprintf('Number of runs = %d\n', nTotal);

for iSmooth = 1:numel(grid.smooth_window)

    for iProm = 1:numel(grid.min_peak_prominence_rel)

        for iDist = 1:numel(grid.min_peak_distance)

            for iWidth = 1:numel(grid.min_peak_width)

                counter = counter + 1;

                config = base_config;

                config.anchor.smooth_window = grid.smooth_window(iSmooth);
                config.anchor.min_peak_prominence_rel = ...
                    grid.min_peak_prominence_rel(iProm);
                config.anchor.min_peak_distance = ...
                    grid.min_peak_distance(iDist);
                config.anchor.min_peak_width = ...
                    grid.min_peak_width(iWidth);

                fprintf('\nRun %d/%d\n', counter, nTotal);
                fprintf('  smooth_window          = %g\n', ...
                    config.anchor.smooth_window);
                fprintf('  min_peak_prominence_rel = %.5g\n', ...
                    config.anchor.min_peak_prominence_rel);
                fprintf('  min_peak_distance      = %g\n', ...
                    config.anchor.min_peak_distance);
                fprintf('  min_peak_width         = %g\n', ...
                    config.anchor.min_peak_width);

                try

                    out = signalalign.runTwoStageAlignment(config);

                    Dpre = out.prewarp_model.details;
                    Dnptw = out.nptw_model.details;

                    is_identity = Dpre.search_mode == "identity";

                    peak_counts = cellfun(@height, out.peak_tables);

                    row = table();

                    row.run_id = counter;

                    row.smooth_window = config.anchor.smooth_window;
                    row.min_peak_prominence_rel = ...
                        config.anchor.min_peak_prominence_rel;
                    row.min_peak_distance = ...
                        config.anchor.min_peak_distance;
                    row.min_peak_width = ...
                        config.anchor.min_peak_width;

                    row.selected_lambda2 = out.selected_lambda2;
                    row.lambda_selection_ambiguous = ...
                        logical(out.lambda_resolution.ambiguous);
                    row.n_lambda_candidates = ...
                        numel(out.lambda_resolution.final_candidates);

                    row.n_peaks_median = median(peak_counts, 'omitnan');
                    row.n_peaks_min = min(peak_counts);
                    row.n_peaks_max = max(peak_counts);

                    row.n_identity_prewarps = sum(is_identity);
                    row.max_prewarp_block_nrmse = ...
                        max(Dpre.median_block_nrmse, [], 'omitnan');
                    row.median_prewarp_block_nrmse = ...
                        median(Dpre.median_block_nrmse, 'omitnan');

                    row.n_rejected = sum(Dnptw.nptw_rejected);
                    row.n_failed = sum(startsWith(Dnptw.status, "failed"));
                    row.n_nonconverged = sum(~Dnptw.converged & Dnptw.status == "ok");

                    row.median_corr_final = ...
                        median(Dnptw.corr_final, 'omitnan');
                    row.median_nrmse_final = ...
                        median(Dnptw.nrmse_final, 'omitnan');

                    row.max_nrmse_final = ...
                        max(Dnptw.nrmse_final, [], 'omitnan');
                    row.min_corr_final = ...
                        min(Dnptw.corr_final, [], 'omitnan');

                    row.status = "ok";
                    row.error_message = "";

                catch ME

                    row = table();

                    row.run_id = counter;

                    row.smooth_window = config.anchor.smooth_window;
                    row.min_peak_prominence_rel = ...
                        config.anchor.min_peak_prominence_rel;
                    row.min_peak_distance = ...
                        config.anchor.min_peak_distance;
                    row.min_peak_width = ...
                        config.anchor.min_peak_width;

                    row.selected_lambda2 = NaN;
                    row.lambda_selection_ambiguous = false;
                    row.n_lambda_candidates = NaN;

                    row.n_peaks_median = NaN;
                    row.n_peaks_min = NaN;
                    row.n_peaks_max = NaN;

                    row.n_identity_prewarps = NaN;
                    row.max_prewarp_block_nrmse = NaN;
                    row.median_prewarp_block_nrmse = NaN;

                    row.n_rejected = NaN;
                    row.n_failed = NaN;
                    row.n_nonconverged = NaN;

                    row.median_corr_final = NaN;
                    row.median_nrmse_final = NaN;
                    row.max_nrmse_final = NaN;
                    row.min_corr_final = NaN;

                    row.status = "failed";
                    row.error_message = string(ME.message);

                    fprintf('  FAILED: %s\n', ME.message);

                end

                rows{counter, 1} = row;

            end

        end

    end

end

results = vertcat(rows{:});

results = sortrows(results, ...
    {'status', ...
     'n_rejected', ...
     'n_identity_prewarps', ...
     'median_nrmse_final', ...
     'max_prewarp_block_nrmse'}, ...
    {'descend', ...
     'ascend', ...
     'ascend', ...
     'ascend', ...
     'ascend'});

end