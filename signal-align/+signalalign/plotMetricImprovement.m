function [figs, metrics] = plotMetricImprovement(out)
%PLOTMETRICIMPROVEMENT Compare raw, affine and final NRMSE distributions.
%
% figs = signalalign.plotMetricImprovement(out)
% [figs, metrics] = signalalign.plotMetricImprovement(out)
%
% visualizes the NRMSE distribution relative to the selected reference at
% the three user-facing stages of SignalAlign:
%
%   1. Raw
%   2. Affine
%   3. Final
%
% Correlation is still computed and retained in the returned metrics table,
% but it is not plotted because well-aligned chromatographic cohorts often
% saturate close to one and the resulting histogram adds little practical
% information.
%
% Internal NPTW candidates are deliberately omitted. They are useful for
% algorithmic diagnostics, but are not a separate result that users need to
% interpret in the standard workflow or app.
%
% The selected reference is excluded from the distribution because its
% trivial NRMSE=0 value would distort the histogram.
%
% Input:
%   out - Complete output returned by signalalign.runTwoStageAlignment.
%
% Outputs:
%   figs    - Structure with figure handles:
%               figs.nrmse
%             For backward compatibility, figs.correlation is present as
%             an empty graphics array.
%   metrics - Per-sample table returned by
%             signalalign.computeAlignmentStageMetrics.
%
% See also: signalalign.computeAlignmentStageMetrics,
% signalalign.plotFinalAlignmentOverview

if isfield(out, 'stage_metrics') && istable(out.stage_metrics)
    metrics = out.stage_metrics;
else
    metrics = signalalign.computeAlignmentStageMetrics(out);
end

figs = struct();
figs.correlation = gobjects(0);

nrmse_values = [ ...
    metrics.nrmse_raw; ...
    metrics.nrmse_affine; ...
    metrics.nrmse_final];

nrmse_edges = make_common_edges(nrmse_values, 25);

figs.nrmse = figure( ...
    'Name', 'NRMSE distributions: raw, affine and final', ...
    'Color', 'w');

histogram(metrics.nrmse_raw, nrmse_edges, 'FaceAlpha', 0.45);
hold on;
histogram(metrics.nrmse_affine, nrmse_edges, 'FaceAlpha', 0.45);
histogram(metrics.nrmse_final, nrmse_edges, 'FaceAlpha', 0.45);

xlabel('NRMSE relative to reference');
ylabel('Number of samples');
title('Alignment error across processing stages');
legend('Raw', 'Affine', 'Final', 'Location', 'best');
grid on;
box on;

end

function edges = make_common_edges(values, n_bins)
%MAKE_COMMON_EDGES Build shared histogram edges for fair comparison.

values = values(isfinite(values));

if isempty(values)
    edges = linspace(0, 1, n_bins + 1);
    return;
end

lo = min(values);
hi = max(values);

if hi <= lo
    pad = max(abs(lo), 1) * 1e-6;
    lo = lo - pad;
    hi = hi + pad;
end

padding = 0.02 * (hi - lo);
lo = lo - padding;
hi = hi + padding;

edges = linspace(lo, hi, n_bins + 1);

end
