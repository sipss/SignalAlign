function figs = plotSampleAlignmentDiagnostics(out, sample_idx)
%PLOTSAMPLEALIGNMENTDIAGNOSTICS Plot detailed diagnostics for one sample.
%
% figs = signalalign.plotSampleAlignmentDiagnostics(out, sample_idx)
% creates diagnostic figures for a single sample processed by the
% SignalAlign workflow.
%
% This function is intended for detailed visual inspection of one sample.
% It compares the selected reference signal with the raw sample, the
% affine-prewarped signal, and the final aligned signal.
%
% It also displays the corresponding warp functions and local warp-slope
% diagnostics, allowing the user to assess how the sample was aligned and
% whether the final accepted warp is plausible.
%
% Inputs:
%   out        - Internal output structure returned by
%                signalalign.runTwoStageAlignment.
%
%   sample_idx - Index of the sample to inspect.
%
% Output:
%   figs       - Structure containing handles to the generated figures:
%                  figs.signals  signal comparison figure
%                  figs.warps    identity, affine and final warp functions
%                  figs.slopes   local warp-slope diagnostics
%
% Description:
%   The signal figure compares:
%     * reference signal
%     * raw sample
%     * affine prewarp result
%     * final result
%
%   The warp figure compares:
%     * identity warp
%     * affine warp
%     * final warp
%
%   The slope figure compares first differences of the above warp functions,
%   which are useful to inspect local expansion/compression behaviour.
%
% Notes:
%   This is an advanced diagnostic function for per-sample inspection. For
%   a global overview of the dataset, use
%   signalalign.plotFinalAlignmentOverview.
%
%   The function operates directly on the internal output structure because
%   it requires detailed per-sample information from the affine prewarp and
%   NPTW stages.
%
% See also:
%   signalalign.runTwoStageAlignment,
%   signalalign.plotFinalAlignmentOverview,
%   signalalign.plotMetricImprovement

x_ref = out.ref_model.reference_signal(:)';

Xraw = out.data.signals;
Xaff = out.prewarp_model.prewarped_signals;

Xfinal = out.nptw_model.aligned_signals;

Waff = out.prewarp_model.warps;
Wfinal = out.nptw_model.total_warps;

details = out.nptw_model.details;

row = details(details.sample_idx == sample_idx, :);

if isempty(row)
    error('Sample not found.');
end

nTime = size(Xraw, 2);

if isfield(out.data, 'axis') && ~isempty(out.data.axis)
    t = out.data.axis(:)';
else
    t = 1:nTime;
end

Waff_time = indexWarpToTimeWarp(Waff(sample_idx,:), t);
Wfinal_time = indexWarpToTimeWarp(Wfinal(sample_idx,:), t);

figs = struct();

%% Figure 1: signal comparison

figs.signals = figure( ...
    'Name', sprintf('Sample %d - signals', sample_idx), ...
    'Color', 'w');

plot(t, x_ref, ...
    'k', ...
    'LineWidth', 2);

hold on;

plot(t, Xraw(sample_idx,:), ...
    'Color', [0.7 0.7 0.7], ...
    'LineWidth', 1);

plot(t, Xaff(sample_idx,:), ...
    'b', ...
    'LineWidth', 1.5);

plot(t, Xfinal(sample_idx,:), ...
    'g', ...
    'LineWidth', 1.2);

drawFixedAnchors(out, t);

hold off;

legend( ...
    'Reference', ...
    'Raw', ...
    'Affine prewarp', ...
    'Final', ...
    'Location', 'best');

title(sprintf('Signal alignment - sample %d', sample_idx), ...
    'Interpreter', 'none');

xlabel('Time (s)');
ylabel('Intensity (A.U.)');

axis tight;
grid on;

%% Figure 2: warp functions

figs.warps = figure( ...
    'Name', sprintf('Sample %d - warps', sample_idx), ...
    'Color', 'w');

plot(t, t, ...
    'k:', ...
    'LineWidth', 1.5);

hold on;

plot(t, Waff_time, ...
    'b', ...
    'LineWidth', 1.5);

plot(t, Wfinal_time, ...
    'g', ...
    'LineWidth', 1.2);

drawFixedAnchors(out, t);

hold off;

legend( ...
    'Identity', ...
    'Affine warp', ...
    'Final warp', ...
    'Location', 'best');

title(sprintf('Warp diagnostics - sample %d', sample_idx), ...
    'Interpreter', 'none');

xlabel('Time (s)');
ylabel('Warped time (s)');

axis tight;
grid on;

%% Figure 3: local warp slope

dw_aff = diff(Waff_time);
dw_final = diff(Wfinal_time);

t_mid = t(1:end-1);

figs.slopes = figure( ...
    'Name', sprintf('Sample %d - local warp slope', sample_idx), ...
    'Color', 'w');

plot(t_mid, dw_aff, ...
    'b', ...
    'LineWidth', 1.2);

hold on;

plot(t_mid, dw_final, ...
    'g', ...
    'LineWidth', 1.2);

yline(0, 'k:');

drawFixedAnchors(out, t);

hold off;

legend( ...
    'Affine slope', ...
    'Final slope', ...
    'Zero slope', ...
    'Location', 'best');

title(sprintf('Local warp slope - sample %d', sample_idx), ...
    'Interpreter', 'none');

xlabel('Time (s)');
ylabel('\Delta warped time (s)');

axis tight;
grid on;

end

function timeWarp = indexWarpToTimeWarp(indexWarp, t)
%INDEXWARPToTIMEWARP Convert an index-based warp to axis coordinates.

indexWarp = max(indexWarp, 1);
indexWarp = min(indexWarp, numel(t));

timeWarp = interp1( ...
    1:numel(t), ...
    t, ...
    indexWarp, ...
    'linear', ...
    'extrap');

end

function drawFixedAnchors(out, t)
%DRAWFIXEDANCHORS Draw fixed reference-anchor positions when available.

if ~isfield(out, 'ref_model')
    return;
end

if ~isfield(out.ref_model, 'fixed_ref_early') || ...
        ~isfield(out.ref_model, 'fixed_ref_late')
    return;
end

idx = [ ...
    out.ref_model.fixed_ref_early, ...
    out.ref_model.fixed_ref_late];

idx = round(idx);
idx = idx(idx >= 1 & idx <= numel(t));

anchorTimes = t(idx);

for k = 1:numel(anchorTimes)
    xline(anchorTimes(k), ...
        '--k', ...
        'LineWidth', 1.2);
end

end