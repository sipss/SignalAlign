function [figs, sampleIdxRejected] = plotRejectedSamples(result)
%PLOTREJECTEDSAMPLES Plot samples for which the affine result was retained.
%
% [figs, sampleIdxRejected] = signalalign.plotRejectedSamples(result)
% generates one diagnostic figure for each sample whose NPTW refinement was
% rejected by the final validation step. The input may be either:
%
%   * the complete output returned by signalalign.runTwoStageAlignment, or
%   * the user-facing structure returned by exportAlignmentResults.
%
% Each figure compares the sample with the selected reference at the three
% user-facing stages of SignalAlign:
%
%   1. Raw
%   2. Affine
%   3. Final
%
% For these samples, the final signal normally coincides with the affine
% result because the NPTW refinement was not accepted. Internal NPTW
% candidates are not displayed.
%
% Outputs:
%   figs              - Column vector of figure handles, one per sample.
%   sampleIdxRejected - Column vector of rejected sample indices.
%
% If no samples were rejected, both outputs are empty and no figure is
% created.
%
% See also: signalalign.plotConvergenceSummary,
% signalalign.plotSampleAlignmentDiagnostics,
% signalalign.plotFinalAlignmentOverview

[data, details, refSignal, fixedAnchors] = unpackResult(result);

if isempty(details) || ~istable(details)
    error('The final NPTW details table is not available.');
end

if ~ismember('nptw_rejected', details.Properties.VariableNames)
    error('The nptw_rejected column is not available.');
end

status = strings(height(details), 1);
if ismember('status', details.Properties.VariableNames)
    status = string(details.status);
end

rejected_rows = find(logical(details.nptw_rejected) & ...
    ~startsWith(status, "failed"));

if isempty(rejected_rows)
    fprintf('\nNo samples retained the affine result after NPTW validation.\n');
    figs = gobjects(0);
    sampleIdxRejected = zeros(0, 1);
    return;
end

t = data.time;
if isempty(t)
    t = 1:size(data.raw, 2);
end
t = t(:).';

fixedAnchorTimes = anchorIndicesToTimes(fixedAnchors, t);

figs = gobjects(numel(rejected_rows), 1);
sampleIdxRejected = zeros(numel(rejected_rows), 1);

for k = 1:numel(rejected_rows)
    row = rejected_rows(k);
    sampleIdx = details.sample_idx(row);
    sampleIdxRejected(k) = sampleIdx;

    figs(k) = figure( ...
        'Name', sprintf('Affine retained for sample %d', sampleIdx), ...
        'Color', 'w');

    tiledlayout(3, 1, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    nexttile;
    plotComparison(t, data.raw(sampleIdx, :), refSignal, fixedAnchorTimes);
    ylabel('Intensity (A.U.)');
    title(sprintf('Sample %d - Raw', sampleIdx));

    nexttile;
    plotComparison(t, data.affine(sampleIdx, :), refSignal, fixedAnchorTimes);
    ylabel('Intensity (A.U.)');
    title(sprintf('Affine | NRMSE = %.4f', details.nrmse_affine(row)));

    nexttile;
    plotComparison(t, data.final(sampleIdx, :), refSignal, fixedAnchorTimes);
    ylabel('Intensity (A.U.)');
    xlabel('Time');
    title(sprintf(['Final | NRMSE = %.4f | NPTW rejected; ', ...
        'affine result retained'], details.nrmse_final(row)));
end

end

function [data, details, refSignal, fixedAnchors] = unpackResult(result)
%UNPACKRESULT Support both internal and exported SignalAlign structures.

if isstruct(result) && ...
        isfield(result, 'nptw_model') && ...
        isfield(result, 'prewarp_model') && ...
        isfield(result, 'data') && ...
        isfield(result, 'ref_model')

    data.raw = result.data.signals;
    data.affine = result.prewarp_model.prewarped_signals;
    data.final = result.nptw_model.aligned_signals;

    if isfield(result.data, 'axis')
        data.time = result.data.axis;
    else
        data.time = [];
    end

    details = result.nptw_model.details;
    refSignal = result.ref_model.reference_signal(:).';

    if isfield(result.ref_model, 'fixed_anchors')
        fixedAnchors = result.ref_model.fixed_anchors;
    elseif isfield(result.ref_model, 'fixed_ref_early') && ...
            isfield(result.ref_model, 'fixed_ref_late')
        fixedAnchors = [ ...
            result.ref_model.fixed_ref_early, ...
            result.ref_model.fixed_ref_late];
    else
        fixedAnchors = [];
    end

elseif isstruct(result) && ...
        isfield(result, 'alignment') && ...
        isfield(result, 'reference') && ...
        isfield(result, 'data')

    data.raw = result.data.raw;
    data.affine = result.data.prewarped;
    data.final = result.data.aligned;

    if isfield(result.data, 'time')
        data.time = result.data.time;
    else
        data.time = [];
    end

    details = result.alignment.nptw_details;
    refSignal = result.reference.signal(:).';

    if isfield(result, 'anchors') && isfield(result.anchors, 'fixed')
        fixedAnchors = result.anchors.fixed;
    else
        fixedAnchors = [];
    end

else
    error(['Input must be the output of runTwoStageAlignment or ', ...
        'exportAlignmentResults.']);
end

if ~isequal(size(data.raw), size(data.affine), size(data.final))
    error('Raw, affine and final signal matrices must have the same size.');
end

end

function plotComparison(t, signal, refSignal, fixedAnchors)
%PLOTCOMPARISON Plot one signal together with the reference and anchors.

plot(t, signal, 'LineWidth', 1);
hold on;
plot(t, refSignal, 'k', 'LineWidth', 2);

for i = 1:numel(fixedAnchors)
    xline(fixedAnchors(i), '--k', 'LineWidth', 1.2, ...
        'HandleVisibility', 'off');
end

hold off;
axis tight;
grid on;
box on;
legend({'Sample', 'Reference'}, 'Location', 'best');

end

function fixedAnchorTimes = anchorIndicesToTimes(fixedAnchors, t)
%ANCHORINDICESTOTIMES Convert fixed-anchor indices into axis values.

fixedAnchorTimes = [];
if isempty(fixedAnchors)
    return;
end

idx = round(fixedAnchors(:).');
idx = idx(idx >= 1 & idx <= numel(t));
fixedAnchorTimes = t(idx);

end
