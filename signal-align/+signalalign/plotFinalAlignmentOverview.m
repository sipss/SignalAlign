function figs = plotFinalAlignmentOverview(exported)
%PLOTFINALALIGNMENTOVERVIEW Plot an overview of the final alignment result.
%
% figs = signalalign.plotFinalAlignmentOverview(exported) creates summary
% figures comparing the main stages of the SignalAlign alignment workflow:
% raw signals, affine-prewarped signals and final aligned signals.
%
% This function is intended for visual diagnostics and reporting. It does
% not compute, modify or validate any alignment result. It uses the
% user-facing structure returned by signalalign.exportAlignmentResults.
%
% Input:
%   exported - User-facing result structure returned by
%              signalalign.exportAlignmentResults.
%
% Output:
%   figs     - Structure containing handles to the generated figures:
%                figs.maps   image overview of raw, affine-prewarped and
%                            final aligned signals
%                figs.curves overlaid chromatographic profiles for accepted
%                            samples
%
% Description:
%   The map figure displays the complete alignment progression using three
%   stacked image plots:
%
%     1. raw input signals
%     2. affine-prewarped signals
%     3. final aligned signals after NPTW refinement and validation
%
%   The curve figure shows the same progression as overlaid chromatographic
%   profiles. When available, samples rejected at the NPTW stage are excluded
%   from these visual summaries so that the plots focus on the accepted final
%   alignment.
%
%   The selected reference signal and fixed reference anchors are included
%   when available to support visual interpretation.
%
% Notes:
%   This function expects the simplified exported structure rather than the
%   full internal output returned by signalalign.runTwoStageAlignment.
%
% See also:
%   signalalign.exportAlignmentResults, signalalign.runTwoStageAlignment

Xraw = exported.data.raw;
Xpre = exported.data.prewarped;
Xali = exported.data.aligned;

if isempty(Xraw) || isempty(Xpre) || isempty(Xali)
    error('Missing raw, prewarped or aligned data in exported structure.');
end

t = exported.data.time;

if isempty(t)
    t = 1:size(Xraw, 2);
end

t = t(:).';

nSamples = size(Xraw, 1);

accepted_idx = getAcceptedSampleIdx(exported, nSamples);

Xraw_acc = Xraw(accepted_idx, :);
Xpre_acc = Xpre(accepted_idx, :);
Xali_acc = Xali(accepted_idx, :);

refSignal = exported.reference.signal;

if isempty(refSignal)
    refSignal = Xraw(exported.reference.index, :);
end

refSignal = refSignal(:).';

fixedAnchors = getFixedAnchorTimes(exported, t);

%% Common color scale for accepted-sample maps

allValues = [Xraw_acc(:); Xpre_acc(:); Xali_acc(:)];
climValues = prctile(allValues, [1 99]);

figs = struct();

%% Figure 1: image maps

figs.maps = figure( ...
    'Name', 'SignalAlign alignment maps', ...
    'Color', 'w');

tiledlayout(3, 1, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

nexttile;
imagesc(t, 1:size(Xraw_acc, 1), Xraw_acc);
axis tight;
set(gca, 'YDir', 'normal');
clim(climValues);
colorbar;
drawVerticalAnchors(fixedAnchors);
ylabel('Sample');

nexttile;
imagesc(t, 1:size(Xpre_acc, 1), Xpre_acc);
axis tight;
set(gca, 'YDir', 'normal');
clim(climValues);
colorbar;
drawVerticalAnchors(fixedAnchors);
ylabel('Sample');

nexttile;
imagesc(t, 1:size(Xali_acc, 1), Xali_acc);
axis tight;
set(gca, 'YDir', 'normal');
clim(climValues);
colorbar;
drawVerticalAnchors(fixedAnchors);
xlabel('Time (s)');
ylabel('Sample');

%% Figure 2: overlaid curves

figs.curves = figure( ...
    'Name', 'SignalAlign chromatogram curves', ...
    'Color', 'w');

tiledlayout(3, 1, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

nexttile;
plotChromatogramsWithReference(t, Xraw_acc, refSignal, fixedAnchors);
ylabel('Intensity (A.U.)');

nexttile;
plotChromatogramsWithReference(t, Xpre_acc, refSignal, fixedAnchors);
ylabel('Intensity (A.U.)');

nexttile;
plotChromatogramsWithReference(t, Xali_acc, refSignal, fixedAnchors);
xlabel('Time (s)');
ylabel('Intensity (A.U.)');

end

function plotChromatogramsWithReference(t, X, refSignal, fixedAnchors)
%PLOTCHROMATOGRAMSWITHREFERENCE Plot chromatograms with reference and anchors.

plot(t, X.', ...
    'LineWidth', 0.5);

hold on;

plot(t, refSignal, ...
    'k', ...
    'LineWidth', 2);

drawVerticalAnchors(fixedAnchors);

hold off;

axis tight;
grid on;

end

function drawVerticalAnchors(fixedAnchors)
%DRAWVERTICALANCHORS Draw fixed reference-anchor positions when available.

if isempty(fixedAnchors)
    return;
end

hold on;

for k = 1:numel(fixedAnchors)
    xline(fixedAnchors(k), ...
        '--k', ...
        'LineWidth', 1.2);
end

hold off;

end

function accepted_idx = getAcceptedSampleIdx(exported, nSamples)
%GETACCEPTEDSAMPLEIDX Return samples not rejected at the NPTW stage.

accepted_idx = (1:nSamples)';

if ~isfield(exported, 'alignment') || ...
        ~isfield(exported.alignment, 'nptw_details') || ...
        isempty(exported.alignment.nptw_details)
    return;
end

details = exported.alignment.nptw_details;

if ~istable(details)
    return;
end

if any(strcmp(details.Properties.VariableNames, 'nptw_rejected'))
    rejected = logical(details.nptw_rejected);
    accepted_idx = find(~rejected);
end

end

function fixedAnchorTimes = getFixedAnchorTimes(exported, t)
%GETFIXEDANCHORTIMES Convert fixed anchor indices to axis coordinates.

fixedAnchorTimes = [];

if ~isfield(exported, 'anchors') || ...
        ~isfield(exported.anchors, 'fixed') || ...
        isempty(exported.anchors.fixed)
    return;
end

fixedAnchorIdx = round(exported.anchors.fixed);
fixedAnchorIdx = fixedAnchorIdx(:).';

valid = fixedAnchorIdx >= 1 & fixedAnchorIdx <= numel(t);
fixedAnchorIdx = fixedAnchorIdx(valid);

fixedAnchorTimes = t(fixedAnchorIdx);

end