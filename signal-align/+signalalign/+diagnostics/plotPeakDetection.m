function fig = plotPeakDetection(signal, axis_values, peak_table)
%PLOTPEAKDETECTION Plot one signal and its detected peaks.
%
% fig = signalalign.diagnostics.plotPeakDetection(signal, axis_values, peak_table)
% plots a single signal together with the peaks stored in peak_table.
%
% This function is intended as a lightweight visual diagnostic for checking
% whether the peak-detection parameters identify plausible chromatographic
% peaks. It does not modify the signal, recompute peaks or affect the
% SignalAlign pipeline.
%
% Inputs:
%   signal      - Signal vector to plot.
%
%   axis_values - Signal axis values. This can be a time axis, retention
%                 index axis or the default index grid.
%
%   peak_table  - Table of detected peaks, typically returned by
%                 signalalign.detect_peak_table. It is expected to contain:
%                   idx
%                   height_raw
%
% Output:
%   fig         - Figure handle.
%
% Notes:
%   Peak locations are stored in peak_table.idx as signal indices. They are
%   converted to axis_values before plotting so that the markers are aligned
%   with the displayed x-axis.
%
% See also:
%   signalalign.detect_peak_table,
%   signalalign.detectPeaksAll,
%   signalalign.prepare_signal_for_peak_detection

signal = signal(:);
axis_values = axis_values(:);

if numel(axis_values) ~= numel(signal)
    error('axis_values and signal must have the same number of elements.');
end

fig = figure;

plot(axis_values, signal, ...
    'LineWidth', 1);

hold on;

if ~isempty(peak_table) && height(peak_table) > 0

    idx = round(peak_table.idx(:));

    valid = idx >= 1 & idx <= numel(axis_values);

    idx = idx(valid);
    ypk = peak_table.height_raw(valid);

    xpk = axis_values(idx);

    plot(xpk, ypk, ...
        'ro', ...
        'MarkerSize', 8);

end

hold off;

xlabel('Axis');
ylabel('Signal');
title('Peak detection');
grid on;

end