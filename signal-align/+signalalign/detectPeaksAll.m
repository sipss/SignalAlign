function peak_tables = detectPeaksAll(signals, axis_values, anchor_config)
%DETECTPEAKSALL Detect candidate peaks for all input signals.
%
% peak_tables = signalalign.detectPeaksAll(signals, axis_values, anchor_config)
% detects candidate chromatographic peaks in each row of the input signal
% matrix.
%
% This function is a wrapper around signalalign.detect_peak_table. It applies
% the same peak-detection and preprocessing configuration to all signals and
% returns one peak table per signal.
%
% Inputs:
%   signals       - Matrix of input signals, with one signal per row and one
%                   time/index point per column.
%
%   axis_values   - Common signal axis or index vector. It must correspond
%                   to the columns of signals and is passed to each
%                   individual peak table.
%
%   anchor_config - Anchor and peak-detection configuration structure. This
%                   is typically config.anchor from signalalign.defaultConfig.
%
% Output:
%   peak_tables   - Cell array of tables, one per signal. Each table is
%                   returned by signalalign.detect_peak_table and contains
%                   peak indices, axis coordinates, heights, widths and
%                   prominences.
%
% Notes:
%   Peak detection is part of the initial SignalAlign workflow and provides
%   candidate chromatographic landmarks for reference and anchor selection.
%
% See also:
%   signalalign.detect_peak_table,
%   signalalign.prepare_signal_for_peak_detection

nSignals = size(signals,1);

peak_tables = cell(nSignals,1);

for k = 1:nSignals

    y = signals(k,:)';

    peak_tables{k} = ...
        signalalign.detect_peak_table( ...
            y,...
            axis_values(:),...
            anchor_config);

end

end