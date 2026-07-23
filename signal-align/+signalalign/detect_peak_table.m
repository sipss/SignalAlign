function peak_table = detect_peak_table(y, t_index, opts)
%DETECT_PEAK_TABLE Detect candidate chromatographic peaks in one signal.
%
% peak_table = signalalign.detect_peak_table(y, t_index, opts) detects
% candidate peaks in a single chromatographic signal for later use in
% reference and anchor selection.
%
% The input signal is first prepared for peak detection using
% signalalign.prepare_signal_for_peak_detection. Peak detection is performed
% on the prepared signal, but both prepared-signal heights and raw-signal
% heights are stored in the output table.
%
% Inputs:
%   y       - Input signal vector.
%
%   t_index - Signal axis or index vector with the same length as y. This is
%             stored as the peak time/axis coordinate for plotting and
%             reporting.
%
%   opts    - Anchor and peak-detection options. The following fields are
%             used:
%               opts.min_peak_prominence_rel
%               opts.min_peak_distance
%               opts.min_peak_width
%
% Output:
%   peak_table - Table with one row per detected peak. The main columns are:
%                  idx             internal sample index used by the pipeline
%                  loc             same index, kept for compatibility
%                  time            axis coordinate from t_index
%                  height_prepared height in the prepared detection signal
%                  height_raw      height in the original input signal
%                  width           peak width returned by findpeaks
%                  prominence      peak prominence returned by findpeaks
%
% Notes:
%   Peak locations are sorted by increasing internal index. The idx/loc
%   columns are used for alignment operations, whereas the time column is
%   mainly intended for plotting and reporting.
%
% See also:
%   signalalign.detectPeaksAll,
%   signalalign.prepare_signal_for_peak_detection, findpeaks

y = y(:);
t_index = t_index(:);

y_det = signalalign.prepare_signal_for_peak_detection(y, opts);

prom_abs = opts.min_peak_prominence_rel * max(y_det);

if prom_abs <= 0 || ~isfinite(prom_abs)
    prom_abs = eps;
end

[pks, locs, widths, proms] = findpeaks( ...
    y_det, ...
    'MinPeakProminence', prom_abs, ...
    'MinPeakDistance', opts.min_peak_distance, ...
    'MinPeakWidth', opts.min_peak_width);

peak_table = table();

% Internal peak location used by the alignment pipeline.
peak_table.idx = locs(:);

% Duplicate of idx, kept as an explicit location column.
peak_table.loc = locs(:);

% Axis coordinate used for plotting and reporting.
peak_table.time = t_index(locs);

peak_table.height_prepared = pks(:);
peak_table.height_raw = y(locs);
peak_table.width = widths(:);
peak_table.prominence = proms(:);

[~, ord] = sort(peak_table.idx, 'ascend');
peak_table = peak_table(ord, :);

end