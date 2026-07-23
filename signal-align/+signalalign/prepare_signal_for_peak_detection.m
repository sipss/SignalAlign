function y_det = prepare_signal_for_peak_detection(y, opts)
%PREPARE_SIGNAL_FOR_PEAK_DETECTION Prepare one signal for peak detection.
%
% y_det = signalalign.prepare_signal_for_peak_detection(y, opts) applies the
% preprocessing steps used before chromatographic peak detection in the
% SignalAlign anchor-selection workflow.
%
% This preprocessing is used only to make peak detection more robust. It is
% not intended to replace the raw chromatogram for alignment, metric
% calculation or final reporting. The raw signal can still be used
% elsewhere, for example to store raw peak heights or to compute alignment
% diagnostics.
%
% Depending on the configuration, the function can apply:
%
%   1. finite-value cleanup
%   2. baseline correction
%   3. robust offset correction and rectification
%   4. smoothing
%   5. final non-negative cleanup
%
% Inputs:
%   y    - Input signal vector.
%
%   opts - Peak-detection or anchor configuration structure. The function
%          accepts either a structure containing opts.preprocessing or a
%          preprocessing structure directly.
%
% Common preprocessing fields:
%   enable                     Enable or disable all preprocessing.
%   baseline_correction_enable Enable baseline correction.
%   baseline_method            Baseline correction method. Currently:
%                              "movmedian".
%   baseline_window            Moving baseline window.
%   rectify_enable             Enable robust offset correction and
%                              non-negative rectification.
%   lower_percentile           Percentile used for offset correction.
%   smoothing_enable           Enable smoothing.
%   smoothing_method           Smoothing method. Currently: "movmean" or
%                              "sgolay".
%   smooth_window              Smoothing window.
%   sgolay_order               Polynomial order for Savitzky-Golay
%                              smoothing.
%
% Output:
%   y_det - Prepared non-negative signal used for peak detection.
%
% See also:
%   signalalign.detect_peak_table, signalalign.detectPeaksAll,


y = y(:);
y0 = y;

%% Option handling

if isfield(opts, 'preprocessing')
    prep = opts.preprocessing;
else
    prep = opts;
end

preprocessing_enable = true;

baseline_enable = true;
baseline_method = "movmedian";
baseline_window = 301;

rectify_enable = true;
lower_percentile = 5;

smoothing_enable = true;
smoothing_method = "movmean";
smooth_window = 7;
sgolay_order = 2;

if isfield(prep, 'enable')
    preprocessing_enable = prep.enable;
end

if ~preprocessing_enable
    y_det = y0;
    return
end

if isfield(prep, 'baseline_correction_enable')
    baseline_enable = prep.baseline_correction_enable;
end

if isfield(prep, 'baseline_method')
    baseline_method = string(prep.baseline_method);
end

if isfield(prep, 'baseline_window')
    baseline_window = prep.baseline_window;
elseif isfield(opts, 'baseline_window')
    baseline_window = opts.baseline_window;
end

if isfield(prep, 'rectify_enable')
    rectify_enable = prep.rectify_enable;
end

if isfield(prep, 'lower_percentile')
    lower_percentile = prep.lower_percentile;
end

if isfield(prep, 'smoothing_enable')
    smoothing_enable = prep.smoothing_enable;
end

if isfield(prep, 'smoothing_method')
    smoothing_method = string(prep.smoothing_method);
end

if isfield(prep, 'smooth_window')
    smooth_window = prep.smooth_window;
elseif isfield(opts, 'smooth_window')
    smooth_window = opts.smooth_window;
end

if isfield(prep, 'sgolay_order')
    sgolay_order = prep.sgolay_order;
end

%% Initial finite-value cleanup

y0 = fillmissing(y0, 'linear', 'EndValues', 'nearest');
y0(~isfinite(y0)) = 0;

%% Baseline correction

if baseline_enable && baseline_window > 1

    bw = baseline_window;

    if mod(bw, 2) == 0
        bw = bw + 1;
    end

    switch baseline_method

        case "movmedian"

            baseline = movmedian(y0, bw, 'omitnan');
            baseline = fillmissing(baseline, 'linear', 'EndValues', 'nearest');
            baseline(~isfinite(baseline)) = 0;

            y0 = y0 - baseline;

        otherwise

            error('Unknown peak-detection baseline method: %s', baseline_method);

    end

end

%% Robust offset correction and rectification

if rectify_enable

    p = prctile(y0, lower_percentile);

    if ~isfinite(p)
        p = 0;
    end

    y0 = y0 - p;
    y0(y0 < 0) = 0;

end

%% Smoothing

if smoothing_enable && smooth_window > 1

    sw = smooth_window;

    if mod(sw, 2) == 0
        sw = sw + 1;
    end

    switch smoothing_method

        case "movmean"

            y0 = movmean(y0, sw, 'omitnan');

        case "sgolay"

            sgolay_order = round(sgolay_order);

            if sgolay_order < 0
                error('sgolay_order must be non-negative.');
            end

            if sgolay_order >= sw
                sgolay_order = sw - 1;
            end

            y0 = fillmissing(y0, 'linear', 'EndValues', 'nearest');
            y0(~isfinite(y0)) = 0;

            y0 = sgolayfilt(y0, sgolay_order, sw);

            % Remove possible edge artefacts introduced by smoothing.
            y0 = fillmissing(y0, 'linear', 'EndValues', 'nearest');
            y0(~isfinite(y0)) = 0;
            y0(y0 < 0) = 0;

        otherwise

            error('Unknown smoothing method: %s', smoothing_method);

    end

end

%% Final cleanup

y0 = fillmissing(y0, 'linear', 'EndValues', 'nearest');
y0(~isfinite(y0)) = 0;
y0(y0 < 0) = 0;

y_det = y0;

end