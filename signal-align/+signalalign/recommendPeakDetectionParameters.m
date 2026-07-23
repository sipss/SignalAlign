function rec = recommendPeakDetectionParameters(X, config, sample_idx)
%RECOMMENDPEAKDETECTIONPARAMETERS Recommend peak-detection parameters.
%
% rec = signalalign.recommendPeakDetectionParameters(X, config)
% rec = signalalign.recommendPeakDetectionParameters(X, config, sample_idx)
%
% analyzes a representative subset of signals and recommends conservative
% peak-detection and preprocessing parameters for SignalAlign.
%
% The function estimates peak widths, peak distances, peak prominences and
% a simple noise-to-signal ratio from diagnostic samples. These quantities
% are then used to recommend values for:
%   - baseline-correction window
%   - smoothing window
%   - minimum peak width
%   - minimum peak distance
%
% This is a diagnostic, non-invasive function. It returns a recommendation
% structure containing diagnostics, warnings and a copy of config.anchor
% with selected recommended fields updated.
%
% Inputs:
%   X          - nSamples-by-nTime signal matrix.
%
%   config     - SignalAlign configuration structure. The function uses
%                config.anchor and config.anchor.preprocessing as the
%                current/default parameter values.
%
%   sample_idx - Optional vector of sample indices used for diagnostics. If
%                omitted or empty, up to 20 samples spread across X are used.
%
% Output:
%   rec        - Recommendation structure containing:
%                  sample_idx
%                  diagnostics
%                  block_diagnostics
%                  summary
%                  recommended_anchor
%                  warnings
%
% Notes:
%   The recommendations are intended as a practical starting point for peak
%   detection. They should still be checked visually, especially when peak
%   widths vary strongly over retention time or when the noise-to-signal
%   ratio is high.
%
%   The function uses signalalign.prepare_signal_for_peak_detection to
%   estimate noise and signal scale, and signalalign.detect_peak_table to
%   obtain peak diagnostics under the current anchor configuration.
%
% See also:
%   signalalign.prepare_signal_for_peak_detection,
%   signalalign.detect_peak_table,
%   signalalign.defaultConfig,
%   signalalign.detectPeaksAll

if nargin < 3 || isempty(sample_idx)

    nSamples = size(X,1);
    nDiag = min(20, nSamples);

    sample_idx = unique(round(linspace(1, nSamples, nDiag)));

end

anchor_opts = config.anchor;

nSamplesDiag = numel(sample_idx);
nTime = size(X,2);

nBlocks = 3;
edges = round(linspace(1, nTime + 1, nBlocks + 1));

rows = cell(nSamplesDiag,1);
block_rows = {};

for ii = 1:nSamplesDiag

    k = sample_idx(ii);

    y = X(k,:)';
    y = y(:);

    y_det = signalalign.prepare_signal_for_peak_detection( ...
        y, ...
        anchor_opts);

    %% Estimate noise and signal scale

    dy = diff(y_det);

    noise_sigma = median(abs(dy - median(dy,'omitnan')), 'omitnan') / 0.6745;

    signal_scale = prctile(y_det,95) - prctile(y_det,5);

    if ~isfinite(signal_scale) || signal_scale <= 0
        signal_scale = max(abs(y_det));
    end

    if ~isfinite(signal_scale) || signal_scale <= 0
        signal_scale = NaN;
    end

    noise_to_signal = noise_sigma / signal_scale;

    %% Detect peaks using current anchor options

    try

        T = signalalign.detect_peak_table( ...
            y, ...
            (1:numel(y))', ...
            anchor_opts);

    catch

        T = table();

    end

    n_peaks = height(T);

    if n_peaks > 0

        prom_cut = prctile(T.prominence, 75);

        Tstrong = T(T.prominence >= prom_cut, :);

        if height(Tstrong) < min(5, height(T))
            Tstrong = sortrows(T, 'prominence', 'descend');
            Tstrong = Tstrong(1:min(5,height(Tstrong)), :);
        end

        med_width = median(Tstrong.width, 'omitnan');
        med_prom  = median(Tstrong.prominence, 'omitnan');
        max_prom  = max(T.prominence, [], 'omitnan');
        med_dist  = median(diff(sort(Tstrong.idx)), 'omitnan');

    else

        med_width = NaN;
        med_prom  = NaN;
        max_prom  = NaN;
        med_dist  = NaN;

    end

    rows{ii} = table( ...
        k, ...
        n_peaks, ...
        med_width, ...
        med_dist, ...
        med_prom, ...
        max_prom, ...
        noise_sigma, ...
        signal_scale, ...
        noise_to_signal, ...
        'VariableNames', { ...
        'sample_idx', ...
        'n_peaks', ...
        'median_strong_peak_width', ...
        'median_strong_peak_distance', ...
        'median_strong_peak_prominence', ...
        'max_peak_prominence', ...
        'noise_sigma', ...
        'signal_scale', ...
        'noise_to_signal'});

    %% Compute block-wise peak diagnostics

    for ib = 1:nBlocks

        lo = edges(ib);
        hi = edges(ib+1) - 1;

        if n_peaks > 0

            Tb = T(T.idx >= lo & T.idx <= hi, :);

            if height(Tb) > 0

                prom_cut_b = prctile(Tb.prominence, 75);
                Tbstrong = Tb(Tb.prominence >= prom_cut_b, :);

                if height(Tbstrong) < min(3, height(Tb))
                    Tbstrong = sortrows(Tb, 'prominence', 'descend');
                    Tbstrong = Tbstrong(1:min(3,height(Tbstrong)), :);
                end

                block_width = median(Tbstrong.width, 'omitnan');
                block_prom  = median(Tbstrong.prominence, 'omitnan');
                block_npeaks = height(Tb);

            else

                block_width = NaN;
                block_prom = NaN;
                block_npeaks = 0;

            end

        else

            block_width = NaN;
            block_prom = NaN;
            block_npeaks = 0;

        end

        block_rows{end+1,1} = table( ...
            k, ...
            ib, ...
            lo, ...
            hi, ...
            block_npeaks, ...
            block_width, ...
            block_prom, ...
            'VariableNames', { ...
            'sample_idx', ...
            'block_idx', ...
            'block_start', ...
            'block_end', ...
            'n_peaks_block', ...
            'median_strong_peak_width_block', ...
            'median_strong_peak_prominence_block'});

    end

end

diag = vertcat(rows{:});
block_diag = vertcat(block_rows{:});

%% Build robust global summaries

w = diag.median_strong_peak_width;
w = w(isfinite(w) & w > 0);

d = diag.median_strong_peak_distance;
d = d(isfinite(d) & d > 0);

nts = diag.noise_to_signal;
nts = nts(isfinite(nts) & nts > 0);

wb = block_diag.median_strong_peak_width_block;
wb = wb(isfinite(wb) & wb > 0);

if isempty(w)
    typical_width = 10;
else
    typical_width = median(w, 'omitnan');
end

if isempty(wb)
    min_local_width = typical_width;
    max_local_width = typical_width;
else
    min_local_width = prctile(wb, 25);
    max_local_width = prctile(wb, 75);
end

if isempty(d)
    typical_distance = 2 * typical_width;
else
    typical_distance = median(d, 'omitnan');
end

if isempty(nts)
    typical_noise_to_signal = NaN;
else
    typical_noise_to_signal = median(nts, 'omitnan');
end

%% Read current/default values

current_smooth_window = 7;
current_baseline_window = 301;
current_min_peak_width = 2;
current_min_peak_distance = 10;

if isfield(config.anchor, 'preprocessing')

    if isfield(config.anchor.preprocessing, 'smooth_window')
        current_smooth_window = config.anchor.preprocessing.smooth_window;
    end

    if isfield(config.anchor.preprocessing, 'baseline_window')
        current_baseline_window = config.anchor.preprocessing.baseline_window;
    end

end

if isfield(config.anchor, 'min_peak_width')
    current_min_peak_width = config.anchor.min_peak_width;
end

if isfield(config.anchor, 'min_peak_distance')
    current_min_peak_distance = config.anchor.min_peak_distance;
end

%% Recommend preprocessing and peak-detection parameters

smooth_factor = 0.20;

if isfinite(typical_noise_to_signal)

    if typical_noise_to_signal > 0.10
        smooth_factor = 0.40;
    elseif typical_noise_to_signal > 0.05
        smooth_factor = 0.30;
    elseif typical_noise_to_signal > 0.02
        smooth_factor = 0.25;
    end

end

smooth_window = round(smooth_factor * min_local_width);

smooth_window = max(smooth_window, current_smooth_window);

if isfinite(typical_noise_to_signal)

    if typical_noise_to_signal > 0.10
        smooth_window = max(smooth_window, 15);
    elseif typical_noise_to_signal > 0.05
        smooth_window = max(smooth_window, 11);
    elseif typical_noise_to_signal > 0.02
        smooth_window = max(smooth_window, 9);
    end

end

if isfinite(typical_noise_to_signal) && typical_noise_to_signal > 0.05

    max_smooth_allowed = max( ...
        current_smooth_window, ...
        round(1.25 * typical_width));

else

    max_smooth_allowed = max( ...
        current_smooth_window, ...
        round(0.80 * typical_width));

end

smooth_window = min(smooth_window, max_smooth_allowed);
smooth_window = make_odd_local(smooth_window);

baseline_window = round(8 * max_local_width);
baseline_window = max(baseline_window, current_baseline_window);
baseline_window = max(baseline_window, 101);
baseline_window = make_odd_local(baseline_window);

min_peak_width = max(1, round(0.20 * min_local_width));
min_peak_width = max(min_peak_width, current_min_peak_width);

min_peak_distance = max(3, round(0.50 * min_local_width));

if isfinite(typical_distance)
    min_peak_distance = min(min_peak_distance, round(0.50 * typical_distance));
end

min_peak_distance = max(min_peak_distance, current_min_peak_distance);
min_peak_distance = max(min_peak_distance, 3);

%% Generate warnings

warnings = strings(0,1);

if median(diag.n_peaks, 'omitnan') < ...
        (anchor_opts.n_early_peaks + anchor_opts.n_late_peaks)

    warnings(end+1,1) = ...
        "Few peaks detected relative to requested anchor candidates.";

end

if isfinite(typical_noise_to_signal) && typical_noise_to_signal > 0.10

    warnings(end+1,1) = ...
        "High noise-to-signal ratio; consider stronger smoothing or reviewing data quality.";

elseif isfinite(typical_noise_to_signal) && typical_noise_to_signal > 0.05

    warnings(end+1,1) = ...
        "Moderate-to-high noise-to-signal ratio; stronger smoothing is recommended.";

end

if baseline_window > 0.50 * size(X,2)

    warnings(end+1,1) = ...
        "Recommended baseline window is very large relative to signal length.";

end

if min_local_width < 0.5 * max_local_width

    warnings(end+1,1) = ...
        "Peak width appears to vary strongly across retention time; recommendations are conservative.";

end

%% Build output structure

rec = struct();

rec.sample_idx = sample_idx(:);

rec.diagnostics = diag;
rec.block_diagnostics = block_diag;

rec.summary = table( ...
    typical_width, ...
    min_local_width, ...
    max_local_width, ...
    typical_distance, ...
    typical_noise_to_signal, ...
    baseline_window, ...
    smooth_window, ...
    min_peak_width, ...
    min_peak_distance, ...
    'VariableNames', { ...
    'typical_strong_peak_width', ...
    'min_local_strong_peak_width', ...
    'max_local_strong_peak_width', ...
    'typical_strong_peak_distance', ...
    'typical_noise_to_signal', ...
    'recommended_baseline_window', ...
    'recommended_smooth_window', ...
    'recommended_min_peak_width', ...
    'recommended_min_peak_distance'});

rec.recommended_anchor = config.anchor;

rec.recommended_anchor.preprocessing.baseline_window = baseline_window;
rec.recommended_anchor.preprocessing.smooth_window = smooth_window;

rec.recommended_anchor.min_peak_width = min_peak_width;
rec.recommended_anchor.min_peak_distance = min_peak_distance;

rec.warnings = warnings;

end


function x = make_odd_local(x)
%MAKE_ODD_LOCAL Round a value and force it to be a positive odd integer.

x = max(1, round(x));

if mod(x,2) == 0
    x = x + 1;
end

end