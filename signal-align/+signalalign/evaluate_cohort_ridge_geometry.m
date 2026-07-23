function [metrics, ridge_details] = evaluate_cohort_ridge_geometry( ...
    prewarped_signals, ...
    ref_early, ...
    ref_late, ...
    geometry_config)
%EVALUATE_COHORT_RIDGE_GEOMETRY Evaluate affine-prewarp cohort geometry.
%
% [metrics, ridge_details] = ...
%     signalalign.evaluate_cohort_ridge_geometry( ...
%         prewarped_signals, ref_early, ref_late, geometry_config)
%
% measures the geometric coherence of a cohort after applying a candidate
% affine prewarp. The evaluation is based on normalized activity profiles.
%
% The function estimates:
%
%   - the active chromatographic domain
%   - reproducible consensus activity ridges
%   - robust horizontal ridge dispersion across samples
%   - anchor coverage of the active domain
%   - consensus sharpness
%
% Inputs:
%   prewarped_signals - Matrix of candidate-prewarped training signals.
%
%   ref_early         - Early fixed reference-anchor axis position.
%
%   ref_late          - Late fixed reference-anchor axis position.
%
%   geometry_config   - Geometry configuration. Optional fields:
%
%       cohort_geometry_active_mass_limits
%       cohort_geometry_ridge_min_prominence_relative
%       cohort_geometry_ridge_spacing_divisor
%       cohort_geometry_ridge_min_half_width
%
% Outputs:
%   metrics           - Structure containing cohort-level geometry metrics.
%
%   ridge_details     - Table with one row per detected consensus ridge.
%
% Notes:
%   The ridge-dispersion metric is normalized by the active-domain width.
%   Lower values indicate narrower, more vertical cohort activity ridges.
%
% See also:
%   signalalign.build_cohort_activity_matrix,
%   signalalign.evaluate_fixed_pairs_bestpair

activity = signalalign.build_cohort_activity_matrix( ...
    prewarped_signals, geometry_config);

[nSamples, nTime] = size(activity);

active_mass_limits = signalalign.get_option_with_default( ...
    geometry_config, ...
    'cohort_geometry_active_mass_limits', ...
    [0.01 0.99]);

ridge_min_prominence_relative = signalalign.get_option_with_default( ...
    geometry_config, ...
    'cohort_geometry_ridge_min_prominence_relative', ...
    0.05);

ridge_spacing_divisor = signalalign.get_option_with_default( ...
    geometry_config, ...
    'cohort_geometry_ridge_spacing_divisor', ...
    30);

ridge_min_half_width = signalalign.get_option_with_default( ...
    geometry_config, ...
    'cohort_geometry_ridge_min_half_width', ...
    8);

if numel(active_mass_limits) ~= 2 || ...
        active_mass_limits(1) < 0 || ...
        active_mass_limits(2) > 1 || ...
        active_mass_limits(1) >= active_mass_limits(2)
    error(['cohort_geometry_active_mass_limits must contain two ', ...
        'increasing values between 0 and 1.']);
end

consensus_smooth_window = nearest_odd(max(3, round(0.003 * nTime)));

consensus = median(activity, 1, 'omitnan');
consensus = movmean(consensus, consensus_smooth_window, 'omitnan');
consensus(~isfinite(consensus)) = 0;

total = sum(consensus);

metrics = empty_metrics();
ridge_details = table();

if total <= 0
    return
end

probability = consensus / total;
cdf = cumsum(probability);

active_left = find(cdf >= active_mass_limits(1), 1, 'first');
active_right = find(cdf >= active_mass_limits(2), 1, 'first');

if isempty(active_left)
    active_left = 1;
end

if isempty(active_right)
    active_right = nTime;
end

active_width = max(active_right - active_left, 1);

prominence = ridge_min_prominence_relative * ...
    (max(consensus) - min(consensus));

min_distance = max(10, round(active_width / ridge_spacing_divisor));

if prominence <= 0
    peak_locs = round((active_left + active_right) / 2);
else
    [~, peak_locs] = findpeaks( ...
        consensus, ...
        'MinPeakProminence', prominence, ...
        'MinPeakDistance', min_distance);
end

peak_locs = peak_locs( ...
    peak_locs >= active_left & peak_locs <= active_right);

if isempty(peak_locs)
    [~, peak_locs] = max(consensus);
end

peak_locs = sort(peak_locs(:));
nRidges = numel(peak_locs);

ridge_center = nan(nRidges, 1);
ridge_mad = nan(nRidges, 1);
median_local_mass = nan(nRidges, 1);
effective_samples = nan(nRidges, 1);

for j = 1:nRidges

    if nRidges == 1

        half_width = max( ...
            ridge_min_half_width, ...
            round(active_width / 20));

    else

        left_sep = Inf;
        right_sep = Inf;

        if j > 1
            left_sep = peak_locs(j) - peak_locs(j - 1);
        end

        if j < nRidges
            right_sep = peak_locs(j + 1) - peak_locs(j);
        end

        local_sep = min(left_sep, right_sep);

        if ~isfinite(local_sep)
            local_sep = max(left_sep, right_sep);
        end

        half_width = max( ...
            ridge_min_half_width, ...
            round(local_sep / 3));

    end

    lo = max(active_left, peak_locs(j) - half_width);
    hi = min(active_right, peak_locs(j) + half_width);
    idx = lo:hi;

    positions = nan(nSamples, 1);
    weights = zeros(nSamples, 1);

    for i = 1:nSamples

        local_activity = activity(i, idx);
        local_mass = sum(local_activity);

        if local_mass > 0
            positions(i) = sum(idx .* local_activity) / local_mass;
            weights(i) = local_mass;
        end

    end

    valid = isfinite(positions) & weights > 0;

    if nnz(valid) < 3
        continue
    end

    center = weighted_median(positions(valid), weights(valid));
    mad_value = weighted_median( ...
        abs(positions(valid) - center), ...
        weights(valid));

    ridge_center(j) = center;
    ridge_mad(j) = mad_value;
    median_local_mass(j) = median(weights(valid));
    effective_samples(j) = ...
        (sum(weights(valid)) ^ 2) / sum(weights(valid) .^ 2);

end

valid_ridges = ...
    isfinite(ridge_mad) & ...
    median_local_mass > 0 & ...
    effective_samples > 0;

if any(valid_ridges)

    ridge_support = ...
        median_local_mass(valid_ridges) .* ...
        effective_samples(valid_ridges);

    ridge_dispersion = weighted_median( ...
        ridge_mad(valid_ridges), ...
        ridge_support);

    ridge_dispersion = ridge_dispersion / active_width;

    ridge_dispersion_p90 = weighted_quantile( ...
        ridge_mad(valid_ridges), ...
        ridge_support, ...
        0.90) / active_width;

    ridge_dispersion_max = ...
        max(ridge_mad(valid_ridges)) / active_width;

else

    ridge_dispersion = Inf;
    ridge_dispersion_p90 = Inf;
    ridge_dispersion_max = Inf;

end

left_uncontrolled = max( ...
    0, ...
    (ref_early - active_left) / active_width);

right_uncontrolled = max( ...
    0, ...
    (active_right - ref_late) / active_width);

anchor_span_active = ...
    max( ...
        0, ...
        min(ref_late, active_right) - ...
        max(ref_early, active_left)) ...
    / active_width;

metrics.active_left = active_left;
metrics.active_right = active_right;
metrics.active_width = active_width;
metrics.left_uncontrolled_active = left_uncontrolled;
metrics.right_uncontrolled_active = right_uncontrolled;
metrics.max_uncontrolled_active = max( ...
    left_uncontrolled, ...
    right_uncontrolled);
metrics.anchor_span_active = anchor_span_active;
metrics.ridge_dispersion = ridge_dispersion;
metrics.ridge_dispersion_p90 = ridge_dispersion_p90;
metrics.ridge_dispersion_max = ridge_dispersion_max;
metrics.consensus_sharpness = sum(probability .^ 2);
metrics.n_consensus_ridges = nnz(valid_ridges);

ridge_details = table( ...
    peak_locs, ...
    ridge_center, ...
    ridge_mad, ...
    median_local_mass, ...
    effective_samples, ...
    'VariableNames', { ...
    'consensus_peak', ...
    'ridge_center', ...
    'position_mad', ...
    'median_local_mass', ...
    'effective_samples'});

end


function metrics = empty_metrics()

metrics = struct();
metrics.active_left = NaN;
metrics.active_right = NaN;
metrics.active_width = NaN;
metrics.left_uncontrolled_active = Inf;
metrics.right_uncontrolled_active = Inf;
metrics.max_uncontrolled_active = Inf;
metrics.anchor_span_active = 0;
metrics.ridge_dispersion = Inf;
metrics.ridge_dispersion_p90 = Inf;
metrics.ridge_dispersion_max = Inf;
metrics.consensus_sharpness = 0;
metrics.n_consensus_ridges = 0;

end


function value = weighted_median(x, w)

value = weighted_quantile(x, w, 0.5);

end


function value = weighted_quantile(x, w, q)

x = x(:);
w = w(:);

valid = ...
    isfinite(x) & ...
    isfinite(w) & ...
    w > 0;

x = x(valid);
w = w(valid);

if isempty(x)
    value = NaN;
    return
end

[x, order] = sort(x);
w = w(order);

cumulative_weight = cumsum(w) / sum(w);
idx = find(cumulative_weight >= q, 1, 'first');

value = x(idx);

end


function n = nearest_odd(n)

n = max(1, round(n));

if mod(n, 2) == 0
    n = n + 1;
end

end
