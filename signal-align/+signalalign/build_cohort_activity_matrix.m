function activity = build_cohort_activity_matrix(signals, geometry_config)
%BUILD_COHORT_ACTIVITY_MATRIX Build normalized activity profiles.
%
% activity = signalalign.build_cohort_activity_matrix( ...
%     signals, geometry_config)
%
% converts a matrix of chromatograms into non-saturated activity profiles
% used to evaluate cohort-level geometric coherence after affine
% prewarping. Each row is processed independently using:
%
%   1. local moving-median baseline estimation
%   2. absolute baseline residual
%   3. short moving-average smoothing
%   4. robust scale normalization
%   5. log1p compression
%   6. unit-mass row normalization
%
% The method emphasizes the location of reproducible chromatographic
% structures while reducing domination by the largest peaks.
%
% Inputs:
%   signals         - Signal matrix, one chromatogram per row.
%
%   geometry_config - Geometry configuration. Optional fields:
%
%       cohort_geometry_activity_baseline_fraction
%       cohort_geometry_activity_smooth_fraction
%       cohort_geometry_activity_scale_percentile
%
% Output:
%   activity        - Activity matrix with the same size as signals.
%
% See also:
%   signalalign.evaluate_cohort_ridge_geometry,
%   signalalign.evaluate_fixed_pairs_bestpair

X = double(signals);
[nSamples, nTime] = size(X);

baseline_fraction = signalalign.get_option_with_default( ...
    geometry_config, ...
    'cohort_geometry_activity_baseline_fraction', ...
    0.03);

smooth_fraction = signalalign.get_option_with_default( ...
    geometry_config, ...
    'cohort_geometry_activity_smooth_fraction', ...
    0.003);

scale_percentile = signalalign.get_option_with_default( ...
    geometry_config, ...
    'cohort_geometry_activity_scale_percentile', ...
    90);

baseline_window = nearest_odd(max(31, round(baseline_fraction * nTime)));
smooth_window = nearest_odd(max(3, round(smooth_fraction * nTime)));

baseline_window = min(baseline_window, largest_odd_not_above(nTime));
smooth_window = min(smooth_window, largest_odd_not_above(nTime));

baseline = movmedian(X, baseline_window, 2, 'omitnan');
residual = abs(X - baseline);
residual = movmean(residual, smooth_window, 2, 'omitnan');

activity = zeros(size(residual));

for i = 1:nSamples

    r = residual(i, :);
    valid = isfinite(r);

    if ~any(valid)
        continue
    end

    scale = prctile(r(valid), scale_percentile);

    if ~isfinite(scale) || scale <= eps
        scale = max(r(valid));
    end

    if ~isfinite(scale) || scale <= eps
        continue
    end

    a = log1p(max(r, 0) / scale);
    a(~valid) = 0;

    total_activity = sum(a);

    if total_activity > 0
        a = a / total_activity;
    end

    activity(i, :) = a;

end

end


function n = nearest_odd(n)

n = max(1, round(n));

if mod(n, 2) == 0
    n = n + 1;
end

end


function n = largest_odd_not_above(n)

n = max(1, floor(n));

if mod(n, 2) == 0
    n = n - 1;
end

n = max(1, n);

end
