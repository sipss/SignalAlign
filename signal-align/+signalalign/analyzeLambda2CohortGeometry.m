function diagnostics = analyzeLambda2CohortGeometry(sweep, requested_lambdas)
%ANALYZELAMBDA2COHORTGEOMETRY Quantify cohort geometry across λ2.
%
% diagnostics = signalalign.analyzeLambda2CohortGeometry(sweep)
% diagnostics = signalalign.analyzeLambda2CohortGeometry(sweep, requested_lambdas)
% evaluates the aligned cohort produced by each requested NPTW
% regularization value. Ridge locations are defined once from the affine
% prewarp activity matrix and are then reused for every λ2, allowing
% paired sample- and ridge-level comparisons.
%
% The analysis separates persistent sample outliers from lambda-sensitive
% outliers and summarizes ridge offsets, regional offsets, convergence and
% final-gate rejection. It is the geometric evidence consumed by
% selectLambda2FromCohortGeometry; it uses paired cohort-level comparisons on complete aligned chromatograms.
%
% Inputs:
%   sweep              - Structure returned by runLambda2CohortSweep. It
%                        must contain lambda_values, models, prewarp_model,
%                        config and reference_idx.
%   requested_lambdas  - Optional positive λ2 values to analyze.
%                        Default: all values in sweep.lambda_values.
%
% Output:
%   diagnostics        - Structure containing fixed-ridge definitions,
%                        long-form sample/ridge tables, outlier masks and
%                        cohort summaries for the analyzed λ2 values.
%
% See also: signalalign.runLambda2CohortSweep,
%   signalalign.selectLambda2FromCohortGeometry,
%   signalalign.evaluate_cohort_ridge_geometry

if nargin < 2 || isempty(requested_lambdas)
    requested_lambdas = sweep.lambda_values;
end
required_fields = {'lambda_values','models','prewarp_model','config','reference_idx'};
for i=1:numel(required_fields)
    if ~isfield(sweep,required_fields{i})
        error('sweep.%s is required.',required_fields{i});
    end
end
use_final_signals = true;
lambda_values = sweep.lambda_values(:);
[selected_indices, selected_lambdas] = match_requested_lambdas( ...
    lambda_values, requested_lambdas);
prewarped = sweep.prewarp_model.prewarped_signals;
ref_idx = sweep.reference_idx;
[n_samples,~] = size(prewarped);
non_reference_idx = setdiff((1:n_samples)',ref_idx,'stable');
n_non_reference = numel(non_reference_idx);
n_lambda = numel(selected_indices);
%% Fixed ridge definition from affine prewarp

geometry_config = sweep.config.geometry;
prewarp_activity = signalalign.build_cohort_activity_matrix( ...
    prewarped, geometry_config);

ridge_definition = define_fixed_ridges_from_activity( ...
    prewarp_activity, geometry_config);

ridge_windows = ridge_definition.windows;
n_ridges = height(ridge_windows);

fprintf('Fixed ridges detected from prewarp: %d\n', n_ridges);

%% Evaluate prewarp and every selected λ at sample x ridge level

prewarp_metrics = evaluate_sample_ridge_metrics( ...
    prewarp_activity, ridge_definition, ref_idx);

lambda_results = cell(n_lambda, 1);

ridge_long_tables = cell(n_lambda, 1);
sample_lambda_tables = cell(n_lambda, 1);

for j = 1:n_lambda
    model = sweep.models{selected_indices(j)};
    lambda2 = selected_lambdas(j);

    if use_final_signals
        aligned = model.aligned_signals;
        result_type = "final";
    else
        aligned = model.candidate_aligned_signals;
        result_type = "candidate";
    end

    activity = signalalign.build_cohort_activity_matrix( ...
        aligned, geometry_config);

    metrics = evaluate_sample_ridge_metrics( ...
        activity, ridge_definition, ref_idx);

    sample_table = build_sample_lambda_table( ...
        metrics, model.details, non_reference_idx, lambda2, result_type);

    ridge_table = build_ridge_long_table( ...
        metrics, non_reference_idx, lambda2, result_type);

    lambda_results{j} = struct( ...
        'lambda2', lambda2, ...
        'result_type', result_type, ...
        'activity', activity, ...
        'metrics', metrics, ...
        'sample_table', sample_table);

    sample_lambda_tables{j} = sample_table;
    ridge_long_tables{j} = ridge_table;
end

sample_lambda_table = vertcat(sample_lambda_tables{:});
sample_ridge_lambda_table = vertcat(ridge_long_tables{:});


%% Persistent versus lambda-sensitive outliers

% outlier_flag is calculated independently within each λ using robust
% outer fences. The exclusion set is then the INTERSECTION across lambdas.
outlier_matrix = false(n_non_reference, n_lambda);
p90_matrix = nan(n_non_reference, n_lambda);
max_matrix = nan(n_non_reference, n_lambda);
regional_max_matrix = nan(n_non_reference, n_lambda);
converged_matrix = false(n_non_reference, n_lambda);
rejected_matrix = false(n_non_reference, n_lambda);

for j = 1:n_lambda
    T = lambda_results{j}.sample_table;
    [tf, loc] = ismember(non_reference_idx, T.sample_idx);
    if ~all(tf)
        error('Sample indexing mismatch for λ %.6g.', selected_lambdas(j));
    end

    outlier_matrix(:, j) = T.outlier_flag(loc);
    p90_matrix(:, j) = T.ridge_offset_p90(loc);
    max_matrix(:, j) = T.ridge_offset_max(loc);
    regional_max_matrix(:, j) = T.region_offset_max(loc);
    converged_matrix(:, j) = T.converged(loc);
    rejected_matrix(:, j) = T.nptw_rejected(loc);
end

n_flagged_lambdas = sum(outlier_matrix, 2);
outlier_fraction = n_flagged_lambdas / n_lambda;

persistent_outlier = all(outlier_matrix, 2);
lambda_sensitive = any(outlier_matrix, 2) & ~persistent_outlier;
stable_evaluable = ~any(outlier_matrix, 2);
common_evaluable = ~persistent_outlier;

% Prewarp outliers are reported independently. They do not change the
% strict persistent definition, but help identify likely upstream cases.
prewarp_sample_table = build_prewarp_sample_table( ...
    prewarp_metrics, non_reference_idx);
prewarp_outlier = prewarp_sample_table.outlier_flag;
upstream_suspect = persistent_outlier & prewarp_outlier;

class_label = repmat("stable_evaluable", n_non_reference, 1);
class_label(lambda_sensitive) = "lambda_sensitive";
class_label(persistent_outlier) = "persistent_outlier";

classification_table = table( ...
    non_reference_idx, class_label, ...
    stable_evaluable, lambda_sensitive, persistent_outlier, ...
    common_evaluable, prewarp_outlier, upstream_suspect, ...
    n_flagged_lambdas, outlier_fraction, ...
    min(p90_matrix, [], 2, 'omitnan'), ...
    median(p90_matrix, 2, 'omitnan'), ...
    max(p90_matrix, [], 2, 'omitnan'), ...
    sum(~converged_matrix, 2), sum(rejected_matrix, 2), ...
    'VariableNames', { ...
    'sample_idx', 'class_label', ...
    'stable_evaluable', 'lambda_sensitive', 'persistent_outlier', ...
    'common_evaluable', 'prewarp_outlier', 'upstream_suspect', ...
    'n_flagged_lambdas', 'outlier_fraction', ...
    'best_ridge_offset_p90', 'median_ridge_offset_p90', ...
    'worst_ridge_offset_p90', 'n_nonconverged_lambdas', ...
    'n_rejected_lambdas'});


%% Common-sample λ summaries

summary_all = build_lambda_summary( ...
    lambda_results, non_reference_idx, true(n_non_reference, 1), ...
    "all_samples");

summary_common = build_lambda_summary( ...
    lambda_results, non_reference_idx, common_evaluable, ...
    "common_evaluable");



diagnostics = struct();
diagnostics.selected_lambdas = selected_lambdas;
diagnostics.reference_idx = ref_idx;
diagnostics.ridge_definition = ridge_definition;
diagnostics.prewarp_metrics = prewarp_metrics;
diagnostics.lambda_results = lambda_results;
diagnostics.sample_ridge_lambda_table = sample_ridge_lambda_table;
diagnostics.sample_lambda_table = sample_lambda_table;
diagnostics.classification_table = classification_table;
diagnostics.outlier_matrix = outlier_matrix;
diagnostics.p90_matrix = p90_matrix;
diagnostics.max_matrix = max_matrix;
diagnostics.regional_max_matrix = regional_max_matrix;
diagnostics.converged_matrix = converged_matrix;
diagnostics.rejected_matrix = rejected_matrix;
diagnostics.summary_all = summary_all;
diagnostics.summary_common = summary_common;
end

function [indices, matched] = match_requested_lambdas(values, requested)

indices = [];
matched = [];
for i = 1:numel(requested)
    target = requested(i);
    [distance, idx] = min(abs(log10(values) - log10(target)));
    if isfinite(distance) && distance <= 1e-10
        indices(end + 1, 1) = idx; %#ok<AGROW>
        matched(end + 1, 1) = values(idx); %#ok<AGROW>
    else
        warning('Requested λ2 %.6g was not found.', target);
    end
end

[indices, unique_pos] = unique(indices, 'stable');
matched = matched(unique_pos);

end

function definition = define_fixed_ridges_from_activity(activity, geometry_config)

[~, n_time] = size(activity);

active_mass_limits = signalalign.get_option_with_default( ...
    geometry_config, 'cohort_geometry_active_mass_limits', [0.01 0.99]);
ridge_min_prominence_relative = signalalign.get_option_with_default( ...
    geometry_config, 'cohort_geometry_ridge_min_prominence_relative', 0.05);
ridge_spacing_divisor = signalalign.get_option_with_default( ...
    geometry_config, 'cohort_geometry_ridge_spacing_divisor', 30);
ridge_min_half_width = signalalign.get_option_with_default( ...
    geometry_config, 'cohort_geometry_ridge_min_half_width', 8);

consensus_window = nearest_odd(max(3, round(0.003 * n_time)));
consensus = median(activity, 1, 'omitnan');
consensus = movmean(consensus, consensus_window, 'omitnan');
consensus(~isfinite(consensus)) = 0;

total = sum(consensus);
if total <= 0
    error('The prewarp activity consensus contains no positive mass.');
end

probability = consensus / total;
cdf_values = cumsum(probability);
active_left = find(cdf_values >= active_mass_limits(1), 1, 'first');
active_right = find(cdf_values >= active_mass_limits(2), 1, 'first');
active_left = max(1, active_left);
active_right = min(n_time, active_right);
active_width = max(active_right - active_left, 1);

prominence = ridge_min_prominence_relative * ...
    (max(consensus) - min(consensus));
min_distance = max(10, round(active_width / ridge_spacing_divisor));

if prominence <= 0
    peak_locs = round((active_left + active_right) / 2);
else
    [~, peak_locs] = findpeaks(consensus, ...
        'MinPeakProminence', prominence, ...
        'MinPeakDistance', min_distance);
end

peak_locs = peak_locs(peak_locs >= active_left & peak_locs <= active_right);
if isempty(peak_locs)
    [~, peak_locs] = max(consensus);
end
peak_locs = sort(peak_locs(:));

n_ridges = numel(peak_locs);
lo_idx = nan(n_ridges, 1);
hi_idx = nan(n_ridges, 1);
half_width = nan(n_ridges, 1);
region = strings(n_ridges, 1);

for j = 1:n_ridges
    if n_ridges == 1
        hw = max(ridge_min_half_width, round(active_width / 20));
    else
        left_sep = Inf;
        right_sep = Inf;
        if j > 1
            left_sep = peak_locs(j) - peak_locs(j - 1);
        end
        if j < n_ridges
            right_sep = peak_locs(j + 1) - peak_locs(j);
        end
        local_sep = min(left_sep, right_sep);
        if ~isfinite(local_sep)
            local_sep = max(left_sep, right_sep);
        end
        hw = max(ridge_min_half_width, round(local_sep / 3));
    end

    lo_idx(j) = max(active_left, peak_locs(j) - hw);
    hi_idx(j) = min(active_right, peak_locs(j) + hw);
    half_width(j) = hw;

    relative_position = (peak_locs(j) - active_left) / active_width;
    if relative_position < 1/3
        region(j) = "early";
    elseif relative_position < 2/3
        region(j) = "middle";
    else
        region(j) = "late";
    end
end

windows = table( ...
    (1:n_ridges)', peak_locs, lo_idx, hi_idx, half_width, region, ...
    consensus(peak_locs)', ...
    'VariableNames', {'ridge_id', 'center_idx', 'lo_idx', 'hi_idx', ...
    'half_width', 'region', 'prewarp_consensus_height'});

definition = struct();
definition.consensus = consensus;
definition.active_left = active_left;
definition.active_right = active_right;
definition.active_width = active_width;
definition.windows = windows;

end

function metrics = evaluate_sample_ridge_metrics(activity, definition, ref_idx)

[n_samples, ~] = size(activity);
windows = definition.windows;
n_ridges = height(windows);

position = nan(n_samples, n_ridges);
local_mass = nan(n_samples, n_ridges);

for j = 1:n_ridges
    idx = windows.lo_idx(j):windows.hi_idx(j);
    for i = 1:n_samples
        local_activity = activity(i, idx);
        mass = sum(local_activity, 'omitnan');
        if isfinite(mass) && mass > 0
            position(i, j) = sum(idx .* local_activity, 'omitnan') / mass;
            local_mass(i, j) = mass;
        end
    end
end

cohort_center = nan(1, n_ridges);
cohort_scale = nan(1, n_ridges);

non_reference = (1:n_samples)' ~= ref_idx;

for j = 1:n_ridges
    valid = non_reference & isfinite(position(:, j)) & ...
        isfinite(local_mass(:, j)) & local_mass(:, j) > 0;
    if nnz(valid) < 3
        continue;
    end

    cohort_center(j) = weighted_quantile( ...
        position(valid, j), local_mass(valid, j), 0.5);

    absolute_deviation = abs(position(valid, j) - cohort_center(j));
    robust_mad = weighted_quantile( ...
        absolute_deviation, local_mass(valid, j), 0.5);

    % The half-width prevents a nearly perfect cohort from producing an
    % arbitrarily small denominator. Offsets are interpreted as fractions
    % of the fixed local ridge window.
    cohort_scale(j) = max(robust_mad, 0.05 * windows.half_width(j));
end

offset_points = abs(position - cohort_center);
offset_window_fraction = offset_points ./ windows.half_width';
offset_robust_scale = offset_points ./ cohort_scale;

% Ridge-specific extreme flags use a standard Tukey outer fence across
% samples. No lambda-dependent samples are removed before calculating it.
ridge_extreme_flag = false(n_samples, n_ridges);
for j = 1:n_ridges
    ridge_extreme_flag(:, j) = robust_upper_outlier( ...
        offset_window_fraction(:, j));
end

regions = ["early", "middle", "late"];
region_offset = nan(n_samples, numel(regions));
region_max = nan(n_samples, numel(regions));
for r = 1:numel(regions)
    mask = windows.region == regions(r);
    if any(mask)
        region_offset(:, r) = median( ...
            offset_window_fraction(:, mask), 2, 'omitnan');
        region_max(:, r) = max( ...
            offset_window_fraction(:, mask), [], 2, 'omitnan');
    end
end

sample_median = median(offset_window_fraction, 2, 'omitnan');
sample_p90 = row_percentile(offset_window_fraction, 90);
sample_max = max(offset_window_fraction, [], 2, 'omitnan');
sample_region_max = max(region_max, [], 2, 'omitnan');
n_extreme_ridges = sum(ridge_extreme_flag, 2);
missing_fraction = mean(~isfinite(position), 2);

metrics = struct();
metrics.position = position;
metrics.local_mass = local_mass;
metrics.cohort_center = cohort_center;
metrics.cohort_scale = cohort_scale;
metrics.offset_points = offset_points;
metrics.offset_window_fraction = offset_window_fraction;
metrics.offset_robust_scale = offset_robust_scale;
metrics.ridge_extreme_flag = ridge_extreme_flag;
metrics.sample_median = sample_median;
metrics.sample_p90 = sample_p90;
metrics.sample_max = sample_max;
metrics.region_offset = region_offset;
metrics.region_max = region_max;
metrics.sample_region_max = sample_region_max;
metrics.n_extreme_ridges = n_extreme_ridges;
metrics.missing_fraction = missing_fraction;
metrics.regions = regions;

end

function T = build_sample_lambda_table(metrics, details, sample_idx, ...
    lambda2, result_type)

n = numel(sample_idx);

[tf, loc] = ismember(sample_idx, details.sample_idx);
if ~all(tf)
    error('NPTW details do not contain every requested sample index.');
end

ridge_offset_median = metrics.sample_median(sample_idx);
ridge_offset_p90 = metrics.sample_p90(sample_idx);
ridge_offset_max = metrics.sample_max(sample_idx);
region_offset_max = metrics.sample_region_max(sample_idx);
n_extreme_ridges = metrics.n_extreme_ridges(sample_idx);
missing_ridge_fraction = metrics.missing_fraction(sample_idx);

p90_flag = robust_upper_outlier(ridge_offset_p90);
max_flag = robust_upper_outlier(ridge_offset_max);
region_flag = robust_upper_outlier(region_offset_max);
missing_flag = robust_upper_outlier(missing_ridge_fraction);

outlier_flag = p90_flag | max_flag | region_flag | missing_flag;

T = table( ...
    sample_idx, repmat(lambda2, n, 1), repmat(string(result_type), n, 1), ...
    ridge_offset_median, ridge_offset_p90, ridge_offset_max, ...
    metrics.region_offset(sample_idx, 1), ...
    metrics.region_offset(sample_idx, 2), ...
    metrics.region_offset(sample_idx, 3), ...
    region_offset_max, n_extreme_ridges, missing_ridge_fraction, ...
    p90_flag, max_flag, region_flag, missing_flag, outlier_flag, ...
    logical(details.converged(loc)), logical(details.nptw_rejected(loc)), ...
    details.n_iter(loc), details.rms_monotone_repair(loc), ...
    details.nrmse_final(loc), details.corr_final(loc), ...
    'VariableNames', { ...
    'sample_idx', 'lambda2', 'result_type', ...
    'ridge_offset_median', 'ridge_offset_p90', 'ridge_offset_max', ...
    'early_offset_median', 'middle_offset_median', 'late_offset_median', ...
    'region_offset_max', 'n_extreme_ridges', 'missing_ridge_fraction', ...
    'p90_outlier', 'max_outlier', 'region_outlier', 'missing_outlier', ...
    'outlier_flag', 'converged', 'nptw_rejected', 'n_iter', ...
    'rms_monotone_repair', 'nrmse_final', 'corr_final'});

end

function T = build_prewarp_sample_table(metrics, sample_idx)

ridge_offset_p90 = metrics.sample_p90(sample_idx);
ridge_offset_max = metrics.sample_max(sample_idx);
region_offset_max = metrics.sample_region_max(sample_idx);
missing_ridge_fraction = metrics.missing_fraction(sample_idx);

p90_flag = robust_upper_outlier(ridge_offset_p90);
max_flag = robust_upper_outlier(ridge_offset_max);
region_flag = robust_upper_outlier(region_offset_max);
missing_flag = robust_upper_outlier(missing_ridge_fraction);
outlier_flag = p90_flag | max_flag | region_flag | missing_flag;

T = table(sample_idx, ridge_offset_p90, ridge_offset_max, ...
    region_offset_max, missing_ridge_fraction, p90_flag, max_flag, ...
    region_flag, missing_flag, outlier_flag);

end

function T = build_ridge_long_table(metrics, sample_idx, lambda2, result_type)

n_samples = numel(sample_idx);
n_ridges = size(metrics.position, 2);

sample_column = repelem(sample_idx, n_ridges);
ridge_column = repmat((1:n_ridges)', n_samples, 1);

T = table( ...
    sample_column, repmat(lambda2, n_samples * n_ridges, 1), ...
    repmat(string(result_type), n_samples * n_ridges, 1), ...
    ridge_column, ...
    reshape(metrics.position(sample_idx, :)', [], 1), ...
    reshape(metrics.local_mass(sample_idx, :)', [], 1), ...
    reshape(metrics.offset_points(sample_idx, :)', [], 1), ...
    reshape(metrics.offset_window_fraction(sample_idx, :)', [], 1), ...
    reshape(metrics.offset_robust_scale(sample_idx, :)', [], 1), ...
    reshape(metrics.ridge_extreme_flag(sample_idx, :)', [], 1), ...
    'VariableNames', {'sample_idx', 'lambda2', 'result_type', ...
    'ridge_id', 'position', 'local_mass', 'offset_points', ...
    'offset_window_fraction', 'offset_robust_scale', ...
    'ridge_extreme_flag'});

end

function summary = build_lambda_summary(lambda_results, sample_idx, ...
    subset_mask, subset_label)

n_lambda = numel(lambda_results);
rows = cell(n_lambda, 1);

selected_samples = sample_idx(subset_mask);

for j = 1:n_lambda
    T = lambda_results{j}.sample_table;
    mask = ismember(T.sample_idx, selected_samples);
    X = T(mask, :);

    rows{j} = table( ...
        lambda_results{j}.lambda2, string(subset_label), height(X), ...
        median(X.ridge_offset_median, 'omitnan'), ...
        median(X.ridge_offset_p90, 'omitnan'), ...
        vector_percentile(X.ridge_offset_p90, 90), ...
        vector_percentile(X.ridge_offset_p90, 95), ...
        max(X.ridge_offset_p90, [], 'omitnan'), ...
        vector_percentile(X.region_offset_max, 90), ...
        median(X.early_offset_median, 'omitnan'), ...
        median(X.middle_offset_median, 'omitnan'), ...
        median(X.late_offset_median, 'omitnan'), ...
        vector_percentile(X.early_offset_median, 90), ...
        vector_percentile(X.middle_offset_median, 90), ...
        vector_percentile(X.late_offset_median, 90), ...
        mean(X.outlier_flag), mean(~X.converged), ...
        mean(X.nptw_rejected), ...
        'VariableNames', {'lambda2', 'subset', 'n_samples', ...
        'sample_median_median', 'sample_p90_median', ...
        'sample_p90_p90', 'sample_p90_p95', 'sample_p90_max', ...
        'region_max_p90', ...
        'early_offset_median', 'middle_offset_median', ...
        'late_offset_median', ...
        'early_offset_p90', 'middle_offset_p90', 'late_offset_p90', ...
        'outlier_fraction', 'nonconverged_fraction', ...
        'rejected_fraction'});
end

summary = vertcat(rows{:});

end

function flag = robust_upper_outlier(x)

x = double(x(:));
flag = false(size(x));
valid = isfinite(x);

if nnz(valid) < 4
    return;
end

q1 = prctile(x(valid), 25);
q3 = prctile(x(valid), 75);
iqr_value = q3 - q1;

if ~isfinite(iqr_value)
    return;
end

if iqr_value <= eps(max(abs([q1 q3 1])))
    % When the bulk is nearly identical, only values clearly above that
    % common level are considered extreme.
    tolerance = max(1e-12, 1e-6 * max(abs(q3), 1));
    threshold = q3 + tolerance;
else
    threshold = q3 + 3 * iqr_value;
end

flag(valid) = x(valid) > threshold;

end

function p = vector_percentile(x, percentile_value)

x = x(isfinite(x));
if isempty(x)
    p = NaN;
else
    p = prctile(x, percentile_value);
end

end

function p = row_percentile(X, percentile_value)

p = nan(size(X, 1), 1);
for i = 1:size(X, 1)
    values = X(i, :);
    values = values(isfinite(values));
    if ~isempty(values)
        p(i) = prctile(values, percentile_value);
    end
end

end

function value = weighted_quantile(x, w, q)

x = x(:);
w = w(:);
valid = isfinite(x) & isfinite(w) & w > 0;
x = x(valid);
w = w(valid);

if isempty(x)
    value = NaN;
    return;
end

[x, order] = sort(x);
w = w(order);
cumulative = cumsum(w) / sum(w);
idx = find(cumulative >= q, 1, 'first');
value = x(idx);

end

function n = nearest_odd(n)

n = max(1, round(n));
if mod(n, 2) == 0
    n = n + 1;
end

end

function text = upper_first(value)

text = string(value);
if strlength(text) > 0
    text = upper(extractBefore(text, 2)) + extractAfter(text, 1);
end

end
