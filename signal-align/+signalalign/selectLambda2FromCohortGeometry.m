function selection = selectLambda2FromCohortGeometry(diagnostics, options)
%SELECTLAMBDA2FROMCOHORTGEOMETRY Select admissible global λ2 values.
%
% selection = signalalign.selectLambda2FromCohortGeometry(diagnostics, config)
% compares the λ2 solutions using paired cohort-level geometric
% evidence. Selection is hierarchical rather than based on a weighted sum
% or the isolated optimum of one metric.
%
% The selector first removes λ2 values with significantly greater
% outlier incidence than the best solutions. It then compares ridge-offset
% distributions among the remaining values and returns the admissible final
% candidate set. When the evidence supports a unique value,
% preferred_lambda is populated. Otherwise final_lambdas preserves the
% ambiguity for resolveLambda2Selection.
%
% This function implements the current cohort-wide regularization selector.
% It operates directly on the complete cohort diagnostics produced for each λ2.
%
% Inputs:
%   diagnostics - Structure returned by analyzeLambda2CohortGeometry.
%   config      - Lambda-selection configuration, including alpha and
%                 bootstrap/random-seed settings used by the paired tests.
%
% Output:
%   selection   - Structure containing admissibility masks, pairwise test
%                 tables, preferred_lambda and final_lambdas.
%
% See also: signalalign.analyzeLambda2CohortGeometry,
%   signalalign.resolveLambda2Selection

if nargin < 2, options = struct(); end
alpha = get_opt(options,'alpha',0.05);
n_bootstrap = get_opt(options,'n_bootstrap',3000);
random_seed = get_opt(options,'random_seed',1);
required_fields = { ...
    'selected_lambdas', 'sample_lambda_table', ...
    'classification_table', 'summary_common'};

for i = 1:numel(required_fields)
    if ~isfield(diagnostics, required_fields{i})
        error('diagnostics.%s is required.', required_fields{i});
    end
end

lambda_values = diagnostics.selected_lambdas(:);
n_lambda = numel(lambda_values);

sample_table = diagnostics.sample_lambda_table;
classification = diagnostics.classification_table;
summary_common = diagnostics.summary_common;

if n_lambda < 2
    error('At least two λ values are required.');
end

common_sample_idx = classification.sample_idx( ...
    classification.common_evaluable);

if isempty(common_sample_idx)
    error('The common evaluable subset is empty.');
end

% Build one aligned sample-level table per λ in a common sample order.
lambda_tables = cell(n_lambda, 1);
for j = 1:n_lambda
    mask = sample_table.lambda2 == lambda_values(j) & ...
        ismember(sample_table.sample_idx, common_sample_idx);
    T = sample_table(mask, :);
    [tf, loc] = ismember(common_sample_idx, T.sample_idx);
    if ~all(tf)
        error('Missing common samples for lambda %.6g.', lambda_values(j));
    end
    lambda_tables{j} = T(loc, :);
end

n_common = numel(common_sample_idx);
fprintf('Common evaluable samples: %d\n', n_common);
fprintf('Compared λs: %s\n', mat2str(lambda_values'));

%% Stage 1: paired comparison of outlier incidence

outlier_counts = zeros(n_lambda, 1);
outlier_matrix = false(n_common, n_lambda);

for j = 1:n_lambda
    outlier_matrix(:, j) = logical(lambda_tables{j}.outlier_flag);
    outlier_counts(j) = nnz(outlier_matrix(:, j));
end

minimum_outlier_count = min(outlier_counts);
minimum_outlier_indices = find(outlier_counts == minimum_outlier_count);

outlier_test_rows = cell(0, 1);
row_counter = 0;
outlier_excluded = false(n_lambda, 1);

for candidate_idx = 1:n_lambda
    for reference_position = 1:numel(minimum_outlier_indices)
        reference_idx = minimum_outlier_indices(reference_position);

        if candidate_idx == reference_idx
            continue;
        end

        candidate_flag = outlier_matrix(:, candidate_idx);
        reference_flag = outlier_matrix(:, reference_idx);

        candidate_only = nnz(candidate_flag & ~reference_flag);
        reference_only = nnz(~candidate_flag & reference_flag);

        p_value = exact_one_sided_mcnemar( ...
            candidate_only, reference_only);

        candidate_is_worse = ...
            outlier_counts(candidate_idx) > outlier_counts(reference_idx);

        significantly_worse = candidate_is_worse && p_value < alpha;

        % A λ is excluded when it is significantly worse than at
        % least one solution attaining the minimum outlier count.
        outlier_excluded(candidate_idx) = ...
            outlier_excluded(candidate_idx) || significantly_worse;

        row_counter = row_counter + 1;
        outlier_test_rows{row_counter, 1} = table( ...
            lambda_values(candidate_idx), ...
            lambda_values(reference_idx), ...
            outlier_counts(candidate_idx), ...
            outlier_counts(reference_idx), ...
            candidate_only, reference_only, p_value, ...
            significantly_worse, ...
            'VariableNames', { ...
            'candidate_lambda', 'minimum_outlier_lambda', ...
            'candidate_outlier_count', 'reference_outlier_count', ...
            'candidate_only_outliers', 'reference_only_outliers', ...
            'p_value_one_sided', 'significantly_worse'});
    end
end

if isempty(outlier_test_rows)
    pairwise_outlier_tests = table();
else
    pairwise_outlier_tests = vertcat(outlier_test_rows{:});
end

outlier_admissible = ~outlier_excluded;

% Never allow numerical roundoff or a pathological test result to remove
% every λ. Minimum-outlier solutions are always retained.
outlier_admissible(minimum_outlier_indices) = true;

%% Stage 2: paired-bootstrap geometric dominance

% The first front protects the upper sample tail and the worst region.
core_metric_names = ["ridge_offset_p90", "region_offset_max"];

% The second front checks that improvement is not achieved by sacrificing
% one broad chromatographic region.
regional_metric_names = [ ...
    "early_offset_median", ...
    "middle_offset_median", ...
    "late_offset_median"];

rng(random_seed, 'twister');

core_dominance = false(n_lambda, n_lambda);
regional_dominance = false(n_lambda, n_lambda);
pairwise_geometry_rows = cell(0, 1);
row_counter = 0;

for a = 1:n_lambda
    for b = 1:n_lambda
        if a == b
            continue;
        end

        [core_dominates, core_not_worse, core_better, ...
            core_details] = paired_bootstrap_dominance( ...
            lambda_tables{a}, lambda_tables{b}, ...
            core_metric_names, n_bootstrap, alpha);

        [regional_dominates, regional_not_worse, regional_better, ...
            regional_details] = paired_bootstrap_dominance( ...
            lambda_tables{a}, lambda_tables{b}, ...
            regional_metric_names, n_bootstrap, alpha);

        core_dominance(a, b) = core_dominates;
        regional_dominance(a, b) = regional_dominates;

        all_details = [core_details; regional_details];
        for d = 1:height(all_details)
            row_counter = row_counter + 1;
            pairwise_geometry_rows{row_counter, 1} = table( ...
                lambda_values(a), lambda_values(b), ...
                all_details.metric(d), ...
                all_details.observed_median_difference(d), ...
                all_details.ci_low(d), all_details.ci_high(d), ...
                all_details.not_worse(d), ...
                all_details.significantly_better(d), ...
                core_dominates, regional_dominates, ...
                core_not_worse, core_better, ...
                regional_not_worse, regional_better, ...
                'VariableNames', { ...
                'lambda_a', 'lambda_b', 'metric', ...
                'median_difference_a_minus_b', ...
                'ci_low', 'ci_high', ...
                'a_not_worse_on_metric', ...
                'a_significantly_better_on_metric', ...
                'a_core_dominates_b', ...
                'a_regional_dominates_b', ...
                'a_not_worse_on_all_core_metrics', ...
                'a_better_on_any_core_metric', ...
                'a_not_worse_on_all_regions', ...
                'a_better_on_any_region'});
        end
    end
end

pairwise_geometry_tests = vertcat(pairwise_geometry_rows{:});

% Core dominance is applied only among outlier-admissible λs.
core_dominated = false(n_lambda, 1);
for b = 1:n_lambda
    if ~outlier_admissible(b)
        continue;
    end
    for a = 1:n_lambda
        if a == b || ~outlier_admissible(a)
            continue;
        end
        if core_dominance(a, b)
            core_dominated(b) = true;
            break;
        end
    end
end

core_front = outlier_admissible & ~core_dominated;

% Regional dominance refines, but does not override, the core front.
regional_dominated = false(n_lambda, 1);
for b = 1:n_lambda
    if ~core_front(b)
        continue;
    end
    for a = 1:n_lambda
        if a == b || ~core_front(a)
            continue;
        end
        if regional_dominance(a, b)
            regional_dominated(b) = true;
            break;
        end
    end
end

final_front = core_front & ~regional_dominated;

% Defensive fallback: preserve the previous non-empty front.
if ~any(final_front)
    final_front = core_front;
end
if ~any(final_front)
    final_front = outlier_admissible;
end

%% Evidence counts and final decision

core_wins = sum(core_dominance, 2);
core_losses = sum(core_dominance, 1)';
regional_wins = sum(regional_dominance, 2);
regional_losses = sum(regional_dominance, 1)';

candidate_indices = find(final_front);
candidate_lambdas = lambda_values(candidate_indices);

preferred_lambda = NaN;
selection_ambiguity = true;
selection_reason = "Multiple non-dominated λs remain.";

if numel(candidate_indices) == 1
    preferred_lambda = lambda_values(candidate_indices);
    selection_ambiguity = false;
    selection_reason = ...
        "Unique λ remains after outlier, core-tail and regional dominance.";
else
    % A unique evidence leader is accepted only when it has no pairwise
    % dominance loss against another final-front candidate.
    candidate_score = core_wins(candidate_indices) + ...
        regional_wins(candidate_indices);
    [best_score, best_position] = max(candidate_score);
    tied_best = candidate_score == best_score;

    if nnz(tied_best) == 1
        best_idx = candidate_indices(best_position);
        losses_inside_front = sum( ...
            core_dominance(candidate_indices, best_idx)) + ...
            sum(regional_dominance(candidate_indices, best_idx));

        if losses_inside_front == 0
            preferred_lambda = lambda_values(best_idx);
            selection_ambiguity = false;
            selection_reason = ...
                "Unique dominance-evidence leader with no loss inside the final front.";
        end
    end
end

%% Assemble summary table

[tf, summary_loc] = ismember(lambda_values, summary_common.lambda2);
if ~all(tf)
    error('summary_common does not contain every compared λ.');
end
summary = summary_common(summary_loc, :);

selection_summary = summary;
selection_summary.outlier_count = outlier_counts;
selection_summary.minimum_outlier_solution = ...
    outlier_counts == minimum_outlier_count;
selection_summary.outlier_admissible = outlier_admissible;
selection_summary.core_dominated = core_dominated;
selection_summary.core_front = core_front;
selection_summary.regional_dominated = regional_dominated;
selection_summary.final_front = final_front;
selection_summary.core_wins = core_wins;
selection_summary.core_losses = core_losses;
selection_summary.regional_wins = regional_wins;
selection_summary.regional_losses = regional_losses;
selection_summary.preferred = ...
    isfinite(preferred_lambda) & lambda_values == preferred_lambda;



selection = struct();
selection.alpha = alpha;
selection.n_bootstrap = n_bootstrap;
selection.random_seed = random_seed;
selection.lambda_values = lambda_values;
selection.common_sample_idx = common_sample_idx;
selection.outlier_counts = outlier_counts;
selection.outlier_admissible = outlier_admissible;
selection.core_dominance = core_dominance;
selection.regional_dominance = regional_dominance;
selection.core_front = core_front;
selection.final_front = final_front;
selection.candidate_lambdas = candidate_lambdas;
selection.final_lambdas = candidate_lambdas;
selection.preferred_lambda = preferred_lambda;
selection.selection_ambiguity = selection_ambiguity;
selection.selection_reason = selection_reason;
selection.summary = selection_summary;
selection.pairwise_outlier_tests = pairwise_outlier_tests;
selection.pairwise_geometry_tests = pairwise_geometry_tests;
end

function value = get_opt(S,name,default)
if isfield(S,name) && ~isempty(S.(name)), value=S.(name); else, value=default; end
end

function p_value = exact_one_sided_mcnemar(candidate_only, reference_only)
% Exact one-sided McNemar test for candidate having more paired failures.

n_discordant = candidate_only + reference_only;
if n_discordant == 0 || candidate_only <= reference_only
    p_value = 1;
    return;
end

% P[X >= candidate_only], X ~ Binomial(n_discordant, 0.5).
p_value = betainc(0.5, candidate_only, reference_only + 1);
p_value = min(max(p_value, 0), 1);

end

function [dominates, not_worse_all, better_any, details] = ...
    paired_bootstrap_dominance(Ta, Tb, metric_names, n_bootstrap, alpha)
% A dominates B when A is not significantly worse on every metric and is
% significantly better on at least one metric. Lower values are better.

n_metrics = numel(metric_names);
metric = strings(n_metrics, 1);
observed = nan(n_metrics, 1);
ci_low = nan(n_metrics, 1);
ci_high = nan(n_metrics, 1);
not_worse = false(n_metrics, 1);
significantly_better = false(n_metrics, 1);

for m = 1:n_metrics
    name = metric_names(m);
    xa = double(Ta.(name));
    xb = double(Tb.(name));
    valid = isfinite(xa) & isfinite(xb);
    difference = xa(valid) - xb(valid);

    metric(m) = name;

    if isempty(difference)
        continue;
    end

    observed(m) = median(difference, 'omitnan');

    n = numel(difference);
    bootstrap_medians = nan(n_bootstrap, 1);
    for b = 1:n_bootstrap
        idx = randi(n, n, 1);
        bootstrap_medians(b) = median(difference(idx), 'omitnan');
    end

    ci_low(m) = prctile(bootstrap_medians, 100 * alpha / 2);
    ci_high(m) = prctile(bootstrap_medians, 100 * (1 - alpha / 2));

    % CI entirely above zero: A is significantly worse.
    not_worse(m) = ci_low(m) <= 0;

    % CI entirely below zero: A is significantly better.
    significantly_better(m) = ci_high(m) < 0;
end

not_worse_all = all(not_worse);
better_any = any(significantly_better);
dominates = not_worse_all && better_any;

details = table(metric, observed, ci_low, ci_high, ...
    not_worse, significantly_better, ...
    'VariableNames', {'metric', 'observed_median_difference', ...
    'ci_low', 'ci_high', 'not_worse', 'significantly_better'});

end

function text = format_lambda(lambda2)
if isfinite(lambda2)
    text = sprintf('%.6g', lambda2);
else
    text = 'ambiguous';
end
end
