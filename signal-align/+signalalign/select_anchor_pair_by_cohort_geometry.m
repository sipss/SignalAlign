function [selected_idx, frontier_mask] = ...
    select_anchor_pair_by_cohort_geometry(candidate_table)
%SELECT_ANCHOR_PAIR_BY_COHORT_GEOMETRY Rank geometrically reliable pairs.
%
% [selected_idx, frontier_mask] = ...
%     signalalign.select_anchor_pair_by_cohort_geometry(candidate_table)
%
% selects one row from a table of evaluated reference-anchor candidates.
% Selection is hierarchical:
%
%   1. retain the minimum bad-sample-fraction class
%   2. retain candidates not dominated in pair matchability and cohort
%      ridge dispersion
%   3. prefer broader active-domain control
%   4. resolve remaining ties using ridge-tail dispersion and alignment
%      diagnostics
%
% No weighted sum of unrelated metrics is used.
%
% Required table variables:
%   bad_sample_fraction
%   pair_match_fraction
%   ridge_dispersion
%   ridge_dispersion_p90
%   max_uncontrolled_active
%   median_block_nrmse
%
% Outputs:
%   selected_idx  - Row index in candidate_table.
%
%   frontier_mask - Logical vector marking candidates on the reliability
%                   frontier after bad-sample filtering.
%
% See also:
%   signalalign.evaluate_cohort_ridge_geometry,
%   signalalign.evaluate_fixed_pairs_bestpair

required = { ...
    'bad_sample_fraction', ...
    'pair_match_fraction', ...
    'ridge_dispersion', ...
    'ridge_dispersion_p90', ...
    'max_uncontrolled_active', ...
    'median_block_nrmse'};

for i = 1:numel(required)
    if ~ismember(required{i}, candidate_table.Properties.VariableNames)
        error('candidate_table does not contain "%s".', required{i});
    end
end

n = height(candidate_table);

if n == 0
    error('candidate_table is empty.');
end

frontier_mask = false(n, 1);

bad_fraction = candidate_table.bad_sample_fraction;
minimum_bad_fraction = min(bad_fraction, [], 'omitnan');

if isempty(minimum_bad_fraction) || ~isfinite(minimum_bad_fraction)
    reliability_pool_mask = true(n, 1);
else
    tolerance = max(1e-12, 10 * eps(max(1, abs(minimum_bad_fraction))));
    reliability_pool_mask = ...
        bad_fraction <= minimum_bad_fraction + tolerance;
end

pool_idx = find(reliability_pool_mask);
pool = candidate_table(reliability_pool_mask, :);

match_fraction = pool.pair_match_fraction;
ridge_dispersion = pool.ridge_dispersion;

match_available = ~all(isnan(match_fraction));
pool_frontier = true(height(pool), 1);

for i = 1:height(pool)

    for j = 1:height(pool)

        if i == j
            continue
        end

        if match_available

            match_i = match_fraction(i);
            match_j = match_fraction(j);

            if isnan(match_i)
                match_i = -Inf;
            end

            if isnan(match_j)
                match_j = -Inf;
            end

            no_worse = ...
                match_j >= match_i && ...
                ridge_dispersion(j) <= ridge_dispersion(i);

            strictly_better = ...
                match_j > match_i || ...
                ridge_dispersion(j) < ridge_dispersion(i);

        else

            no_worse = ...
                ridge_dispersion(j) <= ridge_dispersion(i);

            strictly_better = ...
                ridge_dispersion(j) < ridge_dispersion(i);

        end

        if no_worse && strictly_better
            pool_frontier(i) = false;
            break
        end

    end

end

frontier_mask(pool_idx(pool_frontier)) = true;

frontier_idx = find(frontier_mask);

if isempty(frontier_idx)
    frontier_idx = pool_idx;
    frontier_mask(frontier_idx) = true;
end

frontier = candidate_table(frontier_idx, :);

frontier.original_row = frontier_idx;

frontier = sortrows( ...
    frontier, ...
    { ...
    'max_uncontrolled_active', ...
    'ridge_dispersion_p90', ...
    'ridge_dispersion', ...
    'median_block_nrmse', ...
    'pair_match_fraction'}, ...
    { ...
    'ascend', ...
    'ascend', ...
    'ascend', ...
    'ascend', ...
    'descend'});

selected_idx = frontier.original_row(1);

end
