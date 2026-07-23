function [best_pair, pair_details] = evaluate_fixed_pairs_bestpair( ...
    X, ...
    x_ref, ...
    peak_tables, ...
    ref_idx, ...
    training_idx, ...
    ref_early_candidates, ...
    ref_late_candidates, ...
    t_index, ...
    nTime, ...
    anchor_opts, ...
    geom_opts)
%EVALUATE_FIXED_PAIRS_BESTPAIR Select the best fixed reference-anchor pair.
%
% [best_pair, pair_details] = ...
%     signalalign.evaluate_fixed_pairs_bestpair( ...
%         X, x_ref, peak_tables, ref_idx, training_idx, ...
%         ref_early_candidates, ref_late_candidates, ...
%         t_index, nTime, anchor_opts, geom_opts)
%
% evaluates candidate early/late reference-anchor pairs and selects the best
% pair for affine prewarp initialization.
%
% The function receives early and late anchor candidates detected in the
% reference signal. It builds all valid early-late combinations, evaluates
% each pair on a representative subset of cohort samples, and ranks the
% pairs according to alignment quality, geometric plausibility and optional
% anchor-consensus diagnostics.
%
% This function belongs to the global initialization stage of SignalAlign.
% It does not perform NPTW refinement. Its output is used later to define
% fixed reference anchors for affine prewarping.
%
% Inputs:
%   X                    - Signal matrix, with one signal per row.
%
%   x_ref                - Selected reference signal.
%
%   peak_tables          - Cell array of detected peak tables, one per
%                          signal.
%
%   ref_idx              - Index of the reference signal.
%
%   training_idx         - Indices of representative samples used to evaluate
%                          and rank candidate anchor pairs.
%
%   ref_early_candidates - Candidate early-anchor locations in the reference
%                          signal.
%
%   ref_late_candidates  - Candidate late-anchor locations in the reference
%                          signal.
%
%   t_index              - Signal index or axis grid used during affine
%                          prewarp evaluation.
%
%   nTime                - Number of time/index points in each signal.
%
%   anchor_opts          - Anchor-selection configuration structure.
%
%   geom_opts            - Geometry and affine-prewarp configuration
%                          structure.
%
% Outputs:
%   best_pair    - Structure containing the selected reference-anchor pair
%                  and its main diagnostic scores.
%
%   pair_details - Table containing all evaluated candidate pairs and their
%                  ranking metrics.
%
% Notes:
%   Each valid pair is then evaluated by searching compatible sample anchors
%   in the representative evaluation samples and computing affine-prewarp
%   diagnostics such as block NRMSE, global NRMSE, bad-block fraction, slope
%   deviation and maximum shift.
%
%   When anchor consensus is enabled, the function also estimates how often
%   peaks close to the candidate reference anchors are observed across the
%   representative evaluation samples.
%
% See also:
%   signalalign.get_anchor_peak_candidates,
%   signalalign.search_sample_anchors_fixed_ref_absolute_only,
%   signalalign.selectReferenceAndFixedAnchors

anchor_opts_local = anchor_opts;
anchor_opts_local.signal_length = nTime;

selection_method = string(signalalign.get_option_with_default( ...
    geom_opts, ...
    'reference_anchor_pair_selection_method', ...
    "cohort_geometry"));

cohort_geometry_enable = ...
    selection_method == "cohort_geometry";

%% Build valid reference-anchor pairs

pair_ref_early = [];
pair_ref_late = [];

min_sep = signalalign.get_option_with_default( ...
    geom_opts, ...
    'min_ref_anchor_separation', ...
    []);

if isempty(min_sep)
    min_sep = 0;
end

for a = 1:numel(ref_early_candidates)

    ref_early = ref_early_candidates(a);

    for b = 1:numel(ref_late_candidates)

        ref_late = ref_late_candidates(b);

        if ref_late <= ref_early
            continue
        end

        if (ref_late - ref_early) < min_sep
            continue
        end

        pair_ref_early(end+1, 1) = ref_early; %#ok<AGROW>
        pair_ref_late(end+1, 1) = ref_late; %#ok<AGROW>

    end
end

nPairs = numel(pair_ref_early);

if nPairs == 0
    error('No valid fixed reference-anchor pair found.');
end

%% Precompute training-sample anchor candidates

nTrain = numel(training_idx);

sample_early_candidates_cell = cell(nTrain, 1);
sample_late_candidates_cell  = cell(nTrain, 1);
sample_candidate_ok = true(nTrain, 1);

for ii = 1:nTrain

    k = training_idx(ii);

    if k == ref_idx
        sample_early_candidates_cell{ii} = [];
        sample_late_candidates_cell{ii} = [];
        continue
    end

    try
        [sample_early_candidates_cell{ii}, sample_late_candidates_cell{ii}] = ...
            signalalign.get_anchor_peak_candidates( ...
                peak_tables{k}, ...
                anchor_opts_local);
    catch
        sample_candidate_ok(ii) = false;
        sample_early_candidates_cell{ii} = [];
        sample_late_candidates_cell{ii} = [];
    end
end

%% Read anchor-consensus options

anchor_consensus_enable = signalalign.get_option_with_default( ...
    geom_opts, ...
    'anchor_consensus_enable', ...
    false);

anchor_consensus_tol_fraction = signalalign.get_option_with_default( ...
    geom_opts, ...
    'anchor_consensus_tol_fraction', ...
    0.03);

anchor_consensus_min_tol = signalalign.get_option_with_default( ...
    geom_opts, ...
    'anchor_consensus_min_tol', ...
    80);

anchor_consensus_use_in_sorting = signalalign.get_option_with_default( ...
    geom_opts, ...
    'anchor_consensus_use_in_sorting', ...
    false);

anchor_consensus_tol = max( ...
    anchor_consensus_min_tol, ...
    anchor_consensus_tol_fraction * nTime);

%% Preallocate pair-level diagnostics

bad_sample_fraction_col = nan(nPairs, 1);
median_block_nrmse_col = nan(nPairs, 1);
median_global_nrmse_col = nan(nPairs, 1);
median_bad_block_fraction_col = nan(nPairs, 1);
median_abs_slope_minus_one_col = nan(nPairs, 1);
median_max_shift_col = nan(nPairs, 1);
anchor_separation_col = pair_ref_late - pair_ref_early;

ridge_dispersion_col = nan(nPairs, 1);
ridge_dispersion_p90_col = nan(nPairs, 1);
ridge_dispersion_max_col = nan(nPairs, 1);
consensus_sharpness_col = nan(nPairs, 1);
active_left_col = nan(nPairs, 1);
active_right_col = nan(nPairs, 1);
max_uncontrolled_active_col = nan(nPairs, 1);
anchor_span_active_col = nan(nPairs, 1);
n_consensus_ridges_col = nan(nPairs, 1);
ridge_details_cell = cell(nPairs, 1);

early_match_fraction_col = nan(nPairs, 1);
late_match_fraction_col  = nan(nPairs, 1);
pair_match_fraction_col  = nan(nPairs, 1);

%% Evaluate candidate reference-anchor pairs

for ipair = 1:nPairs

    ref_early = pair_ref_early(ipair);
    ref_late  = pair_ref_late(ipair);

    %% Anchor-consensus diagnostics

    if anchor_consensus_enable

        early_match = false(nTrain, 1);
        late_match  = false(nTrain, 1);

        for ii = 1:nTrain

            k = training_idx(ii);

            if k == ref_idx
                continue
            end

            T = peak_tables{k};

            if isempty(T) || height(T) == 0
                continue
            end

            all_idx = T.idx(:);

            early_match(ii) = ...
                any(abs(all_idx - ref_early) <= anchor_consensus_tol);

            late_match(ii) = ...
                any(abs(all_idx - ref_late) <= anchor_consensus_tol);

        end

        valid_consensus_samples = training_idx(:) ~= ref_idx;

        if any(valid_consensus_samples)

            early_match_fraction_col(ipair) = ...
                mean(early_match(valid_consensus_samples));

            late_match_fraction_col(ipair) = ...
                mean(late_match(valid_consensus_samples));

            pair_match_fraction_col(ipair) = ...
                mean(early_match(valid_consensus_samples) & ...
                     late_match(valid_consensus_samples));

        end

    end

    %% Alignment-based pair evaluation

    sample_ok = false(nTrain, 1);
    sample_block_nrmse = nan(nTrain, 1);
    sample_global_nrmse = nan(nTrain, 1);
    sample_bad_block_fraction = nan(nTrain, 1);
    sample_abs_slope_minus_one = nan(nTrain, 1);
    sample_max_shift = nan(nTrain, 1);

    if cohort_geometry_enable
        pair_prewarped_signals = nan(nTrain, nTime);
    else
        pair_prewarped_signals = [];
    end

    for ii = 1:nTrain

        k = training_idx(ii);
        y = X(k, :)';

        if k == ref_idx

            sample_ok(ii) = true;
            sample_block_nrmse(ii) = 0;
            sample_global_nrmse(ii) = 0;
            sample_bad_block_fraction(ii) = 0;
            sample_abs_slope_minus_one(ii) = 0;
            sample_max_shift(ii) = 0;

            if cohort_geometry_enable
                pair_prewarped_signals(ii, :) = x_ref(:)';
            end

        elseif sample_candidate_ok(ii)

            try

                [~, y_best, result] = ...
                    signalalign.search_sample_anchors_fixed_ref_absolute_only( ...
                        x_ref, ...
                        y, ...
                        t_index, ...
                        nTime, ...
                        ref_early, ...
                        ref_late, ...
                        sample_early_candidates_cell{ii}, ...
                        sample_late_candidates_cell{ii}, ...
                        anchor_opts_local, ...
                        geom_opts);

                sample_ok(ii) = true;
                sample_block_nrmse(ii) = result.median_block_nrmse;
                sample_global_nrmse(ii) = result.global_nrmse;
                sample_bad_block_fraction(ii) = result.bad_block_fraction;
                sample_abs_slope_minus_one(ii) = abs(result.affine_slope - 1);
                sample_max_shift(ii) = result.max_shift;

                if cohort_geometry_enable
                    pair_prewarped_signals(ii, :) = y_best(:)';
                end

            catch ME

                fprintf('\nPair evaluation failed. ref_early = %.3f, ref_late = %.3f, sample = %d\n', ...
                    ref_early, ref_late, k);

                fprintf('%s\n', ME.message);

                sample_ok(ii) = false;

            end

        else

            sample_ok(ii) = false;

        end
    end

    bad_sample_fraction_col(ipair) = mean(~sample_ok);

    mb = median(sample_block_nrmse, 'omitnan');

    if ~isfinite(mb)
        mb = Inf;
    end

    median_block_nrmse_col(ipair) = mb;

    median_global_nrmse_col(ipair) = ...
        median(sample_global_nrmse, 'omitnan');

    median_bad_block_fraction_col(ipair) = ...
        median(sample_bad_block_fraction, 'omitnan');

    median_abs_slope_minus_one_col(ipair) = ...
        median(sample_abs_slope_minus_one, 'omitnan');

    median_max_shift_col(ipair) = ...
        median(sample_max_shift, 'omitnan');

    if cohort_geometry_enable

        valid_geometry_rows = ...
            sample_ok & ...
            all(isfinite(pair_prewarped_signals), 2);

        if nnz(valid_geometry_rows) >= 3

            [geometry_metrics, ridge_details] = ...
                signalalign.evaluate_cohort_ridge_geometry( ...
                    pair_prewarped_signals(valid_geometry_rows, :), ...
                    ref_early, ...
                    ref_late, ...
                    geom_opts);

            ridge_dispersion_col(ipair) = ...
                geometry_metrics.ridge_dispersion;

            ridge_dispersion_p90_col(ipair) = ...
                geometry_metrics.ridge_dispersion_p90;

            ridge_dispersion_max_col(ipair) = ...
                geometry_metrics.ridge_dispersion_max;

            consensus_sharpness_col(ipair) = ...
                geometry_metrics.consensus_sharpness;

            active_left_col(ipair) = ...
                geometry_metrics.active_left;

            active_right_col(ipair) = ...
                geometry_metrics.active_right;

            max_uncontrolled_active_col(ipair) = ...
                geometry_metrics.max_uncontrolled_active;

            anchor_span_active_col(ipair) = ...
                geometry_metrics.anchor_span_active;

            n_consensus_ridges_col(ipair) = ...
                geometry_metrics.n_consensus_ridges;

            ridge_details_cell{ipair} = ridge_details;

        else

            ridge_dispersion_col(ipair) = Inf;
            ridge_dispersion_p90_col(ipair) = Inf;
            ridge_dispersion_max_col(ipair) = Inf;
            max_uncontrolled_active_col(ipair) = Inf;
            anchor_span_active_col(ipair) = 0;
            ridge_details_cell{ipair} = table();

        end

    end

end

%% Build pair-details table

pair_details = table( ...
    pair_ref_early, ...
    pair_ref_late, ...
    anchor_separation_col, ...
    early_match_fraction_col, ...
    late_match_fraction_col, ...
    pair_match_fraction_col, ...
    bad_sample_fraction_col, ...
    median_block_nrmse_col, ...
    median_global_nrmse_col, ...
    median_bad_block_fraction_col, ...
    median_abs_slope_minus_one_col, ...
    median_max_shift_col, ...
    ridge_dispersion_col, ...
    ridge_dispersion_p90_col, ...
    ridge_dispersion_max_col, ...
    consensus_sharpness_col, ...
    active_left_col, ...
    active_right_col, ...
    max_uncontrolled_active_col, ...
    anchor_span_active_col, ...
    n_consensus_ridges_col, ...
    ridge_details_cell, ...
    'VariableNames', { ...
    'ref_early', ...
    'ref_late', ...
    'anchor_separation', ...
    'early_match_fraction', ...
    'late_match_fraction', ...
    'pair_match_fraction', ...
    'bad_sample_fraction', ...
    'median_block_nrmse', ...
    'median_global_nrmse', ...
    'median_bad_block_fraction', ...
    'median_abs_slope_minus_one', ...
    'median_max_shift', ...
    'ridge_dispersion', ...
    'ridge_dispersion_p90', ...
    'ridge_dispersion_max', ...
    'consensus_sharpness', ...
    'active_left', ...
    'active_right', ...
    'max_uncontrolled_active', ...
    'anchor_span_active', ...
    'n_consensus_ridges', ...
    'ridge_details'});

%% Select candidate pair

if cohort_geometry_enable

    [selected_idx, frontier_mask] = ...
        signalalign.select_anchor_pair_by_cohort_geometry( ...
            pair_details);

    pair_details.cohort_geometry_frontier = frontier_mask;
    pair_details.selected = false(height(pair_details), 1);
    pair_details.selected(selected_idx) = true;

    sort_key = double(pair_details.selected);
    pair_details.selection_sort_key = sort_key;

    pair_details = sortrows( ...
        pair_details, ...
        {'selection_sort_key', ...
         'cohort_geometry_frontier', ...
         'bad_sample_fraction', ...
         'max_uncontrolled_active', ...
         'ridge_dispersion_p90', ...
         'ridge_dispersion'}, ...
        {'descend', ...
         'descend', ...
         'ascend', ...
         'ascend', ...
         'ascend', ...
         'ascend'});

    pair_details.selection_sort_key = [];

else

    pair_details.cohort_geometry_frontier = false(height(pair_details), 1);
    pair_details.selected = false(height(pair_details), 1);

    if anchor_consensus_enable && anchor_consensus_use_in_sorting

        pair_details = sortrows(pair_details, ...
            {'bad_sample_fraction', ...
             'pair_match_fraction', ...
             'median_block_nrmse', ...
             'median_bad_block_fraction', ...
             'median_abs_slope_minus_one', ...
             'median_max_shift', ...
             'anchor_separation'}, ...
            {'ascend', ...
             'descend', ...
             'ascend', ...
             'ascend', ...
             'ascend', ...
             'ascend', ...
             'descend'});

    else

        pair_details = sortrows(pair_details, ...
            {'bad_sample_fraction', ...
             'median_block_nrmse', ...
             'median_bad_block_fraction', ...
             'median_abs_slope_minus_one', ...
             'median_max_shift', ...
             'anchor_separation'}, ...
            {'ascend', ...
             'ascend', ...
             'ascend', ...
             'ascend', ...
             'ascend', ...
             'descend'});

    end

    pair_details.selected(1) = true;

end

%% Best pair

best_pair = struct();

best_pair.ref_early = pair_details.ref_early(1);
best_pair.ref_late = pair_details.ref_late(1);
best_pair.anchor_separation = pair_details.anchor_separation(1);

best_pair.early_match_fraction = pair_details.early_match_fraction(1);
best_pair.late_match_fraction = pair_details.late_match_fraction(1);
best_pair.pair_match_fraction = pair_details.pair_match_fraction(1);

best_pair.bad_sample_fraction = pair_details.bad_sample_fraction(1);
best_pair.median_block_nrmse = pair_details.median_block_nrmse(1);
best_pair.median_global_nrmse = pair_details.median_global_nrmse(1);
best_pair.median_bad_block_fraction = pair_details.median_bad_block_fraction(1);
best_pair.median_abs_slope_minus_one = pair_details.median_abs_slope_minus_one(1);
best_pair.median_max_shift = pair_details.median_max_shift(1);

best_pair.ridge_dispersion = pair_details.ridge_dispersion(1);
best_pair.ridge_dispersion_p90 = pair_details.ridge_dispersion_p90(1);
best_pair.ridge_dispersion_max = pair_details.ridge_dispersion_max(1);
best_pair.consensus_sharpness = pair_details.consensus_sharpness(1);
best_pair.active_left = pair_details.active_left(1);
best_pair.active_right = pair_details.active_right(1);
best_pair.max_uncontrolled_active = ...
    pair_details.max_uncontrolled_active(1);
best_pair.anchor_span_active = pair_details.anchor_span_active(1);
best_pair.n_consensus_ridges = pair_details.n_consensus_ridges(1);
best_pair.selection_method = selection_method;

end