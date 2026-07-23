function [w_best, y_best, best, candidate_details]  = search_sample_anchors_fixed_ref_adaptive( ...
    ref_y, ...
    y, ...
    t_index, ...
    nTime, ...
    fixed_ref_early, ...
    fixed_ref_late, ...
    sample_early_candidates, ...
    sample_late_candidates, ...
    slope_band, ...
    anchor_opts, ...
    geom_opts, ...
    ref_peak_table)
%SEARCH_SAMPLE_ANCHORS_FIXED_REF_ADAPTIVE Select one sample affine prewarp.
%
% [w_best, y_best, best, candidate_details] = ...
%     signalalign.search_sample_anchors_fixed_ref_adaptive( ...
%         ref_y, y, t_index, nTime, ...
%         fixed_ref_early, fixed_ref_late, ...
%         sample_early_candidates, sample_late_candidates, ...
%         slope_band, anchor_opts, geom_opts, ref_peak_table)
%
% searches and selects the affine prewarp for one non-reference sample using
% fixed reference anchors and candidate sample anchors.
%
% Candidate early/late anchor pairs in the sample define affine warps that
% map sample anchor locations onto the fixed reference-anchor locations.
% Each candidate warp is evaluated using global and blockwise alignment
% metrics, geometric diagnostics and, depending on the configuration, soft
% penalties, identity safety and rescue strategies.
%
% This function belongs to the Stage-1 affine prewarp initialization layer
% of SignalAlign. It provides the global initialization that is later passed
% to NPTW. It does not perform local non-parametric refinement and does not
% use the NPTW regularization parameter lambda2.
%
% The main selection steps are:
%
%   1. include the identity warp as a baseline candidate
%   2. generate affine candidates from sample early/late anchor pairs
%   3. evaluate alignment quality and geometric plausibility
%   4. apply legacy hierarchical selection
%   5. optionally apply identity safety
%   6. optionally apply soft-penalty selection
%   7. optionally apply rescue search when a poor identity solution is found
%
% Inputs:
%   ref_y                   - Reference signal.
%
%   y                       - Sample signal to prewarp.
%
%   t_index                 - Internal signal index grid.
%
%   nTime                   - Number of time/index points in the signal.
%
%   fixed_ref_early         - Early fixed anchor location in the reference.
%
%   fixed_ref_late          - Late fixed anchor location in the reference.
%
%   sample_early_candidates - Candidate early-anchor locations in the
%                             sample.
%
%   sample_late_candidates  - Candidate late-anchor locations in the sample.
%
%   slope_band              - Robust affine-slope band estimated from
%                             training samples.
%
%   anchor_opts             - Anchor-selection configuration structure.
%
%   geom_opts               - Geometry and affine-prewarp configuration
%                             structure.
%
%   ref_peak_table          - Optional reference peak table used by rescue
%                             searches.
%
% Outputs:
%   w_best            - Selected affine warp for the sample.
%
%   y_best            - Sample signal after applying the selected affine
%                       prewarp.
%
%   best              - Structure with the selected candidate metrics,
%                       selection flags and diagnostic information.
%
%   candidate_details - Structure containing all evaluated candidates,
%                       their warps, aligned signals and selected indices.
%
% Notes:
%   In soft-selection mode, candidates outside the robust slope band or
%   maximum-shift range may still be scored instead of being strictly
%   excluded. Conservative activation rules determine whether the soft
%   candidate replaces the legacy-selected candidate.
%
%   The final accepted affine prewarp remains a global initialization. Any
%   subsequent local refinement is handled by signalalign.runNPTWStage.
%
% See also:
%   signalalign.runAffinePrewarpStage,
%   signalalign.search_sample_anchors_fixed_ref_absolute_only,
%   signalalign.apply_inverse_warp,
%   signalalign.compute_warp_diagnostics,
%   signalalign.runNPTWStage

if nargin < 12
    ref_peak_table = table();
end

all_candidates = table();
candidate_warps = {};
candidate_aligned = {};

counter = 0;

%% Candidate 0: identity warp

w_id = t_index;
y_id = y;

wd_id = signalalign.compute_warp_diagnostics(w_id, t_index);

global_corr = signalalign.local_corr(ref_y, y_id);
global_nrmse = signalalign.local_nrmse_zscore(ref_y, y_id);

[median_block_nrmse, bad_block_fraction, n_bad_blocks] = ...
    signalalign.blockwise_nrmse_summary( ...
    ref_y, ...
    y_id, ...
    geom_opts.n_eval_blocks, ...
    geom_opts.bad_block_nrmse_threshold);

identity_max_nrmse = signalalign.get_option_with_default( ...
    geom_opts, ...
    'identity_candidate_max_global_nrmse', ...
    inf);

identity_min_corr = signalalign.get_option_with_default( ...
    geom_opts, ...
    'identity_candidate_min_global_corr', ...
    -inf);

identity_max_block = signalalign.get_option_with_default( ...
    geom_opts, ...
    'identity_candidate_max_block_nrmse', ...
    inf);

identity_passed_filters = ...
    bad_block_fraction <= geom_opts.max_bad_block_fraction && ...
    global_nrmse <= identity_max_nrmse && ...
    global_corr >= identity_min_corr && ...
    median_block_nrmse <= identity_max_block;

counter = counter + 1;

new_row = table( ...
    NaN, ...
    NaN, ...
    fixed_ref_early, ...
    fixed_ref_late, ...
    1, ...
    0, ...
    global_corr, ...
    global_nrmse, ...
    median_block_nrmse, ...
    bad_block_fraction, ...
    n_bad_blocks, ...
    wd_id.max_shift, ...
    "identity", ...
    identity_passed_filters, ...
    'VariableNames', { ...
    'sample_early', ...
    'sample_late', ...
    'ref_early', ...
    'ref_late', ...
    'affine_slope', ...
    'affine_intercept', ...
    'global_corr', ...
    'global_nrmse', ...
    'median_block_nrmse', ...
    'bad_block_fraction', ...
    'n_bad_blocks', ...
    'max_shift', ...
    'search_mode', ...
    'passed_filters'});

all_candidates = [all_candidates; new_row];
candidate_warps{counter, 1} = w_id;
candidate_aligned{counter, 1} = y_id;

%% Define adaptive search modes

search_modes = struct([]);

soft_selection_enable = isfield(geom_opts, 'soft_selection_enable') && ...
    geom_opts.soft_selection_enable;

soft_generate_absolute_band_only = soft_selection_enable && ...
    isfield(geom_opts, 'soft_generate_absolute_band_only') && ...
    geom_opts.soft_generate_absolute_band_only;

if soft_generate_absolute_band_only

    search_modes(1).name = "soft_absolute_band";
    search_modes(1).low = geom_opts.min_affine_slope_absolute;
    search_modes(1).high = geom_opts.max_affine_slope_absolute;
    search_modes(1).max_shift_fraction = geom_opts.max_anchor_shift_fraction;

else

    search_modes(1).name = "global_slope_band";
    search_modes(1).low = slope_band.low;
    search_modes(1).high = slope_band.high;
    search_modes(1).max_shift_fraction = geom_opts.max_anchor_shift_fraction;

    relaxed_width = 1.5 * (slope_band.high - slope_band.low);

    if ~isfinite(relaxed_width) || relaxed_width <= 0
        relaxed_width = 0.5;
    end

    search_modes(2).name = "relaxed_slope_band";
    search_modes(2).low = max( ...
        geom_opts.min_affine_slope_absolute, ...
        slope_band.median - relaxed_width / 2);
    search_modes(2).high = min( ...
        geom_opts.max_affine_slope_absolute, ...
        slope_band.median + relaxed_width / 2);
    search_modes(2).max_shift_fraction = geom_opts.max_anchor_shift_fraction;

    search_modes(3).name = "absolute_slope_band";
    search_modes(3).low = geom_opts.min_affine_slope_absolute;
    search_modes(3).high = geom_opts.max_affine_slope_absolute;
    search_modes(3).max_shift_fraction = geom_opts.max_anchor_shift_fraction;

end

%% Generate affine candidates

n_before_slope = 0;

for imode = 1:numel(search_modes)

    mode_name = search_modes(imode).name;
    slope_low = search_modes(imode).low;
    slope_high = search_modes(imode).high;
    max_shift_allowed = search_modes(imode).max_shift_fraction * nTime;

    for c = 1:numel(sample_early_candidates)

        sample_early = sample_early_candidates(c);

        for d = 1:numel(sample_late_candidates)

            sample_late = sample_late_candidates(d);

            if sample_late <= sample_early
                continue
            end

            affine_slope = (fixed_ref_late - fixed_ref_early) / ...
                (sample_late - sample_early);

            affine_intercept = fixed_ref_early - affine_slope * sample_early;

            if affine_slope < geom_opts.min_affine_slope_absolute || ...
                    affine_slope > geom_opts.max_affine_slope_absolute
                continue
            end

            n_before_slope = n_before_slope + 1;

            slope_outside_this_mode = affine_slope < slope_low || affine_slope > slope_high;

            if slope_outside_this_mode && ~soft_selection_enable
                continue
            end

            w0 = affine_slope * t_index + affine_intercept;
            w0 = min(max(w0, 1), nTime);
            w0 = signalalign.enforce_monotone_warp(w0, anchor_opts.min_warp_slope);

            wd = signalalign.compute_warp_diagnostics(w0, t_index);

            max_shift_outside_this_mode = wd.max_shift > max_shift_allowed;

            if max_shift_outside_this_mode && ~soft_selection_enable
                continue
            end

            y_aligned = signalalign.apply_inverse_warp(y, w0, nTime);

            global_corr = signalalign.local_corr(ref_y, y_aligned);
            global_nrmse = signalalign.local_nrmse_zscore(ref_y, y_aligned);

            [median_block_nrmse, bad_block_fraction, n_bad_blocks] = ...
                signalalign.blockwise_nrmse_summary( ...
                ref_y, ...
                y_aligned, ...
                geom_opts.n_eval_blocks, ...
                geom_opts.bad_block_nrmse_threshold);

            if ~isfinite(median_block_nrmse)
                continue
            end

            passed_filters = ...
                bad_block_fraction <= geom_opts.max_bad_block_fraction;

            counter = counter + 1;

            new_row = table( ...
                sample_early, ...
                sample_late, ...
                fixed_ref_early, ...
                fixed_ref_late, ...
                affine_slope, ...
                affine_intercept, ...
                global_corr, ...
                global_nrmse, ...
                median_block_nrmse, ...
                bad_block_fraction, ...
                n_bad_blocks, ...
                wd.max_shift, ...
                mode_name, ...
                passed_filters, ...
                'VariableNames', { ...
                'sample_early', ...
                'sample_late', ...
                'ref_early', ...
                'ref_late', ...
                'affine_slope', ...
                'affine_intercept', ...
                'global_corr', ...
                'global_nrmse', ...
                'median_block_nrmse', ...
                'bad_block_fraction', ...
                'n_bad_blocks', ...
                'max_shift', ...
                'search_mode', ...
                'passed_filters'});

            all_candidates = [all_candidates; new_row];
            candidate_warps{counter, 1} = w0;
            candidate_aligned{counter, 1} = y_aligned;

        end
    end
end

if isempty(all_candidates)
    error('No candidates found.');
end

%% Candidate annotation for soft selection

idx_identity = find(all_candidates.search_mode == "identity", 1);

if isempty(idx_identity)
    idx_identity = 1;
end

id_global_nrmse = all_candidates.global_nrmse(idx_identity);
id_global_corr = all_candidates.global_corr(idx_identity);
id_block_nrmse = all_candidates.median_block_nrmse(idx_identity);

soft_max_shift_allowed = geom_opts.max_anchor_shift_fraction * nTime;

warning_slope_band = false(height(all_candidates), 1);
warning_max_shift = false(height(all_candidates), 1);
warning_bad_blocks = false(height(all_candidates), 1);
warning_worse_than_identity = false(height(all_candidates), 1);

for i = 1:height(all_candidates)

    if all_candidates.search_mode(i) ~= "identity"
        warning_slope_band(i) = ...
            all_candidates.affine_slope(i) < slope_band.low || ...
            all_candidates.affine_slope(i) > slope_band.high;
    end

    warning_max_shift(i) = all_candidates.max_shift(i) > soft_max_shift_allowed;
    warning_bad_blocks(i) = ...
        all_candidates.bad_block_fraction(i) > geom_opts.max_bad_block_fraction;

    warning_worse_than_identity(i) = ...
        isfinite(id_global_nrmse) && ...
        isfinite(all_candidates.global_nrmse(i)) && ...
        all_candidates.global_nrmse(i) > id_global_nrmse && ...
        isfinite(id_global_corr) && ...
        isfinite(all_candidates.global_corr(i)) && ...
        all_candidates.global_corr(i) < id_global_corr;

end

all_candidates.warning_slope_band = warning_slope_band;
all_candidates.warning_max_shift = warning_max_shift;
all_candidates.warning_bad_blocks = warning_bad_blocks;
all_candidates.warning_worse_than_identity = warning_worse_than_identity;
all_candidates.original_idx = (1:height(all_candidates))';

%% Legacy hierarchical selection

acceptable = all_candidates.passed_filters;

if any(acceptable)

    cand = all_candidates(acceptable, :);
    idx_map = find(acceptable);
    selected_by = "adaptive_acceptable";

else

    cand = all_candidates;
    idx_map = (1:height(all_candidates))';
    selected_by = "adaptive_fallback";

end

cand.original_idx = idx_map;

mode_priority = zeros(height(cand), 1);

for i = 1:height(cand)

    if cand.search_mode(i) == "identity"
        mode_priority(i) = 1;
    elseif cand.search_mode(i) == "global_slope_band"
        mode_priority(i) = 2;
    elseif cand.search_mode(i) == "relaxed_slope_band"
        mode_priority(i) = 3;
    elseif cand.search_mode(i) == "absolute_slope_band"
        mode_priority(i) = 4;
    elseif cand.search_mode(i) == "soft_absolute_band"
        mode_priority(i) = 5;
    else
        mode_priority(i) = 9;
    end

end

cand.mode_priority = mode_priority;

cand = sortrows(cand, ...
    {'median_block_nrmse', ...
    'n_bad_blocks', ...
    'global_nrmse', ...
    'max_shift', ...
    'mode_priority'}, ...
    {'ascend', ...
    'ascend', ...
    'ascend', ...
    'ascend', ...
    'ascend'});

idx_legacy = cand.original_idx(1);

%% Legacy identity safety override

legacy_identity_override_used = false;

if isfield(geom_opts, 'identity_safety_enable') && geom_opts.identity_safety_enable

    if ~isempty(idx_identity)

        selected_global_nrmse = all_candidates.global_nrmse(idx_legacy);
        selected_global_corr = all_candidates.global_corr(idx_legacy);

        nrmse_factor = 1.00;
        corr_drop = 0.00;
        safety_logic = 'either';

        if isfield(geom_opts, 'identity_safety_nrmse_factor')
            nrmse_factor = geom_opts.identity_safety_nrmse_factor;
        end

        if isfield(geom_opts, 'identity_safety_corr_drop')
            corr_drop = geom_opts.identity_safety_corr_drop;
        end

        if isfield(geom_opts, 'identity_safety_logic')
            safety_logic = geom_opts.identity_safety_logic;
        end

        worse_than_identity_nrmse = ...
            isfinite(id_global_nrmse) && ...
            isfinite(selected_global_nrmse) && ...
            selected_global_nrmse > nrmse_factor * id_global_nrmse;

        worse_than_identity_corr = ...
            isfinite(id_global_corr) && ...
            isfinite(selected_global_corr) && ...
            selected_global_corr < id_global_corr - corr_drop;

        switch lower(safety_logic)

            case 'either'
                use_identity = worse_than_identity_nrmse || worse_than_identity_corr;

            case 'both'
                use_identity = worse_than_identity_nrmse && worse_than_identity_corr;

            otherwise
                error('Unknown geom_opts.identity_safety_logic. Use either or both.');

        end

        identity_block_threshold = inf;
        identity_global_nrmse_threshold = inf;
        identity_global_corr_threshold = -inf;

        if isfield(geom_opts, 'identity_safety_max_block_nrmse')
            identity_block_threshold = geom_opts.identity_safety_max_block_nrmse;
        end

        if isfield(geom_opts, 'identity_safety_max_global_nrmse')
            identity_global_nrmse_threshold = ...
                geom_opts.identity_safety_max_global_nrmse;
        end

        if isfield(geom_opts, 'identity_safety_min_global_corr')
            identity_global_corr_threshold = ...
                geom_opts.identity_safety_min_global_corr;
        end

        identity_block_ok = ...
            isfinite(id_block_nrmse) && ...
            id_block_nrmse <= identity_block_threshold;

        identity_global_nrmse_ok = ...
            isfinite(id_global_nrmse) && ...
            id_global_nrmse <= identity_global_nrmse_threshold;

        identity_global_corr_ok = ...
            isfinite(id_global_corr) && ...
            id_global_corr >= identity_global_corr_threshold;

        identity_absolute_ok = ...
            identity_block_ok && ...
            identity_global_nrmse_ok && ...
            identity_global_corr_ok;

        if use_identity && identity_absolute_ok
            idx_legacy = idx_identity;
            legacy_identity_override_used = true;
        end

    end
end

%% Soft-penalty selection

idx_soft = idx_legacy;
soft_score = nan(height(all_candidates), 1);

soft_selection_enable = isfield(geom_opts, 'soft_selection_enable') && ...
    geom_opts.soft_selection_enable;

if soft_selection_enable

    w_block = signalalign.get_option_with_default(geom_opts, 'soft_weight_block_nrmse', 1.00);
    w_global = signalalign.get_option_with_default(geom_opts, 'soft_weight_global_nrmse', 0.35);
    p_slope = signalalign.get_option_with_default(geom_opts, 'soft_penalty_slope_band', 0.10);
    p_shift = signalalign.get_option_with_default(geom_opts, 'soft_penalty_max_shift', 0.10);
    p_bad = signalalign.get_option_with_default(geom_opts, 'soft_penalty_bad_blocks', 0.25);
    p_id = signalalign.get_option_with_default(geom_opts, 'soft_penalty_worse_than_identity', 0.25);

    soft_score = ...
        w_block * all_candidates.median_block_nrmse + ...
        w_global * all_candidates.global_nrmse;

    soft_score = soft_score + p_slope * double(warning_slope_band);
    soft_score = soft_score + p_shift * double(warning_max_shift);
    soft_score = soft_score + p_bad * all_candidates.bad_block_fraction;
    soft_score = soft_score + p_id * double(warning_worse_than_identity);

    % Identity is allowed to compete, but it should not win merely because
    % the affine candidates carry small warning penalties.
    soft_score(idx_identity) = ...
        w_block * all_candidates.median_block_nrmse(idx_identity) + ...
        w_global * all_candidates.global_nrmse(idx_identity);

    all_candidates.soft_score = soft_score;

    cand_soft = all_candidates(isfinite(all_candidates.soft_score), :);

    if ~isempty(cand_soft)
        cand_soft = sortrows(cand_soft, ...
            {'soft_score', 'global_nrmse', 'median_block_nrmse', 'max_shift'}, ...
            {'ascend', 'ascend', 'ascend', 'ascend'});
        idx_soft = cand_soft.original_idx(1);
    end

else

    all_candidates.soft_score = soft_score;

end

%% Conservative activation of the soft candidate

idx_best = idx_legacy;
soft_activation_used = false;
soft_rejected_by_conservative_gate = false;

if soft_selection_enable && idx_soft ~= idx_legacy

    legacy_global_nrmse = all_candidates.global_nrmse(idx_legacy);
    legacy_global_corr = all_candidates.global_corr(idx_legacy);
    legacy_block_nrmse = all_candidates.median_block_nrmse(idx_legacy);

    soft_global_nrmse = all_candidates.global_nrmse(idx_soft);
    soft_global_corr = all_candidates.global_corr(idx_soft);
    soft_block_nrmse = all_candidates.median_block_nrmse(idx_soft);

    accept_nrmse_id = signalalign.get_option_with_default( ...
        geom_opts, 'soft_accept_nrmse_factor_vs_identity', 0.98);
    accept_corr_id = signalalign.get_option_with_default( ...
        geom_opts, 'soft_accept_corr_gain_vs_identity', 0.005);
    accept_block_id = signalalign.get_option_with_default( ...
        geom_opts, 'soft_accept_block_factor_vs_identity', 0.90);

    accept_nrmse_legacy = signalalign.get_option_with_default( ...
        geom_opts, 'soft_accept_nrmse_factor_vs_legacy', 0.98);
    accept_corr_legacy = signalalign.get_option_with_default( ...
        geom_opts, 'soft_accept_corr_gain_vs_legacy', 0.005);
    accept_block_legacy = signalalign.get_option_with_default( ...
        geom_opts, 'soft_accept_block_factor_vs_legacy', 0.90);

    improves_identity = ...
        (isfinite(soft_global_nrmse) && isfinite(id_global_nrmse) && ...
        soft_global_nrmse < accept_nrmse_id * id_global_nrmse) || ...
        (isfinite(soft_global_corr) && isfinite(id_global_corr) && ...
        soft_global_corr > id_global_corr + accept_corr_id) || ...
        (isfinite(soft_block_nrmse) && isfinite(id_block_nrmse) && ...
        soft_block_nrmse < accept_block_id * id_block_nrmse);

    improves_legacy = ...
        (isfinite(soft_global_nrmse) && isfinite(legacy_global_nrmse) && ...
        soft_global_nrmse < accept_nrmse_legacy * legacy_global_nrmse) || ...
        (isfinite(soft_global_corr) && isfinite(legacy_global_corr) && ...
        soft_global_corr > legacy_global_corr + accept_corr_legacy) || ...
        (isfinite(soft_block_nrmse) && isfinite(legacy_block_nrmse) && ...
        soft_block_nrmse < accept_block_legacy * legacy_block_nrmse);

    if improves_identity || improves_legacy
        idx_best = idx_soft;
        soft_activation_used = true;
    else
        soft_rejected_by_conservative_gate = true;
    end

end

identity_override_used = legacy_identity_override_used && idx_best == idx_identity;

%% Diagnostic rescue search using auxiliary reference anchor pool

rescue_attempted = false;
rescue_found = false;
rescue_apply = false;

rescue_best_idx = NaN;
rescue_best_ref_late = NaN;
rescue_best_corr = NaN;
rescue_best_nrmse = NaN;
rescue_best_block_nrmse = NaN;
rescue_best_slope = NaN;
rescue_best_intercept = NaN;
rescue_best_max_shift = NaN;
rescue_best_sample_early = NaN;
rescue_best_sample_late = NaN;

% Legacy early-rescue diagnostic fields
early_rescue_attempted = false;
early_rescue_found = false;
early_rescue_best_corr = NaN;
early_rescue_best_nrmse = NaN;
early_rescue_best_ref_early = NaN;
early_rescue_best_sample_early = NaN;

rescue_enable = signalalign.get_option_with_default( ...
    geom_opts, ...
    'rescue_enable', ...
    false);

if rescue_enable && ~isempty(ref_peak_table)

    current_corr = all_candidates.global_corr(idx_best);
    current_nrmse = all_candidates.global_nrmse(idx_best);
    current_mode = all_candidates.search_mode(idx_best);

    bad_corr_thr = signalalign.get_option_with_default( ...
        geom_opts, ...
        'rescue_bad_identity_corr_threshold', ...
        0.80);

    bad_nrmse_thr = signalalign.get_option_with_default( ...
        geom_opts, ...
        'rescue_bad_identity_nrmse_threshold', ...
        0.60);

    bad_identity = ...
        current_mode == "identity" && ...
        (current_corr < bad_corr_thr || current_nrmse > bad_nrmse_thr);

    if bad_identity

        rescue_attempted = true;
        early_rescue_attempted = true;

        ref_late_aux = signalalign.get_reference_rescue_late_candidates( ...
            ref_peak_table, ...
            fixed_ref_early, ...
            fixed_ref_late, ...
            nTime, ...
            geom_opts);

        ref_early_aux = signalalign.get_reference_rescue_early_candidates( ...
            ref_peak_table, ...
            fixed_ref_early, ...
            fixed_ref_late, ...
            nTime, ...
            geom_opts);

        ref_early_pool = [fixed_ref_early; ref_early_aux(:)];
        ref_late_pool  = [fixed_ref_late;  ref_late_aux(:)];

        rescue_rows = table();

        for ie = 1:numel(ref_early_pool)

            fixed_ref_early_rescue = ref_early_pool(ie);

            for il = 1:numel(ref_late_pool)

                fixed_ref_late_rescue = ref_late_pool(il);

                if fixed_ref_late_rescue <= fixed_ref_early_rescue
                    continue;
                end

                % Skip the original fixed-fixed pair; it has already been
                % evaluated in the normal affine search.
                if fixed_ref_early_rescue == fixed_ref_early && ...
                        fixed_ref_late_rescue == fixed_ref_late
                    continue;
                end

                for c = 1:numel(sample_early_candidates)

                    sample_early = sample_early_candidates(c);

                    for d = 1:numel(sample_late_candidates)

                        sample_late = sample_late_candidates(d);

                        if sample_late <= sample_early
                            continue;
                        end

                        affine_slope = ...
                            (fixed_ref_late_rescue - fixed_ref_early_rescue) / ...
                            (sample_late - sample_early);

                        affine_intercept = ...
                            fixed_ref_early_rescue - affine_slope * sample_early;

                        if affine_slope < geom_opts.min_affine_slope_absolute || ...
                                affine_slope > geom_opts.max_affine_slope_absolute
                            continue;
                        end

                        w0 = affine_slope * t_index + affine_intercept;
                        w0 = min(max(w0, 1), nTime);
                        w0 = signalalign.enforce_monotone_warp( ...
                            w0, ...
                            anchor_opts.min_warp_slope);

                        wd = signalalign.compute_warp_diagnostics(w0, t_index);

                        y_aligned = signalalign.apply_inverse_warp(y, w0, nTime);

                        global_corr_r = signalalign.local_corr(ref_y, y_aligned);
                        global_nrmse_r = signalalign.local_nrmse_zscore(ref_y, y_aligned);

                        [block_nrmse_r, bad_block_fraction_r, n_bad_blocks_r] = ...
                            signalalign.blockwise_nrmse_summary( ...
                            ref_y, ...
                            y_aligned, ...
                            geom_opts.n_eval_blocks, ...
                            geom_opts.bad_block_nrmse_threshold);

                        if ~isfinite(global_corr_r) || ...
                                ~isfinite(global_nrmse_r) || ...
                                ~isfinite(block_nrmse_r)
                            continue;
                        end

                        if bad_block_fraction_r > geom_opts.max_bad_block_fraction
                            continue;
                        end

                        % Append rescue candidate to the main candidate
                        % list so idx_best remains a valid all_candidates
                        % index if rescue is applied.
                        rescue_idx = height(all_candidates) + 1;

                        rescue_candidate = all_candidates(1, :);

                        rescue_candidate.sample_early = sample_early;
                        rescue_candidate.sample_late = sample_late;
                        rescue_candidate.ref_early = fixed_ref_early_rescue;
                        rescue_candidate.ref_late = fixed_ref_late_rescue;
                        rescue_candidate.affine_slope = affine_slope;
                        rescue_candidate.affine_intercept = affine_intercept;
                        rescue_candidate.global_corr = global_corr_r;
                        rescue_candidate.global_nrmse = global_nrmse_r;
                        rescue_candidate.median_block_nrmse = block_nrmse_r;
                        rescue_candidate.bad_block_fraction = bad_block_fraction_r;
                        rescue_candidate.n_bad_blocks = n_bad_blocks_r;
                        rescue_candidate.max_shift = wd.max_shift;
                        rescue_candidate.search_mode = "rescue_pool";
                        rescue_candidate.passed_filters = true;

                        if ismember('warning_slope_band', all_candidates.Properties.VariableNames)
                            rescue_candidate.warning_slope_band = false;
                        end

                        if ismember('warning_max_shift', all_candidates.Properties.VariableNames)
                            rescue_candidate.warning_max_shift = false;
                        end

                        if ismember('warning_bad_blocks', all_candidates.Properties.VariableNames)
                            rescue_candidate.warning_bad_blocks = false;
                        end

                        if ismember('warning_worse_than_identity', all_candidates.Properties.VariableNames)
                            rescue_candidate.warning_worse_than_identity = false;
                        end

                        if ismember('original_idx', all_candidates.Properties.VariableNames)
                            rescue_candidate.original_idx = rescue_idx;
                        end

                        if ismember('soft_score', all_candidates.Properties.VariableNames)
                            rescue_candidate.soft_score = NaN;
                        end

                        all_candidates = [all_candidates; rescue_candidate]; %#ok<AGROW>

                        candidate_warps{rescue_idx,1} = w0; %#ok<AGROW>
                        candidate_aligned{rescue_idx,1} = y_aligned; %#ok<AGROW>

                        rescue_rows = [rescue_rows; table( ...
                            fixed_ref_early_rescue, ...
                            fixed_ref_late_rescue, ...
                            sample_early, ...
                            sample_late, ...
                            affine_slope, ...
                            affine_intercept, ...
                            global_corr_r, ...
                            global_nrmse_r, ...
                            block_nrmse_r, ...
                            bad_block_fraction_r, ...
                            n_bad_blocks_r, ...
                            wd.max_shift, ...
                            rescue_idx, ...
                            'VariableNames', { ...
                            'ref_early_rescue', ...
                            'ref_late_rescue', ...
                            'sample_early', ...
                            'sample_late', ...
                            'affine_slope', ...
                            'affine_intercept', ...
                            'global_corr', ...
                            'global_nrmse', ...
                            'median_block_nrmse', ...
                            'bad_block_fraction', ...
                            'n_bad_blocks', ...
                            'max_shift', ...
                            'rescue_idx'})]; %#ok<AGROW>

                    end
                end
            end
        end

        if ~isempty(rescue_rows)

            rescue_rows = sortrows( ...
                rescue_rows, ...
                {'global_nrmse', 'median_block_nrmse', 'max_shift'}, ...
                {'ascend', 'ascend', 'ascend'});

            rescue_best_row = rescue_rows(1, :);

            rescue_best_idx = rescue_best_row.rescue_idx;
            rescue_best_ref_late = rescue_best_row.ref_late_rescue;
            rescue_best_corr = rescue_best_row.global_corr;
            rescue_best_nrmse = rescue_best_row.global_nrmse;
            rescue_best_block_nrmse = rescue_best_row.median_block_nrmse;
            rescue_best_slope = rescue_best_row.affine_slope;
            rescue_best_intercept = rescue_best_row.affine_intercept;
            rescue_best_max_shift = rescue_best_row.max_shift;
            rescue_best_sample_early = rescue_best_row.sample_early;
            rescue_best_sample_late = rescue_best_row.sample_late;

            early_rescue_found = ...
                rescue_best_row.ref_early_rescue ~= fixed_ref_early;

            early_rescue_best_corr = rescue_best_corr;
            early_rescue_best_nrmse = rescue_best_nrmse;
            early_rescue_best_ref_early = rescue_best_row.ref_early_rescue;
            early_rescue_best_sample_early = rescue_best_sample_early;

            accept_corr_gain = signalalign.get_option_with_default( ...
                geom_opts, ...
                'rescue_accept_corr_gain', ...
                0.05);

            accept_nrmse_factor = signalalign.get_option_with_default( ...
                geom_opts, ...
                'rescue_accept_nrmse_factor', ...
                0.90);

            % Acceptance criterion kept unchanged.
            rescue_found = ...
                rescue_best_corr > current_corr + accept_corr_gain || ...
                rescue_best_nrmse < accept_nrmse_factor * current_nrmse;

            rescue_apply = signalalign.get_option_with_default( ...
                geom_opts, ...
                'rescue_apply', ...
                false);

            if rescue_found && rescue_apply
                idx_best = rescue_best_idx;
            end
        end
    end
end

w_best = candidate_warps{idx_best};
y_best = candidate_aligned{idx_best};

best = struct();

best.rescue_attempted = rescue_attempted;
best.rescue_found = rescue_found;
best.rescue_apply = rescue_apply;

best.rescue_best_ref_late = rescue_best_ref_late;
best.rescue_best_sample_early = rescue_best_sample_early;
best.rescue_best_sample_late = rescue_best_sample_late;

best.rescue_best_corr = rescue_best_corr;
best.rescue_best_nrmse = rescue_best_nrmse;
best.rescue_best_block_nrmse = rescue_best_block_nrmse;

best.rescue_best_slope = rescue_best_slope;
best.rescue_best_intercept = rescue_best_intercept;
best.rescue_best_max_shift = rescue_best_max_shift;
best.sample_early = all_candidates.sample_early(idx_best);
best.sample_late = all_candidates.sample_late(idx_best);
best.ref_early = all_candidates.ref_early(idx_best);
best.ref_late = all_candidates.ref_late(idx_best);

best.affine_slope = all_candidates.affine_slope(idx_best);
best.affine_intercept = all_candidates.affine_intercept(idx_best);

best.global_corr = all_candidates.global_corr(idx_best);
best.global_nrmse = all_candidates.global_nrmse(idx_best);

best.median_block_nrmse = all_candidates.median_block_nrmse(idx_best);
best.bad_block_fraction = all_candidates.bad_block_fraction(idx_best);
best.n_bad_blocks = all_candidates.n_bad_blocks(idx_best);
best.max_shift = all_candidates.max_shift(idx_best);

best.n_candidates_before_slope = n_before_slope;
best.n_candidates_after_slope = height(all_candidates);

best.search_mode = all_candidates.search_mode(idx_best);

if soft_activation_used
    best.selected_by = "soft_penalty_active_" + all_candidates.search_mode(idx_best);
elseif soft_rejected_by_conservative_gate
    if legacy_identity_override_used
        best.selected_by = selected_by + "_identity_safety_override_" + ...
            all_candidates.search_mode(idx_best) + "_soft_rejected";
    else
        best.selected_by = selected_by + "_" + ...
            all_candidates.search_mode(idx_best) + "_soft_rejected";
    end
elseif identity_override_used
    best.selected_by = selected_by + "_identity_safety_override_" + all_candidates.search_mode(idx_best);
else
    best.selected_by = selected_by + "_" + all_candidates.search_mode(idx_best);
end

best.identity_override_used = identity_override_used;
best.soft_activation_used = soft_activation_used;
best.soft_rejected_by_conservative_gate = soft_rejected_by_conservative_gate;
best.idx_legacy = idx_legacy;
best.idx_soft = idx_soft;
best.idx_final = idx_best;

best.selection_compare = table( ...
    idx_legacy, ...
    idx_soft, ...
    idx_best, ...
    all_candidates.search_mode(idx_legacy), ...
    all_candidates.search_mode(idx_soft), ...
    all_candidates.search_mode(idx_best), ...
    all_candidates.global_corr(idx_legacy), ...
    all_candidates.global_corr(idx_soft), ...
    all_candidates.global_corr(idx_best), ...
    all_candidates.global_nrmse(idx_legacy), ...
    all_candidates.global_nrmse(idx_soft), ...
    all_candidates.global_nrmse(idx_best), ...
    all_candidates.median_block_nrmse(idx_legacy), ...
    all_candidates.median_block_nrmse(idx_soft), ...
    all_candidates.median_block_nrmse(idx_best), ...
    all_candidates.max_shift(idx_legacy), ...
    all_candidates.max_shift(idx_soft), ...
    all_candidates.max_shift(idx_best), ...
    legacy_identity_override_used, ...
    soft_activation_used, ...
    soft_rejected_by_conservative_gate, ...
    'VariableNames', { ...
    'legacy_idx', ...
    'soft_idx', ...
    'final_idx', ...
    'legacy_mode', ...
    'soft_mode', ...
    'final_mode', ...
    'legacy_corr', ...
    'soft_corr', ...
    'final_corr', ...
    'legacy_nrmse', ...
    'soft_nrmse', ...
    'final_nrmse', ...
    'legacy_block_nrmse', ...
    'soft_block_nrmse', ...
    'final_block_nrmse', ...
    'legacy_max_shift', ...
    'soft_max_shift', ...
    'final_max_shift', ...
    'legacy_identity_override_used', ...
    'soft_activation_used', ...
    'soft_rejected_by_conservative_gate'});

%% Debug problematic identity selections

debug_identity = signalalign.get_option_with_default( ...
    geom_opts, ...
    'debug', ...
    false);

if debug_identity

    final_is_identity = idx_best == idx_identity;

    poor_identity = ...
        isfinite(id_global_corr) && ...
        isfinite(id_global_nrmse) && ...
        id_global_corr < 0.80;

    if final_is_identity && poor_identity

        fprintf('\n');
        fprintf('====================================================\n');
        fprintf('POOR IDENTITY SELECTED\n');
        fprintf('====================================================\n');

        fprintf('Identity candidate:\n');
        fprintf('  corr        = %.4f\n', id_global_corr);
        fprintf('  nrmse       = %.4f\n', id_global_nrmse);
        fprintf('  block_nrmse = %.4f\n', id_block_nrmse);

        fprintf('\nSelection flags:\n');
        fprintf('  identity_override_used        = %d\n', ...
            identity_override_used);

        fprintf('  soft_activation_used          = %d\n', ...
            soft_activation_used);

        fprintf('  soft_rejected_by_conservative = %d\n', ...
            soft_rejected_by_conservative_gate);

        fprintf('\nSelected by:\n');
        fprintf('  %s\n', string(best.selected_by));

        fprintf('\nSelection compare:\n');
        disp(best.selection_compare);

        fprintf('\nTop candidates by soft score:\n');

        if ismember('soft_score', ...
                all_candidates.Properties.VariableNames)

            Tdebug = sortrows( ...
                all_candidates, ...
                {'soft_score','global_nrmse'}, ...
                {'ascend','ascend'});

            nShow = min(10,height(Tdebug));

            disp(Tdebug( ...
                1:nShow, ...
                {'search_mode', ...
                'sample_early', ...
                'sample_late', ...
                'affine_slope', ...
                'global_corr', ...
                'global_nrmse', ...
                'median_block_nrmse', ...
                'bad_block_fraction', ...
                'max_shift', ...
                'soft_score'}));

        end

        fprintf('====================================================\n');

    end

end

best.all_candidates = all_candidates;
best.candidate_warps = candidate_warps;
best.candidate_aligned = candidate_aligned;

candidate_details = struct();

candidate_details.all_candidates = all_candidates;
candidate_details.candidate_warps = candidate_warps;
candidate_details.candidate_aligned = candidate_aligned;
candidate_details.idx_final = idx_best;
candidate_details.idx_legacy = idx_legacy;
candidate_details.idx_soft = idx_soft;
candidate_details.idx_identity = idx_identity;

end