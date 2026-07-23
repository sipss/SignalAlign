function nptw_model = applyIdentityCompetition( ...
    temp, ...
    nptw_model, ...
    config)
%APPLYIDENTITYCOMPETITION Re-evaluate identity affine prewarps through NPTW.
%
% nptw_model = signalalign.applyIdentityCompetition(temp, nptw_model, config)
% re-evaluates samples whose Stage-1 affine prewarp selection resulted in
% the identity warp.
%
% For each identity-selected sample, the function rebuilds the affine
% candidate pool, selects the top non-identity affine alternatives according
% to their soft score, runs NPTW from each alternative affine initialization
% and compares the resulting final NRMSE against the current identity-based
% result.
%
% If one of the non-identity alternatives produces a lower final NRMSE after
% NPTW refinement, the corresponding aligned signal, fine warp, total warp
% and per-sample diagnostic row replace the identity-based result in
% nptw_model.
%
% This function is a post-NPTW competition step. It does not change λ2
% and does not modify the general NPTW acceptance rule used in
% signalalign.runNPTWStage. It only provides an additional check for samples
% where the affine prewarp stage selected identity.
%
% Inputs:
%   temp       - Temporary structure containing the data and intermediate
%                models needed to rebuild affine candidates:
%                  temp.data
%                  temp.peak_tables
%                  temp.ref_model
%                  temp.slope_model
%                  temp.prewarp_model
%
%   nptw_model - NPTW model returned by signalalign.runNPTWStage. This
%                structure is updated if a non-identity alternative is
%                selected for an identity sample.
%
%   config     - SignalAlign configuration structure. The field
%                config.identity_competition.n_alternatives controls the
%                number of non-identity affine alternatives tested per
%                identity sample.
%
% Output:
%   nptw_model - Updated NPTW model. The field
%                nptw_model.identity_competition is added with a table
%                summarizing the comparison for each identity sample.
%
% Notes:
%   Identity competition is only applied to samples whose affine prewarp
%   search mode was "identity". It is intended as a conservative safeguard
%   against cases where identity was selected during affine initialization
%   but a nearby non-identity affine candidate provides a better starting
%   point for NPTW.
%
% See also:
%   signalalign.runNPTWStage,
%   signalalign.search_sample_anchors_fixed_ref_adaptive,
%   signalalign.runTwoStageAlignment

K = config.identity_competition.n_alternatives;

Dpre = temp.prewarp_model.details;

identity_samples = ...
    Dpre.sample_idx( ...
    Dpre.search_mode == "identity");

fprintf('Identity competition: %d samples\n', ...
    numel(identity_samples));

competition_table = table();

ref_y = temp.ref_model.reference_signal(:);

nTime = size(temp.data.signals,2);
t_index = (1:nTime)';

anchor_opts = config.anchor;
anchor_opts.signal_length = nTime;

for sample_idx = identity_samples(:)'

    fprintf('  Sample %d\n', sample_idx);

    y_raw = temp.data.signals(sample_idx,:)';

    %% Current identity-based result

    identity_row = ...
        nptw_model.details( ...
        nptw_model.details.sample_idx == sample_idx,:);

    identity_nrmse = ...
        identity_row.nrmse_final;

    %% Rebuild affine candidate pool

    [early_candidates, late_candidates] = ...
        signalalign.get_anchor_peak_candidates( ...
            temp.peak_tables{sample_idx}, ...
            anchor_opts);

    [~,~,best_s] = ...
        signalalign.search_sample_anchors_fixed_ref_adaptive( ...
            ref_y, ...
            y_raw, ...
            t_index, ...
            nTime, ...
            temp.ref_model.fixed_ref_early, ...
            temp.ref_model.fixed_ref_late, ...
            early_candidates, ...
            late_candidates, ...
            temp.slope_model.slope_band, ...
            anchor_opts, ...
            config.geometry, ...
            table());

    Tall = best_s.all_candidates;

    Tall = Tall(isfinite(Tall.soft_score),:);

    Tall_nonid = ...
        Tall(Tall.search_mode ~= "identity",:);

    Tall_nonid = ...
        sortrows(Tall_nonid, ...
        'soft_score', ...
        'ascend');

    if isempty(Tall_nonid)

        continue

    end

    Tall_nonid = ...
        Tall_nonid( ...
        1:min(K,height(Tall_nonid)),:);

    %% Evaluate non-identity alternatives through NPTW

    best_alt_nrmse = inf;

    best_alt_rank = NaN;
    best_alt_early = NaN;
    best_alt_late = NaN;

    best_alt_model = [];

    for j = 1:height(Tall_nonid)

        cand = Tall_nonid(j,:);

        w_aff = ...
            cand.affine_slope .* t_index + ...
            cand.affine_intercept;

        y_aff = signalalign.apply_inverse_warp( ...
            y_raw, ...
            w_aff, ...
            nTime);

        prewarp_tmp = struct();

        prewarp_tmp.warps = w_aff(:)';
        prewarp_tmp.prewarped_signals = y_aff(:)';

        ref_tmp = struct();

        ref_tmp.ref_local_idx = -999;
        ref_tmp.reference_signal = ref_y;

        nptw_tmp = ...
            signalalign.runNPTWStage( ...
                y_raw(:)', ...
                prewarp_tmp, ...
                ref_tmp, ...
                nptw_model.lambda2, ...
                config.nptw);

        row = nptw_tmp.details(1,:);

        if row.nrmse_final < best_alt_nrmse

            best_alt_nrmse = row.nrmse_final;

            best_alt_rank = j;
            best_alt_early = cand.sample_early;
            best_alt_late = cand.sample_late;

            best_alt_model = nptw_tmp;

        end

    end

    %% Compare best alternative against current identity result

    selected_source = "identity";

    if best_alt_nrmse < identity_nrmse

        selected_source = ...
            sprintf("alternative_rank%d", ...
            best_alt_rank);

        nptw_model.aligned_signals(sample_idx,:) = ...
            best_alt_model.aligned_signals(1,:);

        nptw_model.fine_warps(sample_idx,:) = ...
            best_alt_model.fine_warps(1,:);

        nptw_model.total_warps(sample_idx,:) = ...
            best_alt_model.total_warps(1,:);

        row = best_alt_model.details(1,:);

        row.sample_idx = sample_idx;

        idx = ...
            nptw_model.details.sample_idx == sample_idx;

        nptw_model.details(idx,:) = row;

    end

    competition_table = ...
        [competition_table;
         table( ...
         sample_idx, ...
         identity_nrmse, ...
         best_alt_nrmse, ...
         best_alt_rank, ...
         best_alt_early, ...
         best_alt_late, ...
         identity_nrmse - best_alt_nrmse, ...
         selected_source, ...
         'VariableNames',{ ...
         'sample_idx', ...
         'identity_nrmse', ...
         'best_alt_nrmse', ...
         'best_alt_rank', ...
         'best_alt_early', ...
         'best_alt_late', ...
         'nrmse_gain', ...
         'selected_source'})];

end

nptw_model.identity_competition = ...
    competition_table;

end