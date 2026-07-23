function ref_model = selectReferenceAndFixedAnchors( ...
    signals, peak_tables, ref_candidates, axis_index, geometry_config, anchor_config)
%SELECTREFERENCEANDFIXEDANCHORS Select the final reference and fixed anchors.
%
% ref_model = signalalign.selectReferenceAndFixedAnchors( ...
%     signals, peak_tables, ref_candidates, axis_index, ...
%     geometry_config, anchor_config)
%
% selects the final reference signal and the fixed reference-anchor peaks
% used by the affine prewarp initialization stage of SignalAlign.
%
% This function is a high-level wrapper around the current stable
% reference/anchor selection logic. It combines the candidate reference set,
% detected peak tables and training samples to identify:
%
%   1. the final reference signal
%   2. the early fixed reference anchor
%   3. the late fixed reference anchor
%
% The selected fixed anchors are later used to constrain affine prewarping.
% This function does not compute affine warps and does not perform NPTW
% refinement.
%
% Inputs:
%   signals         - Signal matrix, with one signal per row.
%
%   peak_tables     - Cell array of detected peak tables, one per signal.
%
%   ref_candidates  - Structure returned by
%                     signalalign.selectReferenceCandidates. It must contain
%                     candidate reference indices and training sample
%                     indices.
%
%   axis_index      - Internal signal index grid used for anchor and warp
%                     calculations.
%
%   geometry_config - Geometry and affine-prewarp configuration structure.
%
%   anchor_config   - Anchor-selection configuration structure.
%
% Output:
%   ref_model       - Structure containing the selected reference signal,
%                     fixed reference anchors, reference-selection summary
%                     and evaluated anchor-pair details.
%
% Notes:
%   The selected anchors are stored both as internal peak locations and as
%   axis/index values:
%
%     fixed_ref_early       internal early-anchor location
%     fixed_ref_late        internal late-anchor location
%     fixed_ref_early_axis  early-anchor axis/index value
%     fixed_ref_late_axis   late-anchor axis/index value
%
%   The distinction is kept for compatibility with downstream affine
%   prewarp and plotting functions.
%
% See also:
%   signalalign.selectReferenceCandidates,
%   signalalign.select_reference_and_fixed_anchors_bestpair,
%   signalalign.evaluate_fixed_pairs_bestpair,
%   signalalign.runAffinePrewarpStage

nTime = size(signals,2);

%% Anchor configuration for reference-anchor selection

anchor_config_ref = anchor_config;
%anchor_config_ref.n_early_peaks = 4;
%anchor_config_ref.n_late_peaks  = 4;

%% Select reference signal and fixed reference anchors

[ref_local_idx, fixed_ref_early, fixed_ref_late, ref_summary, pair_details_all] = ...
    signalalign.select_reference_and_fixed_anchors_bestpair( ...
        signals, ...
        peak_tables, ...
        ref_candidates.candidate_ref_idx, ...
        ref_candidates.training_idx, ...
        axis_index, ...
        nTime, ...
        anchor_config_ref, ...
        geometry_config);

%% Convert selected anchors to internal peak locations

Tref = peak_tables{ref_local_idx};

[~,iEarly] = min(abs(Tref.idx - fixed_ref_early));
[~,iLate]  = min(abs(Tref.idx - fixed_ref_late));

fixed_ref_early_axis = fixed_ref_early;
fixed_ref_late_axis  = fixed_ref_late;

fixed_ref_early = Tref.loc(iEarly);
fixed_ref_late  = Tref.loc(iLate);

%% Build output structure

ref_model = struct();

ref_model.ref_local_idx = ref_local_idx;
ref_model.fixed_ref_early = fixed_ref_early;
ref_model.fixed_ref_late = fixed_ref_late;
ref_model.fixed_ref_early_axis = fixed_ref_early_axis;
ref_model.fixed_ref_late_axis  = fixed_ref_late_axis;
ref_model.ref_summary = ref_summary;
ref_model.pair_details_all = pair_details_all;
ref_model.reference_signal = signals(ref_local_idx,:)';

ref_model.anchor_pair_selection_method = string( ...
    signalalign.get_option_with_default( ...
        geometry_config, ...
        'reference_anchor_pair_selection_method', ...
        "cohort_geometry"));

end