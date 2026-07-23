function [early_candidates, late_candidates, candidate_diag] = ...
    get_anchor_peak_candidates(peak_table, anchor_opts)
%GET_ANCHOR_PEAK_CANDIDATES Select early and late anchor peak candidates.
%
% [early_candidates, late_candidates, candidate_diag] = ...
%     signalalign.get_anchor_peak_candidates(peak_table, anchor_opts)
%
% selects candidate peak locations that can later be evaluated as fixed
% anchor peaks for affine prewarp initialization.
%
% The function receives the detected peak table for one signal and applies
% the candidate-selection policy specified in anchor_opts.candidate_policy.
% It separates candidates into early and late peak sets, but it does not
% select the final anchor pair. Final pair evaluation is performed by later
% reference/anchor-selection routines.
%
% Supported candidate policies:
%
%   "first_last"      - Select candidates from the first and last detected
%                       peaks.
%
%   "prominent_edge" - Select candidates using prominence, peak width,
%                       edge exclusion and early/late positional criteria.
%
% Inputs:
%   peak_table  - Table of detected peaks for one signal, typically returned
%                 by signalalign.detect_peak_table.
%
%   anchor_opts - Anchor-selection configuration structure. It must contain
%                 the number of early and late candidates to retain and may
%                 also contain policy-specific filtering and ranking
%                 settings.
%
% Outputs:
%   early_candidates - Candidate early-anchor peak indices.
%
%   late_candidates  - Candidate late-anchor peak indices.
%
%   candidate_diag   - Diagnostic structure describing the candidate
%                      selection policy and, when available, filtering
%                      counts or intermediate selection information.
%
% Notes:
%   Candidate selection is part of the affine prewarp initialization stage.
%   These candidates provide possible chromatographic landmarks; the final
%   fixed anchors are selected later by evaluating candidate pairs under
%   geometric and alignment-quality constraints.
%
% See also:
%   signalalign.detect_peak_table,
%   signalalign.get_first_last_peak_candidates,
%   signalalign.get_prominent_edge_peak_candidates,
%   signalalign.evaluate_fixed_pairs_bestpair

candidate_diag = struct();

policy = "first_last";

if isfield(anchor_opts, 'candidate_policy')
    policy = string(anchor_opts.candidate_policy);
end

switch policy

    case "first_last"

        [early_candidates, late_candidates] = ...
            signalalign.get_first_last_peak_candidates( ...
                peak_table, ...
                anchor_opts.n_early_peaks, ...
                anchor_opts.n_late_peaks);

        candidate_diag.policy = policy;
        candidate_diag.n_detected_peaks = height(peak_table);

    case "prominent_edge"

        pool_early = [];
        pool_late  = [];

        if isfield(anchor_opts, 'candidate_pool_size_early')
            pool_early = anchor_opts.candidate_pool_size_early;
        end

        if isfield(anchor_opts, 'candidate_pool_size_late')
            pool_late = anchor_opts.candidate_pool_size_late;
        end

        [early_candidates, late_candidates, candidate_diag] = ...
            signalalign.get_prominent_edge_peak_candidates( ...
                peak_table, ...
                anchor_opts.n_early_peaks, ...
                anchor_opts.n_late_peaks, ...
                pool_early, ...
                pool_late, ...
                anchor_opts);

        candidate_diag.policy = policy;

    otherwise

        error('Unknown anchor candidate policy: %s', policy);

end

end