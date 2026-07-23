function [early_candidates, late_candidates] = ...
    get_first_last_peak_candidates(peak_table, n_early, n_late)
%GET_FIRST_LAST_PEAK_CANDIDATES Select early and late peak candidates.
%
% [early_candidates, late_candidates] = ...
%     signalalign.get_first_last_peak_candidates(peak_table, n_early, n_late)
%
% selects candidate anchor peaks using a simple first/last peak policy.
%
% The function takes the first n_early detected peaks as early-anchor
% candidates and the last n_late detected peaks as late-anchor candidates.
% Late candidates are returned in reverse order, so that the latest peak is
% considered first.
%
% This function only extracts peak candidates from an existing peak table.
% It does not evaluate anchor pairs, compute affine prewarps or assess
% alignment quality.
%
% Inputs:
%   peak_table - Table of detected peaks. It must contain the variable idx,
%                which stores the peak locations on the signal index grid.
%
%   n_early    - Maximum number of early peak candidates to return.
%
%   n_late     - Maximum number of late peak candidates to return.
%
% Outputs:
%   early_candidates - Column vector with early-anchor candidate indices.
%
%   late_candidates  - Column vector with late-anchor candidate indices.
%
% Notes:
%   This is the simplest candidate-selection policy. It is mainly useful as
%   a baseline or fallback strategy when candidate selection is based only
%   on peak order along the signal axis.
%
% See also:
%   signalalign.get_anchor_peak_candidates,
%   signalalign.get_prominent_edge_peak_candidates,
%   signalalign.detect_peak_table

if height(peak_table) < 2
    error('Too few peaks detected.');
end

n_early = min(n_early, height(peak_table));
n_late = min(n_late, height(peak_table));

early_candidates = peak_table.idx(1:n_early);

late_candidates = ...
    peak_table.idx(end-n_late+1:end);

early_candidates = early_candidates(:);
late_candidates = flipud(late_candidates(:));

end