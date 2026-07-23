function ref_late_aux = get_reference_rescue_late_candidates( ...
    ref_peak_table, ...
    fixed_ref_early, ...
    fixed_ref_late, ...
    nTime, ...
    geom_opts)
%GET_REFERENCE_RESCUE_LATE_CANDIDATES Select auxiliary late reference anchors.
%
% ref_late_aux = signalalign.get_reference_rescue_late_candidates( ...
%     ref_peak_table, fixed_ref_early, fixed_ref_late, nTime, geom_opts)
%
% selects auxiliary late reference-anchor candidates from the reference peak
% table.
%
% These auxiliary anchors are prominent peaks located in the middle/late
% part of the chromatogram, between the main early and late reference
% anchors. They are intended for late-rescue searches when the main affine
% prewarp selection collapses to a poor identity solution or when the main
% late reference anchor does not provide a suitable affine initialization.
%
% This function only selects auxiliary reference-anchor candidates. It does
% not evaluate sample anchors, compute affine prewarps or decide whether a
% rescue candidate should be accepted.
%
% Inputs:
%   ref_peak_table  - Peak table for the selected reference signal. It must
%                     contain idx and may contain prominence.
%
%   fixed_ref_early - Main early reference anchor index.
%
%   fixed_ref_late  - Main late reference anchor index.
%
%   nTime           - Number of points in the signal axis.
%
%   geom_opts       - Geometry/rescue configuration structure. Relevant
%                     fields are:
%                       rescue_n_ref_late_candidates
%                       rescue_min_ref_late_fraction
%                       rescue_max_ref_late_fraction
%                       rescue_min_ref_anchor_separation
%
% Output:
%   ref_late_aux    - Column vector with selected auxiliary late reference
%                     anchor indices.
%
% Notes:
%   Candidate peaks are restricted to a configurable middle/late fraction of
%   the signal axis and must lie between the fixed early and late reference
%   anchors with sufficient separation from both.
%
%   Candidates are sorted by descending prominence before selection. The
%   final returned candidates are sorted by chromatographic position.
%
% See also:
%   signalalign.get_reference_rescue_early_candidates,
%   signalalign.search_sample_anchors_fixed_ref_adaptive,
%   signalalign.get_option_with_default

ref_late_aux = [];

if isempty(ref_peak_table) || height(ref_peak_table) == 0
    return;
end

n_aux = signalalign.get_option_with_default( ...
    geom_opts, ...
    'rescue_n_ref_late_candidates', ...
    4);

min_frac = signalalign.get_option_with_default( ...
    geom_opts, ...
    'rescue_min_ref_late_fraction', ...
    0.35);

max_frac = signalalign.get_option_with_default( ...
    geom_opts, ...
    'rescue_max_ref_late_fraction', ...
    0.85);

min_sep = signalalign.get_option_with_default( ...
    geom_opts, ...
    'rescue_min_ref_anchor_separation', ...
    300);

idx = ref_peak_table.idx(:);

if ismember('prominence', ref_peak_table.Properties.VariableNames)
    prom = ref_peak_table.prominence(:);
else
    prom = ones(size(idx));
end

valid = ...
    isfinite(idx) & ...
    isfinite(prom) & ...
    idx > fixed_ref_early + min_sep & ...
    idx < fixed_ref_late - min_sep & ...
    idx >= min_frac * nTime & ...
    idx <= max_frac * nTime;

if ~any(valid)
    return;
end

cand_idx = idx(valid);
cand_prom = prom(valid);

[~, ord] = sort(cand_prom, 'descend');

cand_idx = cand_idx(ord);

selected = [];

for k = 1:numel(cand_idx)

    if isempty(selected)
        selected = cand_idx(k);
    else
        if all(abs(cand_idx(k) - selected) >= min_sep)
            selected(end+1,1) = cand_idx(k); %#ok<AGROW>
        end
    end

    if numel(selected) >= n_aux
        break;
    end

end

ref_late_aux = sort(selected(:), 'ascend');

end