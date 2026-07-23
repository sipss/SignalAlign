function ref_early_aux = get_reference_rescue_early_candidates( ...
    ref_peak_table, ...
    fixed_ref_early, ...
    fixed_ref_late, ...
    nTime, ...
    geom_opts)
%GET_REFERENCE_RESCUE_EARLY_CANDIDATES Select auxiliary early reference anchors.
%
% ref_early_aux = signalalign.get_reference_rescue_early_candidates( ...
%     ref_peak_table, fixed_ref_early, fixed_ref_late, nTime, geom_opts)
%
% selects auxiliary early reference-anchor candidates from the reference
% peak table.
%
% These auxiliary anchors are prominent peaks located in the early/middle
% part of the chromatogram. They are intended for early-rescue searches when
% the main affine prewarp selection collapses to identity or when the
% original early reference anchor may not provide enough flexibility.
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
%                       early_rescue_n_ref_candidates
%                       early_rescue_min_ref_fraction
%                       early_rescue_max_ref_fraction
%                       early_rescue_min_ref_anchor_separation
%
% Output:
%   ref_early_aux   - Column vector with selected auxiliary early reference
%                     anchor indices.
%
% Notes:
%   Candidate peaks are restricted to a configurable early/middle fraction
%   of the signal axis. They must also be sufficiently separated from both
%   the fixed early reference anchor and the fixed late reference anchor.
%
%   Candidates are sorted by descending prominence, and selected candidates
%   are kept mutually separated by the configured minimum separation.
%
% See also:
%   signalalign.get_reference_rescue_late_candidates,
%   signalalign.search_sample_anchors_fixed_ref_adaptive,
%   signalalign.get_option_with_default

ref_early_aux = [];

if isempty(ref_peak_table) || height(ref_peak_table) == 0
    return;
end

n_aux = signalalign.get_option_with_default( ...
    geom_opts, ...
    'early_rescue_n_ref_candidates', ...
    3);

min_frac = signalalign.get_option_with_default( ...
    geom_opts, ...
    'early_rescue_min_ref_fraction', ...
    0.05);

max_frac = signalalign.get_option_with_default( ...
    geom_opts, ...
    'early_rescue_max_ref_fraction', ...
    0.45);

min_sep = signalalign.get_option_with_default( ...
    geom_opts, ...
    'early_rescue_min_ref_anchor_separation', ...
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
    idx > min_frac * nTime & ...
    idx < max_frac * nTime & ...
    idx < fixed_ref_late - min_sep & ...
    abs(idx - fixed_ref_early) >= min_sep;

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

ref_early_aux = selected(:);

end