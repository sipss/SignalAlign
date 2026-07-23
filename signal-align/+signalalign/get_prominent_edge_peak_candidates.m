function [early_candidates, late_candidates, candidate_diag] = ...
    get_prominent_edge_peak_candidates( ...
        peak_table, ...
        n_early_peaks, ...
        n_late_peaks, ...
        pool_early, ...
        pool_late, ...
        anchor_opts)
%GET_PROMINENT_EDGE_PEAK_CANDIDATES Select robust edge anchor candidates.
%
% [early_candidates, late_candidates, candidate_diag] = ...
%     signalalign.get_prominent_edge_peak_candidates( ...
%         peak_table, n_early_peaks, n_late_peaks, ...
%         pool_early, pool_late, anchor_opts)
%
% selects early and late anchor-peak candidates using a robust
% prominence-and-edge strategy.
%
% The function first removes unreliable peak candidates using configurable
% filters:
%   - non-finite or non-positive prominence values
%   - peaks too close to the chromatogram edges
%   - peaks with low prominence relative to the maximum detected prominence
%   - optionally, peaks that are too narrow
%
% After filtering, early and late candidates are scored using a combination
% of peak prominence and proximity to the corresponding chromatographic
% region. Early candidates are mildly favored when they are closer to the
% beginning of the signal, whereas late candidates are mildly favored when
% they are closer to the end.
%
% This function only proposes candidate anchor peaks. It does not evaluate
% early/late anchor pairs, compute affine prewarps or assess alignment
% quality.
%
% Inputs:
%   peak_table    - Table of detected peaks. It must contain:
%                     idx
%                     prominence
%                   and may also contain:
%                     width
%
%   n_early_peaks - Maximum number of early candidates returned.
%
%   n_late_peaks  - Maximum number of late candidates returned.
%
%   pool_early    - Size of the early candidate pool before final selection.
%                   If empty or omitted, max(3*n_early_peaks, n_early_peaks)
%                   is used.
%
%   pool_late     - Size of the late candidate pool before final selection.
%                   If empty or omitted, max(3*n_late_peaks, n_late_peaks)
%                   is used.
%
%   anchor_opts   - Anchor-candidate configuration structure. Relevant
%                   fields include:
%                     candidate_min_prominence_rel_to_max
%                     ignore_edge_fraction
%                     ignore_edge_mode
%                     signal_length
%                     candidate_min_width
%                     candidate_score_prominence_weight
%                     candidate_score_edge_weight
%                     early_candidate_max_idx_fraction
%                     late_candidate_min_idx_fraction
%
% Outputs:
%   early_candidates - Column vector with selected early-anchor candidate
%                      indices.
%
%   late_candidates  - Column vector with selected late-anchor candidate
%                      indices.
%
%   candidate_diag   - Structure with diagnostic information about the
%                      filtering and candidate-selection process.
%
% Notes:
%   The returned candidates are sorted by chromatographic position. The
%   scoring is used only to decide which peaks enter the final candidate
%   lists.
%
%   Edge filtering can be performed relative to the full signal length
%   using ignore_edge_mode = "signal", or relative to the detected peak
%   range using ignore_edge_mode = "peak_range".
%
% See also:
%   signalalign.get_anchor_peak_candidates,
%   signalalign.get_first_last_peak_candidates,
%   signalalign.detect_peak_table,
%   signalalign.evaluate_fixed_pairs_bestpair

if nargin < 4 || isempty(pool_early)
    pool_early = max(3*n_early_peaks, n_early_peaks);
end

if nargin < 5 || isempty(pool_late)
    pool_late = max(3*n_late_peaks, n_late_peaks);
end

if nargin < 6
    anchor_opts = struct();
end

candidate_diag = struct();

candidate_diag.policy = "prominent_edge";
candidate_diag.n_detected_peaks = 0;
candidate_diag.n_valid_initial = 0;
candidate_diag.n_valid_after_edge = 0;
candidate_diag.n_valid_after_prominence = 0;
candidate_diag.n_valid_after_width = 0;
candidate_diag.n_valid_peaks = 0;

candidate_diag.ignore_edge_mode = "";
candidate_diag.ignore_edge_fraction = NaN;
candidate_diag.left_limit = NaN;
candidate_diag.right_limit = NaN;

candidate_diag.first_detected_peak = NaN;
candidate_diag.last_detected_peak = NaN;
candidate_diag.first_candidate_early = NaN;
candidate_diag.last_candidate_late = NaN;
candidate_diag.early_coverage_limit = NaN;
candidate_diag.late_coverage_limit = NaN;
candidate_diag.early_coverage_ok = false;
candidate_diag.late_coverage_ok = false;

early_candidates = [];
late_candidates  = [];

if isempty(peak_table) || height(peak_table) == 0
    return;
end

%% Read options

candidate_min_prominence_rel_to_max = 0;

ignore_edge_fraction = 0;

candidate_min_width = [];

score_prominence_weight = 1.0;
score_edge_weight = 0.25;

if isfield(anchor_opts, 'candidate_min_prominence_rel_to_max')
    candidate_min_prominence_rel_to_max = ...
        anchor_opts.candidate_min_prominence_rel_to_max;
end

if isfield(anchor_opts, 'ignore_edge_fraction')
    ignore_edge_fraction = anchor_opts.ignore_edge_fraction;
end

if isfield(anchor_opts, 'candidate_min_width')
    candidate_min_width = anchor_opts.candidate_min_width;
end

if isfield(anchor_opts, 'candidate_score_prominence_weight')
    score_prominence_weight = anchor_opts.candidate_score_prominence_weight;
end

if isfield(anchor_opts, 'candidate_score_edge_weight')
    score_edge_weight = anchor_opts.candidate_score_edge_weight;
end

%% Extract peak variables

idx = peak_table.idx(:);
prom = peak_table.prominence(:);

candidate_diag.n_detected_peaks = height(peak_table);
candidate_diag.first_detected_peak = min(idx);
candidate_diag.last_detected_peak  = max(idx);

if ismember('width', peak_table.Properties.VariableNames)
    width = peak_table.width(:);
else
    width = nan(size(idx));
end

valid = isfinite(idx) & isfinite(prom) & prom > 0;
candidate_diag.n_valid_initial = sum(valid);

if ~any(valid)
    return;
end

%% Ignore extreme edge peaks

ignore_edge_mode = "none";

if isfield(anchor_opts, 'ignore_edge_mode')
    ignore_edge_mode = string(anchor_opts.ignore_edge_mode);
end

left_limit = -inf;
right_limit = inf;

if ignore_edge_fraction > 0

    switch ignore_edge_mode

        case "none"
            % Do nothing.

        case "signal"
            if isfield(anchor_opts, 'signal_length') && ...
                    ~isempty(anchor_opts.signal_length)

                nTime = anchor_opts.signal_length;

                left_limit  = 1 + ignore_edge_fraction * nTime;
                right_limit = nTime - ignore_edge_fraction * nTime;

                valid = valid & idx >= left_limit & idx <= right_limit;

            else
                warning(['ignore_edge_mode="signal" requested, ', ...
                    'but anchor_opts.signal_length is missing. ', ...
                    'Edge filtering skipped.']);
            end

        case "peak_range"
            idx_min = min(idx(valid));
            idx_max = max(idx(valid));
            idx_span = idx_max - idx_min;

            if idx_span > 0
                left_limit  = idx_min + ignore_edge_fraction * idx_span;
                right_limit = idx_max - ignore_edge_fraction * idx_span;

                valid = valid & idx >= left_limit & idx <= right_limit;
            end

        otherwise
            error('Unknown ignore_edge_mode: %s', ignore_edge_mode);

    end
end

candidate_diag.ignore_edge_mode = ignore_edge_mode;
candidate_diag.ignore_edge_fraction = ignore_edge_fraction;
candidate_diag.left_limit = left_limit;
candidate_diag.right_limit = right_limit;
candidate_diag.n_valid_after_edge = sum(valid);

%% Filter by relative prominence

if any(valid) && candidate_min_prominence_rel_to_max > 0
    max_prom = max(prom(valid));

    prom_threshold = candidate_min_prominence_rel_to_max * max_prom;

    valid = valid & prom >= prom_threshold;
end

candidate_diag.n_valid_after_prominence = sum(valid);

%% Filter by minimum width

if any(valid) && ~isempty(candidate_min_width)
    valid = valid & isfinite(width) & width >= candidate_min_width;
end

filtered_table = peak_table(valid, :);
candidate_diag.n_valid_peaks = height(filtered_table);
candidate_diag.n_valid_after_width = sum(valid);

if isempty(filtered_table) || height(filtered_table) == 0
    return;
end

%% Score early and late candidates

idx = filtered_table.idx(:);
prom = filtered_table.prominence(:);

early_candidate_max_idx_fraction = 1.00;
late_candidate_min_idx_fraction = 0.00;

if isfield(anchor_opts, 'early_candidate_max_idx_fraction')
    early_candidate_max_idx_fraction = ...
        anchor_opts.early_candidate_max_idx_fraction;
end

if isfield(anchor_opts, 'late_candidate_min_idx_fraction')
    late_candidate_min_idx_fraction = ...
        anchor_opts.late_candidate_min_idx_fraction;
end

idx_low = min(idx);
idx_high = max(idx);
idx_range = idx_high - idx_low;

early_idx_limit = idx_low + early_candidate_max_idx_fraction * idx_range;
late_idx_limit  = idx_low + late_candidate_min_idx_fraction  * idx_range;

idx_norm = normalize01(idx);
prom_norm = normalize01(prom);

early_edge_score = 1 - idx_norm;

early_score = ...
    score_prominence_weight * prom_norm + ...
    score_edge_weight * early_edge_score;

late_edge_score = idx_norm;

late_score = ...
    score_prominence_weight * prom_norm + ...
    score_edge_weight * late_edge_score;

%% Restrict to early and late candidate regions

early_allowed = filtered_table.idx <= early_idx_limit;
late_allowed  = filtered_table.idx >= late_idx_limit;

if ~any(early_allowed)
    early_allowed = true(height(filtered_table), 1);
end

if ~any(late_allowed)
    late_allowed = true(height(filtered_table), 1);
end

early_allowed_idx = find(early_allowed);
late_allowed_idx  = find(late_allowed);

[~, ord_early_score_all] = sort(early_score(early_allowed_idx), 'descend');
[~, ord_late_score_all]  = sort(late_score(late_allowed_idx), 'descend');

early_pool_idx = early_allowed_idx(ord_early_score_all);
late_pool_idx  = late_allowed_idx(ord_late_score_all);

early_pool_idx = early_pool_idx( ...
    1:min(pool_early, numel(early_pool_idx)));

late_pool_idx = late_pool_idx( ...
    1:min(pool_late, numel(late_pool_idx)));

%% Select final candidates within each pool

[~, ord_early_score] = sort(early_score(early_pool_idx), 'descend');
[~, ord_late_score]  = sort(late_score(late_pool_idx), 'descend');

early_selected_idx = early_pool_idx(ord_early_score);
late_selected_idx  = late_pool_idx(ord_late_score);

early_selected_idx = early_selected_idx( ...
    1:min(n_early_peaks, numel(early_selected_idx)));

late_selected_idx = late_selected_idx( ...
    1:min(n_late_peaks, numel(late_selected_idx)));

early_candidates = filtered_table.idx(early_selected_idx);
late_candidates  = filtered_table.idx(late_selected_idx);

early_candidates = sort(early_candidates(:), 'ascend');
late_candidates  = sort(late_candidates(:), 'ascend');

%% Store candidate coverage diagnostics

candidate_diag.first_candidate_early = NaN;
candidate_diag.last_candidate_late = NaN;

if ~isempty(early_candidates)
    candidate_diag.first_candidate_early = ...
        min(early_candidates);
end

if ~isempty(late_candidates)
    candidate_diag.last_candidate_late = ...
        max(late_candidates);
end

if isfield(anchor_opts,'signal_length') && ...
        ~isempty(anchor_opts.signal_length)

    nTime = anchor_opts.signal_length;

    candidate_diag.early_coverage_limit = ...
        0.20*nTime;

    candidate_diag.late_coverage_limit = ...
        0.60*nTime;

    candidate_diag.early_coverage_ok = ...
        candidate_diag.first_candidate_early <= ...
        candidate_diag.early_coverage_limit;

    candidate_diag.late_coverage_ok = ...
        candidate_diag.last_candidate_late >= ...
        candidate_diag.late_coverage_limit;

end

end


function x01 = normalize01(x)
%NORMALIZE01 Scale a vector to the [0, 1] interval.
%
% x01 = normalize01(x) rescales x linearly to the [0, 1] interval. If all
% values are identical, a zero vector is returned.

x = x(:);

xmin = min(x);
xmax = max(x);

if xmax > xmin
    x01 = (x - xmin) ./ (xmax - xmin);
else
    x01 = zeros(size(x));
end

end