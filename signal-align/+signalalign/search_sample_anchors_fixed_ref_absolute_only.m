function [w_best, y_best, best] = search_sample_anchors_fixed_ref_absolute_only( ...
    ref_y, ...
    y, ...
    t_index, ...
    nTime, ...
    fixed_ref_early, ...
    fixed_ref_late, ...
    sample_early_candidates, ...
    sample_late_candidates, ...
    anchor_opts, ...
    geom_opts)
%SEARCH_SAMPLE_ANCHORS_FIXED_REF_ABSOLUTE_ONLY Run absolute-band affine search.
%
% [w_best, y_best, best] = ...
%     signalalign.search_sample_anchors_fixed_ref_absolute_only( ...
%         ref_y, y, t_index, nTime, ...
%         fixed_ref_early, fixed_ref_late, ...
%         sample_early_candidates, sample_late_candidates, ...
%         anchor_opts, geom_opts)
%
% searches for an affine prewarp for one sample using fixed reference
% anchors and candidate sample anchors, but restricts the slope search to
% the absolute affine-slope limits defined in geom_opts.
%
% This function is a conservative wrapper around
% signalalign.search_sample_anchors_fixed_ref_adaptive. It disables
% soft-penalty selection and uses the absolute slope interval
%
%   [geom_opts.min_affine_slope_absolute, geom_opts.max_affine_slope_absolute]
%
% instead of a data-driven robust slope band.
%
% The function is mainly used during reference/fixed-anchor selection and
% global slope-band estimation, where a stable and comparable evaluation of
% candidate affine prewarps is needed before the final per-sample affine
% search is performed.
%
% This function belongs to the affine prewarp initialization layer of
% SignalAlign. It does not perform NPTW refinement and does not use the
% λ2 regularization parameter.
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
%   anchor_opts             - Anchor-selection configuration structure.
%
%   geom_opts               - Geometry and affine-prewarp configuration
%                             structure.
%
% Outputs:
%   w_best - Selected affine warp.
%
%   y_best - Sample signal after applying the selected affine prewarp.
%
%   best   - Structure containing the selected candidate metrics and
%            diagnostic information.
%
% Notes:
%   This wrapper keeps reference selection and slope-band estimation
%   comparable with the earlier absolute-band affine search strategy. The
%   adaptive soft-penalty search is reserved for the final per-sample
%   affine prewarp stage.
%
% See also:
%   signalalign.search_sample_anchors_fixed_ref_adaptive,
%   signalalign.evaluate_fixed_pairs_bestpair,
%   signalalign.estimate_global_slope_band,
%   signalalign.runAffinePrewarpStage

absolute_band = struct();
absolute_band.low = geom_opts.min_affine_slope_absolute;
absolute_band.high = geom_opts.max_affine_slope_absolute;
absolute_band.median = 1;

% Keep reference selection and slope-band estimation comparable with the
% previous absolute-band evaluation. The soft-penalty selection is intended
% for the final per-sample affine prewarp search.
geom_opts_legacy = geom_opts;

if ~isfield(geom_opts_legacy, 'debug')
    geom_opts_legacy.debug = false;
end

geom_opts_legacy.soft_selection_enable = false;
geom_opts_legacy.soft_generate_absolute_band_only = false;

[w_best, y_best, best] = signalalign.search_sample_anchors_fixed_ref_adaptive( ...
    ref_y, ...
    y, ...
    t_index, ...
    nTime, ...
    fixed_ref_early, ...
    fixed_ref_late, ...
    sample_early_candidates, ...
    sample_late_candidates, ...
    absolute_band, ...
    anchor_opts, ...
    geom_opts_legacy);

end