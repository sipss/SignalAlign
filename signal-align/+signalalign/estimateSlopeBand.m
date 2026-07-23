function slope_model = estimateSlopeBand( ...
    signals, peak_tables, ref_model, ref_candidates, axis_index, geometry_config, anchor_config)
%ESTIMATESLOPEBAND Estimate the global affine-slope band.
%
% slope_model = signalalign.estimateSlopeBand( ...
%     signals, peak_tables, ref_model, ref_candidates, axis_index, ...
%     geometry_config, anchor_config)
%
% estimates a robust global band of plausible affine slopes for the
% SignalAlign affine prewarp initialization stage.
%
% The slope band is estimated from representative training samples using
% the selected reference signal, fixed reference anchors and detected peak
% tables. The resulting band is later used to constrain or evaluate affine
% prewarp candidates, helping reject geometrically implausible global
% deformations.
%
% This function does not compute the final affine prewarps and does not run
% NPTW. It only wraps the lower-level slope-band estimation routine and
% stores its output in a stable model structure.
%
% Inputs:
%   signals         - Signal matrix, with one signal per row.
%
%   peak_tables     - Cell array of detected peak tables, one per signal.
%
%   ref_model       - Reference model returned by
%                     signalalign.selectReferenceAndFixedAnchors. It must
%                     contain the selected reference signal, reference index
%                     and fixed reference anchors.
%
%   ref_candidates  - Reference-candidate structure returned by
%                     signalalign.selectReferenceCandidates. Its training
%                     sample indices are used for slope-band estimation.
%
%   axis_index      - Internal signal index grid used for anchor and affine
%                     slope calculations.
%
%   geometry_config - Geometry and affine-prewarp configuration structure.
%
%   anchor_config   - Anchor-selection configuration structure.
%
% Output:
%   slope_model     - Structure containing:
%                       slope_band              robust affine-slope band
%                       slope_training_details  per-sample diagnostics used
%                                               to estimate the band
%
% Notes:
%   The slope band belongs to the global affine initialization layer of
%   SignalAlign. It is conceptually separate from the NPTW regularization
%   parameter λ2, which controls local non-parametric warp smoothness
%   during the refinement stage.
%
% See also:
%   signalalign.estimate_global_slope_band,
%   signalalign.selectReferenceAndFixedAnchors,
%   signalalign.runAffinePrewarpStage

nTime = size(signals,2);

[slope_band, slope_training_details] = ...
    signalalign.estimate_global_slope_band( ...
        ref_model.reference_signal, ...
        signals, ...
        peak_tables, ...
        ref_model.ref_local_idx, ...
        ref_candidates.training_idx, ...
        ref_model.fixed_ref_early, ...
        ref_model.fixed_ref_late, ...
        axis_index, ...
        nTime, ...
        anchor_config, ...
        geometry_config);

slope_model = struct();

slope_model.slope_band = slope_band;
slope_model.slope_training_details = slope_training_details;

end