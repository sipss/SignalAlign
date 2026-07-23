function y_aligned = apply_inverse_warp(y, w, grid_or_nTime)
%APPLY_INVERSE_WARP Align a signal to the reference grid by inverse warping.
%
% y_aligned = signalalign.apply_inverse_warp(y, w, grid_or_nTime) applies a
% previously estimated warp to a sample signal and returns the signal on the
% reference grid.
%
% The warp convention used in SignalAlign is:
%
%   w(t_sample) = t_reference
%
% That is, w maps sample-grid positions to reference-grid positions. To
% construct the aligned signal on the reference grid, this function applies
% the inverse mapping:
%
%   y_aligned(t_reference) = y(t_sample)
%
% or, equivalently:
%
%   y_aligned(s) = y(w^{-1}(s))
%
% The inverse warp is obtained by interpolation. Points whose inverse
% locations fall outside the available sample grid are returned as NaN.
%
% Inputs:
%   y             - Sample signal to be aligned.
%
%   w             - Warp vector mapping sample indices to reference indices.
%                   It must follow the same sample-grid order as y.
%
%   grid_or_nTime - Either:
%                     nTime   scalar number of reference-grid points
%                     t_index vector defining the reference grid explicitly
%
% Output:
%   y_aligned     - Column vector containing y interpolated onto the
%                   reference grid.
%
% Notes:
%   This function does not estimate or regularize the warp. It only applies
%   an already estimated warp using the SignalAlign sample-to-reference warp
%   convention.
%
% See also:
%   signalalign.nptw,
%   signalalign.enforce_monotone_warp,
%   signalalign.runAffinePrewarpStage,
%   signalalign.runNPTWStage

y = y(:);
w = w(:);

if isscalar(grid_or_nTime)
    nTime = grid_or_nTime;
    t_ref = (1:nTime)';
else
    t_ref = grid_or_nTime(:);
    nTime = numel(t_ref);
end

t_sample = (1:numel(y))';

valid = isfinite(w) & isfinite(t_sample) & isfinite(y);

w_valid = w(valid);
t_valid = t_sample(valid);

[w_unique, ia] = unique(w_valid, 'stable');
t_unique = t_valid(ia);

if numel(w_unique) < 2
    y_aligned = nan(nTime, 1);
    return
end

[w_unique, order] = sort(w_unique);
t_unique = t_unique(order);

t_inverse = interp1(w_unique, t_unique, t_ref, 'linear', NaN);

y_aligned = nan(nTime, 1);

valid_inv = isfinite(t_inverse);

y_aligned(valid_inv) = interp1( ...
    t_sample, y, t_inverse(valid_inv), 'linear', NaN);

end