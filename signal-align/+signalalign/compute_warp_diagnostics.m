function diag = compute_warp_diagnostics(w, t_index)
%COMPUTE_WARP_DIAGNOSTICS Compute geometric diagnostics for a warp.
%
% diag = signalalign.compute_warp_diagnostics(w, t_index) computes basic
% geometric diagnostics for a warp vector with respect to the reference
% index grid.
%
% The diagnostics summarize local warp slope, non-monotonicity, maximum
% displacement and coverage of the reference grid. They are intended for
% reporting and quality-control purposes after a warp has been estimated or
% repaired.
%
% This function does not modify the warp, apply the warp to a signal or
% decide whether the alignment should be accepted.
%
% Inputs:
%   w       - Warp vector to diagnose.
%
%   t_index - Reference index grid used to compute displacement and
%             coverage.
%
% Output:
%   diag    - Structure containing:
%               min_dw            minimum first difference of the warp
%               p01_dw            1st percentile of warp first differences
%               p99_dw            99th percentile of warp first differences
%               frac_nonpositive  fraction of non-positive first differences
%               max_shift         maximum absolute displacement from t_index
%               coverage          relative span covered by finite warp values
%
% Notes:
%   The first differences of the warp are used as local slope diagnostics.
%   Non-positive differences indicate local violations of strict
%   monotonicity. The coverage value is computed as the finite warp span
%   divided by the span of t_index.
%
% See also:
%   signalalign.enforce_monotone_warp,
%   signalalign.apply_inverse_warp,
%   signalalign.runNPTWStage

w = w(:);
t_index = t_index(:);

dw = diff(w);

diag.min_dw = min(dw);
diag.p01_dw = quantile(dw, 0.01);
diag.p99_dw = quantile(dw, 0.99);
diag.frac_nonpositive = mean(dw <= 0);
diag.max_shift = max(abs(w - t_index));

valid_w = w(isfinite(w));

if isempty(valid_w)
    diag.coverage = 0;
else
    diag.coverage = ...
        (max(valid_w) - min(valid_w)) / ...
        (max(t_index) - min(t_index));
end

end