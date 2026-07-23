function e = local_nrmse_zscore(a, b)
%LOCAL_NRMSE_ZSCORE Compute local NRMSE after z-scoring two vectors.
%
% e = signalalign.local_nrmse_zscore(a, b) computes the root-mean-square
% error between two vectors after centering and scaling each vector by its
% own standard deviation.
%
% This metric emphasizes local shape mismatch rather than absolute
% intensity scale. It is intended for local alignment diagnostics and
% cohort-level geometry evaluation, for example when comparing a reference
% signal segment with an aligned sample segment.
%
% Inputs:
%   a  - First input vector.
%   b  - Second input vector.
%
% Output:
%   e  - Scalar z-score-normalized RMSE. The output is NaN if fewer than
%        five valid paired values are available or if either vector has
%        near-zero standard deviation after centering.
%
% Notes:
%   Both vectors are converted to columns. Only positions where both inputs
%   are finite are used. Each vector is centered and divided by its own
%   standard deviation before the RMSE is computed.
%
% See also:
%   signalalign.local_corr,
%   signalalign.computeAlignmentStageMetrics

a = a(:);
b = b(:);

valid = isfinite(a) & isfinite(b);

if sum(valid) < 5
    e = NaN;
    return
end

a = a(valid);
b = b(valid);

a = a - mean(a);
b = b - mean(b);

sa = std(a);
sb = std(b);

if sa <= eps || sb <= eps
    e = NaN;
    return
end

a = a / sa;
b = b / sb;

e = sqrt(mean((a - b).^2));

end