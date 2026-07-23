function c = local_corr(a, b)
%LOCAL_CORR Compute local correlation between two finite-valued vectors.
%
% c = signalalign.local_corr(a, b) computes the centered correlation between
% two input vectors after removing non-finite paired values.
%
% The function is intended for local alignment diagnostics and cohort-level
% geometry evaluation. It is commonly used to compare a reference signal
% segment with an aligned sample segment.
%
% Inputs:
%   a  - First input vector.
%   b  - Second input vector.
%
% Output:
%   c  - Scalar correlation value. The output is NaN if fewer than five
%        valid paired values are available or if either centered vector has
%        zero norm.
%
% Notes:
%   Both vectors are converted to columns. Only positions where both inputs
%   are finite are used. The vectors are mean-centered before computing the
%   normalized dot product.
%
% See also:
%   signalalign.local_nrmse_zscore,
%   signalalign.computeAlignmentStageMetrics

a = a(:);
b = b(:);

valid = isfinite(a) & isfinite(b);

if sum(valid) < 5
    c = NaN;
    return
end

a = a(valid);
b = b(valid);

a = a - mean(a);
b = b - mean(b);

na = norm(a);
nb = norm(b);

if na == 0 || nb == 0
    c = NaN;
else
    c = (a' * b) / (na * nb);
end

end