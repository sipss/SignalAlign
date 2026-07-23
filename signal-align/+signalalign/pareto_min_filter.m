function mask = pareto_min_filter(M)
%PARETO_MIN_FILTER Identify non-dominated rows for minimization criteria.
%
% mask = signalalign.pareto_min_filter(M) returns a logical mask indicating
% which rows of M are Pareto non-dominated when all columns are interpreted
% as minimization criteria.
%
% A row i is considered dominated if there exists another finite row j such
% that:
%
%   M(j, :) <= M(i, :)  for all criteria
%
% and:
%
%   M(j, :) < M(i, :)   for at least one criterion
%
% In other words, row j is no worse than row i in every criterion and
% strictly better in at least one criterion.
%
% Input:
%   M    - Numeric matrix of candidate scores. Rows correspond to
%          candidates and columns correspond to criteria to be minimized.
%
% Output:
%   mask - Logical column vector. True values indicate Pareto
%          non-dominated rows.
%
% Notes:
%   Rows containing non-finite values are initially excluded from the Pareto
%   set. If this would remove all rows, the function returns all rows as
%   true as a fallback.
%
%   This function only filters dominated candidates. It does not rank the
%   remaining candidates or select the final best candidate.
%
% See also:
%   signalalign.select_reference_and_fixed_anchors_bestpair,
%   signalalign.evaluate_fixed_pairs_bestpair

n = size(M, 1);
mask = true(n, 1);

for i = 1:n

    if any(~isfinite(M(i, :)))
        mask(i) = false;
        continue
    end

    for j = 1:n

        if i == j || any(~isfinite(M(j, :)))
            continue
        end

        dominates = all(M(j, :) <= M(i, :)) && any(M(j, :) < M(i, :));

        if dominates
            mask(i) = false;
            break
        end

    end
end

if ~any(mask)
    mask = true(n, 1);
end

end
