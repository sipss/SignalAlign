function [median_block_nrmse, bad_block_fraction, n_bad_blocks] = ...
    blockwise_nrmse_summary(a, b, nBlocks, bad_threshold)
%BLOCKWISE_NRMSE_SUMMARY Summarize local NRMSE over temporal blocks.
%
% [median_block_nrmse, bad_block_fraction, n_bad_blocks] = ...
%     signalalign.blockwise_nrmse_summary(a, b, nBlocks, bad_threshold)
%
% divides two signals into temporal/index blocks and computes the local
% z-score-normalized NRMSE in each block.
%
% The function is used as a local alignment-quality diagnostic. It can
% detect cases where the global alignment metric is acceptable but one or
% more temporal regions remain poorly aligned.
%
% Inputs:
%   a             - First input signal or signal segment.
%
%   b             - Second input signal or signal segment.
%
%   nBlocks       - Number of temporal/index blocks.
%
%   bad_threshold - NRMSE threshold used to mark a block as poorly aligned.
%
% Outputs:
%   median_block_nrmse - Median of the blockwise local NRMSE values,
%                        ignoring NaN values.
%
%   bad_block_fraction - Fraction of blocks whose local NRMSE is above
%                        bad_threshold.
%
%   n_bad_blocks       - Number of finite blocks whose local NRMSE is above
%                        bad_threshold.
%
% Notes:
%   Each block is evaluated using signalalign.local_nrmse_zscore. Therefore,
%   the metric emphasizes local shape mismatch rather than absolute signal
%   scale. Blocks with insufficient valid data may return NaN and are
%   ignored in the median and bad-block count.
%
%   This function does not modify signals or warps. It only computes
%   diagnostic summaries.
%
% See also:
%   signalalign.local_nrmse_zscore,
%   signalalign.make_equal_blocks,
%   signalalign.search_sample_anchors_fixed_ref_adaptive

a = a(:);
b = b(:);

n = numel(a);
block_id = signalalign.make_equal_blocks(n, nBlocks);

block_nrmse = nan(nBlocks, 1);

for ib = 1:nBlocks

    idx = find(block_id == ib);
    block_nrmse(ib) = signalalign.local_nrmse_zscore(a(idx), b(idx));

end

median_block_nrmse = median(block_nrmse, 'omitnan');

bad = block_nrmse > bad_threshold;

n_bad_blocks = sum(bad & isfinite(block_nrmse));
bad_block_fraction = mean(bad, 'omitnan');

end