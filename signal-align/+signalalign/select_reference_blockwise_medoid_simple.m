function [ref_idx, summary_table] = ...
    select_reference_blockwise_medoid_simple(X, nBlocks)
%SELECT_REFERENCE_BLOCKWISE_MEDOID_SIMPLE Select a preliminary medoid reference.
%
% [ref_idx, summary_table] = ...
%     signalalign.select_reference_blockwise_medoid_simple(X, nBlocks)
%
% ranks the input signals according to a simple blockwise medoid criterion
% and returns the best-ranked signal as a preliminary reference.
%
% The function divides the signal axis into temporal blocks and compares
% each pair of signals within each block using local correlation. For each
% pair, the block distances are summarized by their median. A medoid score
% is then computed for each signal as its average distance to all other
% signals. The signal with the lowest medoid score is selected as the
% preliminary reference.
%
% This function is used at the beginning of the SignalAlign reference
% selection workflow. It does not use detected peaks, fixed anchors or
% affine prewarp information.
%
% Inputs:
%   X       - Signal matrix, with one signal per row and one time/index
%             point per column.
%
%   nBlocks - Number of temporal blocks used to compute blockwise
%             correlation distances.
%
% Outputs:
%   ref_idx       - Index of the preliminary reference signal.
%
%   summary_table - Table ranking all signals by increasing medoid score.
%                   It contains:
%                     local_sample_idx  signal index
%                     medoid_score      average blockwise distance to the
%                                       remaining signals
%
% Notes:
%   The blockwise distance between two signals is defined as 1 minus their
%   local correlation within each block, summarized across blocks by the
%   median. Lower medoid scores indicate signals that are more central with
%   respect to the rest of the dataset.
%
% See also:
%   signalalign.selectReferenceCandidates,
%   signalalign.select_global_training_samples,
%   signalalign.make_equal_blocks, signalalign.local_corr

[nSamples, nTime] = size(X);
block_id = signalalign.make_equal_blocks(nTime, nBlocks);

D = nan(nSamples, nSamples);

for i = 1:nSamples

    xi = X(i, :)';

    for j = 1:nSamples

        if i == j
            continue
        end

        xj = X(j, :)';

        block_dist = nan(nBlocks, 1);

        for ib = 1:nBlocks

            idx = find(block_id == ib);
            c = signalalign.local_corr(xi(idx), xj(idx));

            if isfinite(c)
                block_dist(ib) = 1 - c;
            end

        end

        D(i, j) = median(block_dist, 'omitnan');

    end
end

medoid_score = mean(D, 2, 'omitnan');

summary_table = table( ...
    (1:nSamples)', ...
    medoid_score, ...
    'VariableNames', {'local_sample_idx', 'medoid_score'});

summary_table = sortrows(summary_table, 'medoid_score', 'ascend');

ref_idx = summary_table.local_sample_idx(1);

end