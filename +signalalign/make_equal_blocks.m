function block_id = make_equal_blocks(n, nBlocks)
%MAKE_EQUAL_BLOCKS Assign positions to approximately equal contiguous blocks.
%
% block_id = signalalign.make_equal_blocks(n, nBlocks) assigns each of the
% n positions of a one-dimensional signal axis to one of nBlocks contiguous
% blocks.
%
% The function is used by blockwise diagnostic metrics, such as local NRMSE
% summaries, to divide a signal into approximately equal temporal/index
% regions.
%
% Inputs:
%   n       - Number of positions in the signal axis.
%
%   nBlocks - Number of contiguous blocks to generate.
%
% Output:
%   block_id - Column vector of length n. Each element contains the block
%              index assigned to the corresponding signal position.
%
% Notes:
%   Block edges are generated using rounded equally spaced positions between
%   1 and n + 1. The resulting blocks are contiguous and approximately equal
%   in size.
%
%   This function only assigns block labels. It does not compute any metric
%   or modify the input signals.
%
% See also:
%   signalalign.blockwise_nrmse_summary,
%   signalalign.blockwise_nrmse_summary

edges = round(linspace(1, n + 1, nBlocks + 1));

block_id = zeros(n, 1);

for ib = 1:nBlocks

    idx1 = edges(ib);
    idx2 = edges(ib + 1) - 1;

    block_id(idx1:idx2) = ib;

end

end