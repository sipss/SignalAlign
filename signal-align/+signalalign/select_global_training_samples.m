function training_idx = select_global_training_samples(X, prelim_ref_idx, nTraining)
%SELECT_GLOBAL_TRAINING_SAMPLES Select representative training samples.
%
% training_idx = signalalign.select_global_training_samples( ...
%     X, prelim_ref_idx, nTraining)
%
% selects a subset of representative samples used during the early
% reference-evaluation stage of the SignalAlign workflow.
%
% The selection starts from a preliminary reference signal and combines
% three sources of diversity:
%
%   1. the preliminary reference itself
%   2. samples spread across the acquisition/sample order
%   3. samples covering different correlation levels relative to the
%      preliminary reference
%
% This function is intended to provide a compact but diverse subset for
% reference evaluation. It does not use detected peaks, fixed anchors,
% affine prewarps or NPTW refinements.
%
% Inputs:
%   X              - Signal matrix, with one signal per row.
%
%   prelim_ref_idx - Index of the preliminary reference signal.
%
%   nTraining      - Maximum number of training samples to return.
%
% Output:
%   training_idx   - Column vector with selected sample indices, ordered in
%                    stable selection order and limited to nTraining
%                    samples.
%
% Notes:
%   Correlation diversity is computed using signalalign.local_corr between
%   each signal and the preliminary reference. Samples are then selected
%   across the ordered range of correlation values.
%
% See also:
%   signalalign.selectReferenceCandidates,
%   signalalign.select_reference_blockwise_medoid_simple,
%   signalalign.local_corr

[nSamples, ~] = size(X);

all_idx = (1:nSamples)';

training_idx = prelim_ref_idx;

n_seq = max(6, round(0.40 * nTraining));
seq_idx = unique(round(linspace(1, nSamples, n_seq)), 'stable');
training_idx = [training_idx; seq_idx(:)];

corr_to_prelim = nan(nSamples, 1);
x_ref = X(prelim_ref_idx, :)';

for k = 1:nSamples
    corr_to_prelim(k) = signalalign.local_corr(x_ref, X(k, :)');
end

valid = all_idx(isfinite(corr_to_prelim));

[~, ord] = sort(corr_to_prelim(valid), 'ascend');
valid = valid(ord);

n_corr = max(6, round(0.50 * nTraining));

qpos = unique(round(linspace(1, numel(valid), ...
    min(n_corr, numel(valid)))), 'stable');

training_idx = [training_idx; valid(qpos(:))];

training_idx = unique(training_idx, 'stable');

nRemaining = nTraining - numel(training_idx);

if nRemaining > 0

    remaining = setdiff(all_idx, training_idx);

    qpos = unique(round(linspace(1, numel(remaining), ...
        min(nRemaining, numel(remaining)))), 'stable');

    training_idx = [training_idx; remaining(qpos(:))];

end

training_idx = unique(training_idx, 'stable');

if numel(training_idx) > nTraining
    training_idx = training_idx(1:nTraining);
end

end