function metrics = computeAlignmentStageMetrics(out)
%COMPUTEALIGNMENTSTAGEMETRICS Compute per-sample metrics for raw, affine and final signals.
%
% metrics = signalalign.computeAlignmentStageMetrics(out) compares every
% non-reference signal with the selected reference at three user-facing
% stages of the SignalAlign workflow:
%
%   1. raw input
%   2. affine prewarp
%   3. final alignment
%
% The returned table contains one row per non-reference sample and the
% following variables:
%
%   sample_idx, nrmse_raw, nrmse_affine, nrmse_final,
%   corr_raw, corr_affine, corr_final
%
% The reference sample is intentionally excluded because its trivial
% NRMSE=0 and correlation=1 values would distort the displayed
% distributions.
%
% See also: signalalign.plotMetricImprovement

required = { ...
    'data', 'ref_model', 'prewarp_model', 'nptw_model'};

for i = 1:numel(required)
    if ~isfield(out, required{i})
        error('out.%s is required.', required{i});
    end
end

raw = out.data.signals;
affine = out.prewarp_model.prewarped_signals;
final = out.nptw_model.aligned_signals;
ref_idx = out.ref_model.ref_local_idx;
reference = out.ref_model.reference_signal(:);

[n_samples, n_time] = size(raw);

if ~isequal(size(affine), [n_samples, n_time]) || ...
        ~isequal(size(final), [n_samples, n_time])
    error('Raw, affine and final signal matrices must have the same size.');
end

sample_idx = setdiff((1:n_samples)', ref_idx, 'stable');
n = numel(sample_idx);

nrmse_raw = nan(n, 1);
nrmse_affine = nan(n, 1);
nrmse_final = nan(n, 1);
corr_raw = nan(n, 1);
corr_affine = nan(n, 1);
corr_final = nan(n, 1);

for i = 1:n
    k = sample_idx(i);

    y_raw = raw(k, :)';
    y_affine = affine(k, :)';
    y_final = final(k, :)';

    nrmse_raw(i) = signalalign.local_nrmse_zscore(reference, y_raw);
    nrmse_affine(i) = signalalign.local_nrmse_zscore(reference, y_affine);
    nrmse_final(i) = signalalign.local_nrmse_zscore(reference, y_final);

    corr_raw(i) = signalalign.local_corr(reference, y_raw);
    corr_affine(i) = signalalign.local_corr(reference, y_affine);
    corr_final(i) = signalalign.local_corr(reference, y_final);
end

metrics = table( ...
    sample_idx, ...
    nrmse_raw, nrmse_affine, nrmse_final, ...
    corr_raw, corr_affine, corr_final);

end
