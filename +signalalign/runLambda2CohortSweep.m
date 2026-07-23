function sweep = runLambda2CohortSweep( ...
    signals, prewarp_model, ref_model, lambda_values, nptw_config)
%RUNLAMBDA2COHORTSWEEP Evaluate one NPTW model per λ2 value.
%
% sweep = signalalign.runLambda2CohortSweep( ...
%     signals, prewarp_model, ref_model, lambda_values, nptw_config)
% runs runNPTWStage independently for every positive λ2 in the supplied
% grid while reusing the same raw signals, reference and affine prewarp.
%
% Identity competition is deliberately excluded from the sweep. This keeps
% the cohort comparison focused on the effect of regularization and ensures
% that the final sample-level safety step is applied only once, after the
% global λ2 decision has been resolved.
%
% Inputs:
%   signals       - Raw signal matrix, one chromatogram per row.
%   prewarp_model - Affine initialization returned by runAffinePrewarpStage.
%   ref_model     - Selected reference and fixed-anchor model.
%   lambda_values - Vector of finite positive λ2 candidates.
%   nptw_config   - Configuration passed to runNPTWStage.
%
% Output:
%   sweep - Structure containing lambda_values, full NPTW models, per-sample
%           detail tables, a cohort summary table, reference_idx and the
%           shared prewarp_model.
%
% Notes:
%   Every full model is retained because an ambiguous decision may require
%   preserving one or more alternative λ2 solutions in the final
%   session.
%
% See also: signalalign.runNPTWStage,
%   signalalign.analyzeLambda2CohortGeometry,
%   signalalign.resolveLambda2Selection

lambda_values = lambda_values(:);
if isempty(lambda_values) || any(~isfinite(lambda_values) | lambda_values <= 0)
    error('lambda_values must contain finite positive values.');
end

n_lambda = numel(lambda_values);
n_samples = size(signals,1);
ref_idx = ref_model.ref_local_idx;
non_reference_mask = (1:n_samples)' ~= ref_idx;

models = cell(n_lambda,1);
sample_metrics = cell(n_lambda,1);
elapsed_time = nan(n_lambda,1);
converged_count = nan(n_lambda,1);
converged_fraction = nan(n_lambda,1);
failed_count = nan(n_lambda,1);
failed_fraction = nan(n_lambda,1);
rejected_count = nan(n_lambda,1);
rejected_fraction = nan(n_lambda,1);
median_iterations = nan(n_lambda,1);
p90_iterations = nan(n_lambda,1);
median_nrmse_final = nan(n_lambda,1);
median_corr_final = nan(n_lambda,1);
median_rms_fine_displacement = nan(n_lambda,1);
p90_rms_fine_displacement = nan(n_lambda,1);

for i = 1:n_lambda
    lambda2 = lambda_values(i);
    fprintf('\nLambda %d/%d: %.5g\n',i,n_lambda,lambda2);
    timer = tic;
    model = signalalign.runNPTWStage( ...
        signals, prewarp_model, ref_model, lambda2, nptw_config);
    elapsed_time(i) = toc(timer);
    models{i} = model;
    sample_metrics{i} = model.details;

    T = model.details(non_reference_mask,:);
    failed = startsWith(string(T.status),"failed:");
    converged_count(i) = sum(T.converged & ~failed);
    converged_fraction(i) = converged_count(i)/height(T);
    failed_count(i) = sum(failed);
    failed_fraction(i) = failed_count(i)/height(T);
    rejected_count(i) = sum(T.nptw_rejected);
    rejected_fraction(i) = rejected_count(i)/height(T);
    median_iterations(i) = median(T.n_iter,'omitnan');
    p90_iterations(i) = percentile_omitnan(T.n_iter,90);
    median_nrmse_final(i) = median(T.nrmse_final,'omitnan');
    median_corr_final(i) = median(T.corr_final,'omitnan');
    median_rms_fine_displacement(i) = ...
        median(T.rms_fine_displacement,'omitnan');
    p90_rms_fine_displacement(i) = ...
        percentile_omitnan(T.rms_fine_displacement,90);

    fprintf('  elapsed %.2f s | converged %.1f%% | rejected %.1f%%\n', ...
        elapsed_time(i),100*converged_fraction(i),100*rejected_fraction(i));
end

summary = table(lambda_values,elapsed_time,converged_count, ...
    converged_fraction,failed_count,failed_fraction,rejected_count, ...
    rejected_fraction,median_iterations,p90_iterations, ...
    median_nrmse_final,median_corr_final, ...
    median_rms_fine_displacement,p90_rms_fine_displacement, ...
    'VariableNames',{'lambda2','elapsed_time_s','converged_count', ...
    'converged_fraction','failed_count','failed_fraction', ...
    'rejected_count','rejected_fraction','median_iterations', ...
    'p90_iterations','median_nrmse_final','median_corr_final', ...
    'median_rms_fine_displacement','p90_rms_fine_displacement'});

sweep = struct();
sweep.lambda_values = lambda_values;
sweep.models = models;
sweep.sample_metrics = sample_metrics;
sweep.summary = summary;
sweep.reference_idx = ref_idx;
sweep.prewarp_model = prewarp_model;
sweep.save_full_models = true;
end

function value = percentile_omitnan(x,p)
x=x(isfinite(x));
if isempty(x), value=NaN; else, value=prctile(x,p); end
end
