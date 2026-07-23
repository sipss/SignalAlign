function summary = summarizeAlignmentResults(out)
%SUMMARIZEALIGNMENTRESULTS Build a compact summary of the final alignment.
%
% summary = signalalign.summarizeAlignmentResults(out) summarizes the
% user-facing stages of the complete SignalAlign workflow:
%
%   Raw -> Affine -> Final
%
% It also reports convergence, retained-affine, failure and identity-
% competition counts for the final selected NPTW model. Internal NPTW
% candidates are not printed because they are not a separate result that
% users need to interpret.
%
% Input:
%   out     - Output returned by signalalign.runTwoStageAlignment. It must
%             contain out.nptw_model.details and the signal matrices needed
%             by signalalign.computeAlignmentStageMetrics.
%
% Output:
%   summary - Scalar structure containing counts and median metrics.
%
% Notes:
%   The selected reference is excluded from the Raw/Affine/Final metric
%   medians. Internal NPTW candidate metrics are intentionally omitted from
%   this user-facing summary.
%
% See also: signalalign.computeAlignmentStageMetrics,
% signalalign.plotMetricImprovement,
% signalalign.plotConvergenceSummary

if ~isstruct(out) || ...
        ~isfield(out, 'nptw_model') || ...
        ~isfield(out.nptw_model, 'details') || ...
        ~istable(out.nptw_model.details)
    error('out.nptw_model.details must be available as a table.');
end

details = out.nptw_model.details;
status = string(details.status);

is_reference = status == "reference_identity";
is_failed = startsWith(status, "failed");
is_rejected = logical(details.nptw_rejected) & ~is_failed & ~is_reference;
is_accepted = ~is_reference & ~is_failed & ~is_rejected;
is_converged = is_accepted & logical(details.converged);
is_iteration_limit = is_accepted & ~logical(details.converged);

if isfield(out, 'stage_metrics') && istable(out.stage_metrics)
    metrics = out.stage_metrics;
else
    metrics = signalalign.computeAlignmentStageMetrics(out);
end

summary = struct();

summary.n_samples = height(details);
summary.n_aligned_samples = sum(~is_reference);
summary.n_reference = sum(is_reference);
summary.n_failed = sum(is_failed);
summary.n_rejected = sum(is_rejected);
summary.n_accepted = sum(is_accepted);
summary.n_converged = sum(is_converged);
summary.n_nonconverged = sum(is_iteration_limit);

summary.median_corr_raw = median(metrics.corr_raw, 'omitnan');
summary.median_corr_affine = median(metrics.corr_affine, 'omitnan');
summary.median_corr_final = median(metrics.corr_final, 'omitnan');

summary.median_nrmse_raw = median(metrics.nrmse_raw, 'omitnan');
summary.median_nrmse_affine = median(metrics.nrmse_affine, 'omitnan');
summary.median_nrmse_final = median(metrics.nrmse_final, 'omitnan');

summary.median_rms_fine_displacement = ...
    median(details.rms_fine_displacement(~is_reference), 'omitnan');
summary.median_max_fine_displacement = ...
    median(details.max_fine_displacement(~is_reference), 'omitnan');
summary.median_rms_monotone_repair = ...
    median(details.rms_monotone_repair(~is_reference), 'omitnan');
summary.max_monotone_repair = ...
    max(details.max_monotone_repair(~is_reference), [], 'omitnan');
summary.min_slope_overall = ...
    min(details.min_slope(~is_reference), [], 'omitnan');
summary.max_slope_overall = ...
    max(details.max_slope(~is_reference), [], 'omitnan');

summary.n_identity_evaluated = 0;
summary.n_identity_changed = 0;

if isfield(out.nptw_model, 'identity_competition') && ...
        istable(out.nptw_model.identity_competition)
    Tic = out.nptw_model.identity_competition;
    summary.n_identity_evaluated = height(Tic);

    if ismember('selected_source', Tic.Properties.VariableNames)
        summary.n_identity_changed = ...
            sum(string(Tic.selected_source) ~= "identity");
    end
end

fprintf('\nAlignment summary\n');
fprintf('-----------------\n');
fprintf('Samples                     = %d\n', summary.n_samples);
fprintf('Samples aligned             = %d\n', summary.n_aligned_samples);
fprintf('Reference samples           = %d\n', summary.n_reference);
fprintf('Converged and accepted      = %d\n', summary.n_converged);
fprintf('Accepted at iteration limit = %d\n', summary.n_nonconverged);
fprintf('Affine result retained      = %d\n', summary.n_rejected);
fprintf('NPTW failures               = %d\n', summary.n_failed);

fprintf('\nMedian NRMSE raw     = %.5f\n', summary.median_nrmse_raw);
fprintf('Median NRMSE affine  = %.5f\n', summary.median_nrmse_affine);
fprintf('Median NRMSE final   = %.5f\n', summary.median_nrmse_final);

fprintf('\nMedian corr. raw     = %.5f\n', summary.median_corr_raw);
fprintf('Median corr. affine  = %.5f\n', summary.median_corr_affine);
fprintf('Median corr. final   = %.5f\n', summary.median_corr_final);

fprintf('\nIdentity samples evaluated = %d\n', ...
    summary.n_identity_evaluated);
fprintf('Identity solutions changed = %d\n', ...
    summary.n_identity_changed);

fprintf('\nMedian RMS fine displacement = %.5f\n', ...
    summary.median_rms_fine_displacement);
fprintf('Median max fine displacement = %.5f\n', ...
    summary.median_max_fine_displacement);
fprintf('Median RMS monotone repair   = %.8g\n', ...
    summary.median_rms_monotone_repair);
fprintf('Maximum monotone repair      = %.5f\n', ...
    summary.max_monotone_repair);
fprintf('Minimum final slope          = %.8f\n', ...
    summary.min_slope_overall);
fprintf('Maximum final slope          = %.5f\n', ...
    summary.max_slope_overall);

end
