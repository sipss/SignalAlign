function figs = plotConvergenceSummary(out)
%PLOTCONVERGENCESUMMARY Plot compact diagnostics for the final NPTW model.
%
% figs = signalalign.plotConvergenceSummary(out) summarizes the numerical
% behaviour of the NPTW refinement selected by the complete SignalAlign
% pipeline. Only the final selected λ2 model is considered.
%
% The function generates two compact figures:
%   figs.iterations  - Distribution of NPTW iteration counts.
%   figs.status      - Mutually exclusive final processing outcomes.
%
% The status categories are:
%   * Converged: final NPTW result accepted and solver converged.
%   * Iteration limit: final NPTW result accepted without convergence.
%   * Affine retained: NPTW was rejected and the affine result was kept.
%   * Failed: NPTW failed numerically and the affine result was kept.
%
% The selected reference is excluded from both figures. Non-convergence is
% an optimization diagnostic and does not by itself imply a poor final
% alignment. Signal quality should also be assessed with
% signalalign.plotMetricImprovement and the chromatographic overview.
%
% Input:
%   out  - Output returned by signalalign.runTwoStageAlignment. It must
%          contain out.nptw_model.details.
%
% Output:
%   figs - Structure with the figure handles described above.
%
% See also: signalalign.plotMetricImprovement,
% signalalign.plotFinalAlignmentOverview,
% signalalign.plotRejectedSamples

if ~isstruct(out) || ...
        ~isfield(out, 'nptw_model') || ...
        ~isfield(out.nptw_model, 'details') || ...
        ~istable(out.nptw_model.details)
    error('out.nptw_model.details must be available as a table.');
end

details = out.nptw_model.details;
required = {'sample_idx','status','nptw_rejected','converged','n_iter'};

for i = 1:numel(required)
    if ~ismember(required{i}, details.Properties.VariableNames)
        error('Required details column not found: %s.', required{i});
    end
end

status = string(details.status);
is_reference = status == "reference_identity";
is_failed = startsWith(status, "failed");
is_rejected = logical(details.nptw_rejected) & ~is_failed & ~is_reference;
is_accepted = ~is_reference & ~is_failed & ~is_rejected;
is_converged = is_accepted & logical(details.converged);
is_iteration_limit = is_accepted & ~logical(details.converged);

valid_iterations = ~is_reference & ~is_failed & isfinite(details.n_iter);

figs = struct();

%% Iteration histogram

figs.iterations = figure( ...
    'Name', 'NPTW iterations for the final model', ...
    'Color', 'w');

if any(valid_iterations)
    histogram(details.n_iter(valid_iterations), 30);
else
    histogram(nan, 1);
end

xlabel('NPTW iterations');
ylabel('Number of samples');
title('Iterations used by the selected NPTW model');
grid on;
box on;

%% Mutually exclusive status summary

labels = categorical( ...
    {'Converged','Iteration limit','Affine retained','Failed'}, ...
    {'Converged','Iteration limit','Affine retained','Failed'});

counts = [ ...
    sum(is_converged), ...
    sum(is_iteration_limit), ...
    sum(is_rejected), ...
    sum(is_failed)];

figs.status = figure( ...
    'Name', 'Final NPTW processing status', ...
    'Color', 'w');

bar(labels, counts);
ylabel('Number of samples');
title('Outcome of the selected NPTW refinement');
grid on;
box on;

%% Print accepted samples that did not converge

fprintf('\nFinal NPTW convergence summary\n');
fprintf('------------------------------\n');
fprintf('Converged and accepted = %d\n', sum(is_converged));
fprintf('Accepted at iteration limit = %d\n', sum(is_iteration_limit));
fprintf('Affine result retained = %d\n', sum(is_rejected));
fprintf('NPTW failed = %d\n', sum(is_failed));

if any(is_iteration_limit)
    fields = { ...
        'sample_idx', ...
        'n_iter', ...
        'exitflag', ...
        'nrmse_affine', ...
        'nrmse_final', ...
        'rms_fine_displacement', ...
        'max_fine_displacement', ...
        'status'};

    fields = fields(ismember(fields, details.Properties.VariableNames));

    fprintf('\nAccepted samples that reached the iteration limit:\n');
    disp(details(is_iteration_limit, fields));
else
    fprintf('No accepted samples reached the iteration limit.\n');
end

end
