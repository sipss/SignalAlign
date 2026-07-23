function fig = plotLambda2SelectionOverview(out)
%PLOTLAMBDA2SELECTIONOVERVIEW Plot advanced lambda2 sweep diagnostics.
%
% fig = signalalign.diagnostics.plotLambda2SelectionOverview(out) displays
% convergence, rejection, final NRMSE and warp-displacement summaries across
% the cohort-wide lambda2 sweep, together with the selected value and final
% candidate set.
%
% The panels are descriptive diagnostics. They are not a single objective
% function and the selected lambda2 need not be the isolated optimum of any
% one panel. This function is intended for advanced inspection and method
% development rather than as the primary explanation of the selector.
%
% Input:
%   out - Output structure returned by runTwoStageAlignment.
%
% Output:
%   fig - Figure handle, or an empty graphics array when sweep information
%         is unavailable.
%
% See also: signalalign.runLambda2CohortSweep,
%   signalalign.selectLambda2FromCohortGeometry

if ~isfield(out,'lambda_sweep') || ...
        ~isfield(out.lambda_sweep,'summary') || ...
        isempty(out.lambda_sweep.summary)
    fig = gobjects(0);
    return;
end

T = out.lambda_sweep.summary;
required = {'lambda2','converged_fraction','rejected_fraction', ...
    'median_nrmse_final','median_rms_fine_displacement'};

if ~all(ismember(required,T.Properties.VariableNames))
    error('The lambda sweep summary lacks required variables.');
end

selected = out.selected_lambda2;
candidates = selected;

if isfield(out,'lambda_resolution') && ...
        isfield(out.lambda_resolution,'final_candidates') && ...
        ~isempty(out.lambda_resolution.final_candidates)
    candidates = out.lambda_resolution.final_candidates(:);
end

x = log10(T.lambda2);

fig = figure( ...
    'Name','SignalAlign lambda2 selection', ...
    'Color','w');

tiledlayout(2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

nexttile;
plot(x,100*T.converged_fraction,'-o','LineWidth',1.2);
hold on;
mark_selection(selected,candidates);
hold off;
grid on;
ylabel('Converged (%)');
title('NPTW convergence');

nexttile;
plot(x,100*T.rejected_fraction,'-o','LineWidth',1.2);
hold on;
mark_selection(selected,candidates);
hold off;
grid on;
ylabel('Rejected (%)');
title('Final-gate rejections');

nexttile;
plot(x,T.median_nrmse_final,'-o','LineWidth',1.2);
hold on;
mark_selection(selected,candidates);
hold off;
grid on;
xlabel('log_{10}(\lambda_2)');
ylabel('Median NRMSE');
title('Reference agreement');

nexttile;
plot(x,T.median_rms_fine_displacement,'-o','LineWidth',1.2);
hold on;
mark_selection(selected,candidates);
hold off;
grid on;
xlabel('log_{10}(\lambda_2)');
ylabel('Median RMS displacement');
title('Warp flexibility');

if isfield(out,'lambda_resolution') && ...
        isfield(out.lambda_resolution,'ambiguous') && ...
        out.lambda_resolution.ambiguous
    sgtitle(sprintf( ...
        'Global lambda2 = %.6g (conservative choice; alternatives: %s)', ...
        selected,mat2str(out.lambda_resolution.alternatives(:)')));
else
    sgtitle(sprintf('Global lambda2 = %.6g',selected));
end

end

function mark_selection(selected,candidates)
%MARK_SELECTION Mark the final candidates and selected lambda.

for i = 1:numel(candidates)
    xline(log10(candidates(i)),':','LineWidth',1.0);
end

xline(log10(selected),'--','LineWidth',1.8);

end
