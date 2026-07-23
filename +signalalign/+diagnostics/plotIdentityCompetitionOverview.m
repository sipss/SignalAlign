function fig = plotIdentityCompetitionOverview(out)
%PLOTIDENTITYCOMPETITIONOVERVIEW Visualize final sample-level replacements.
%
% fig = signalalign.diagnostics.plotIdentityCompetitionOverview(out)
% compares the selected NPTW model immediately before and after identity
% competition. Only samples whose final aligned signal changed are shown.
%
% Identity competition is applied once, after the global lambda2 has been
% selected. The figure is therefore a diagnostic of the final safety step,
% not of lambda2 selection or NPTW optimization itself.
%
% Input:
%   out - Output structure returned by runTwoStageAlignment. It must contain
%         nptw_model_before_identity and nptw_model.
%
% Output:
%   fig - Figure handle, or an empty graphics array when no sample changed
%         or the required models are unavailable.
%
% See also: signalalign.applyIdentityCompetition,
%   signalalign.runTwoStageAlignment

fig = gobjects(0);

if ~isfield(out,'nptw_model_before_identity') || ...
        ~isfield(out,'nptw_model') || ...
        ~isfield(out.nptw_model_before_identity,'aligned_signals') || ...
        ~isfield(out.nptw_model,'aligned_signals')
    return;
end

before = out.nptw_model_before_identity.aligned_signals;
after = out.nptw_model.aligned_signals;

if ~isequal(size(before),size(after))
    return;
end

changed = any(abs(before-after) > 1e-12,2);

if ~any(changed)
    return;
end

if isfield(out,'data') && isfield(out.data,'axis') && ...
        numel(out.data.axis) == size(before,2)
    x = out.data.axis(:)';
else
    x = 1:size(before,2);
end

fig = figure( ...
    'Name','SignalAlign identity competition', ...
    'Color','w');

tiledlayout(2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

nexttile;
plot(x,before.','LineWidth',0.35);
grid on;
axis tight;
ylabel('Signal');
title('Before identity competition');

nexttile;
plot(x,after.','LineWidth',0.35);
grid on;
axis tight;
xlabel('Chromatographic axis');
ylabel('Signal');
title(sprintf('After identity competition (%d samples changed)',nnz(changed)));

end
