function saved = saveAlignmentResults(out, exported, config)
%SAVEALIGNMENTRESULTS Save SignalAlign results without serializing figures.
%
% saved = signalalign.saveAlignmentResults(out, config)
% saved = signalalign.saveAlignmentResults(out, exported, config)
%
% The two-input form is recommended. A fresh exported structure is created
% from the current out structure so late-added metrics are not omitted.
% Graphics handles are excluded from MAT files and figures are saved
% separately as FIG and PNG files. Complete models are stored only in the
% main session MAT file; no separate models or ranking folders are created.

if nargin == 2
    config = exported;
    exported = signalalign.exportAlignmentResults(out, config);
elseif nargin ~= 3
    error(['Use signalalign.saveAlignmentResults(out, config) or ', ...
        'signalign.saveAlignmentResults(out, exported, config).']);
end

if ~isfield(config, 'output_folder') || isempty(config.output_folder)
    error('config.output_folder is required.');
end

save_figures = hasSavableFigures(out);
paths = signalalign.prepareOutputFolders( ...
    config.output_folder, ...
    save_figures);
saved = struct('output_folder', paths.root, 'paths', paths);
saved.figure_files_exported = save_figures;

%% Save MAT structures without graphics objects

out_to_save = out;
out_to_save.exported = exported;
if isfield(out_to_save, 'figures')
    out_to_save = rmfield(out_to_save, 'figures');
end

exported_to_save = exported;
if isfield(exported_to_save, 'figures')
    exported_to_save = rmfield(exported_to_save, 'figures');
end

saved.out_mat = fullfile(paths.sessions, 'signalalign_out.mat');
out_saved = out_to_save; %#ok<NASGU>
save(saved.out_mat, 'out_saved', '-v7.3');

saved.exported_mat = fullfile(paths.sessions, 'signalalign_exported.mat');
exported_saved = exported_to_save; %#ok<NASGU>
save(saved.exported_mat, 'exported_saved', '-v7.3');

saved.config_mat = fullfile(paths.config, 'config_used.mat');
save(saved.config_mat, 'config', '-v7.3');

%% Summary and lambda-selection tables

summary_data = [];
if isfield(out, 'summary') && ~isempty(out.summary)
    summary_data = out.summary;
elseif isfield(exported, 'summary') && ~isempty(exported.summary)
    summary_data = exported.summary;
end

if ~isempty(summary_data)
    saved.summary_csv = fullfile(paths.summary, 'summary.csv');
    writetable(convertSummaryToTable(summary_data), saved.summary_csv);
end

if isfield(out, 'lambda_sweep') && ...
        isfield(out.lambda_sweep, 'summary') && ...
        istable(out.lambda_sweep.summary) && ...
        ~isempty(out.lambda_sweep.summary)
    saved.lambda_sweep_summary_csv = fullfile( ...
        paths.diagnostics_lambda_selection, 'lambda2_sweep_summary.csv');
    writetable(out.lambda_sweep.summary, saved.lambda_sweep_summary_csv);
end

if isfield(out, 'lambda_selection') && ...
        isfield(out.lambda_selection, 'summary') && ...
        istable(out.lambda_selection.summary) && ...
        ~isempty(out.lambda_selection.summary)
    saved.lambda_selection_summary_csv = fullfile( ...
        paths.diagnostics_lambda_selection, 'lambda2_selection_summary.csv');
    writetable(out.lambda_selection.summary, saved.lambda_selection_summary_csv);
end

%% Raw, prewarped and final aligned signals

if isfield(out, 'data')
    if isfield(out.data, 'signals') && ~isempty(out.data.signals)
        saved.raw_signals_csv = fullfile(paths.aligned_data, 'raw_signals.csv');
        writematrix(out.data.signals, saved.raw_signals_csv);
    end
    if isfield(out.data, 'axis') && ~isempty(out.data.axis)
        saved.axis_csv = fullfile(paths.aligned_data, 'axis.csv');
        writematrix(out.data.axis(:), saved.axis_csv);
    end
end

if isfield(out, 'prewarp_model') && ~isempty(out.prewarp_model)
    if isfield(out.prewarp_model, 'prewarped_signals') && ...
            ~isempty(out.prewarp_model.prewarped_signals)
        saved.prewarped_signals_csv = fullfile( ...
            paths.aligned_data, 'prewarped_signals.csv');
        writematrix(out.prewarp_model.prewarped_signals, ...
            saved.prewarped_signals_csv);
    end
    if isfield(out.prewarp_model, 'warps') && ...
            ~isempty(out.prewarp_model.warps)
        saved.prewarp_warps_csv = fullfile(paths.warps, 'prewarp_warps.csv');
        writematrix(out.prewarp_model.warps, saved.prewarp_warps_csv);
    end
    if isfield(out.prewarp_model, 'details') && ...
            istable(out.prewarp_model.details)
        saved.prewarp_details_csv = fullfile( ...
            paths.diagnostics_prewarp, 'prewarp_details.csv');
        writetable(out.prewarp_model.details, saved.prewarp_details_csv);
    end
end

if isfield(out, 'nptw_model_before_identity') && ...
        ~isempty(out.nptw_model_before_identity)
    before = out.nptw_model_before_identity;
    if isfield(before, 'total_warps') && ~isempty(before.total_warps)
        saved.warps_before_identity_csv = fullfile( ...
            paths.warps, 'warps_before_identity.csv');
        writematrix(before.total_warps, saved.warps_before_identity_csv);
    elseif isfield(before, 'warps') && ~isempty(before.warps)
        saved.warps_before_identity_csv = fullfile( ...
            paths.warps, 'warps_before_identity.csv');
        writematrix(before.warps, saved.warps_before_identity_csv);
    end
end

if isfield(out, 'nptw_model') && ~isempty(out.nptw_model)
    final = out.nptw_model;
    if isfield(final, 'aligned_signals') && ~isempty(final.aligned_signals)
        saved.final_aligned_signals_csv = fullfile( ...
            paths.aligned_data, 'final_aligned_signals.csv');
        writematrix(final.aligned_signals, saved.final_aligned_signals_csv);
    end
    if isfield(final, 'fine_warps') && ~isempty(final.fine_warps)
        saved.fine_warps_csv = fullfile(paths.warps, 'fine_warps.csv');
        writematrix(final.fine_warps, saved.fine_warps_csv);
    end
    if isfield(final, 'total_warps') && ~isempty(final.total_warps)
        saved.final_warps_csv = fullfile(paths.warps, 'final_warps.csv');
        writematrix(final.total_warps, saved.final_warps_csv);
    elseif isfield(final, 'warps') && ~isempty(final.warps)
        saved.final_warps_csv = fullfile(paths.warps, 'final_warps.csv');
        writematrix(final.warps, saved.final_warps_csv);
    end
    if isfield(final, 'details') && istable(final.details)
        saved.sample_metrics_csv = fullfile( ...
            paths.diagnostics_nptw, 'sample_metrics.csv');
        writetable(final.details, saved.sample_metrics_csv);
    end

    if isfield(out, 'stage_metrics') && istable(out.stage_metrics)
        saved.stage_metrics_csv = fullfile( ...
            paths.diagnostics_nptw, 'raw_affine_final_metrics.csv');
        writetable(out.stage_metrics, saved.stage_metrics_csv);
    end
    if isfield(final, 'identity_competition') && ...
            istable(final.identity_competition)
        saved.identity_competition_csv = fullfile( ...
            paths.diagnostics_nptw, 'identity_competition.csv');
        writetable(final.identity_competition, ...
            saved.identity_competition_csv);
    end
end

%% Alternative lambda models

% Ambiguous alternative models are already preserved inside
% sessions/signalalign_out.mat as out_saved.alternative_lambda_models.
% They are intentionally not duplicated in a separate models folder.

%% Save figures separately

% Figure folders are created only when at least one valid graphics handle is
% available. This avoids empty and misleading figure directories in Live
% Script runs that intentionally display figures without exporting them.
if save_figures && isfield(out, 'figures') && isstruct(out.figures)
    if isfield(out.figures, 'overview') && isstruct(out.figures.overview)
        saved = saveOneFigure(saved, out.figures.overview, 'curves', ...
            paths.figures_overview, 'alignment_curves');
        saved = saveOneFigure(saved, out.figures.overview, 'maps', ...
            paths.figures_overview, 'alignment_maps');
    end
    saved = saveOneFigure(saved, out.figures, 'lambda_selection', ...
        paths.figures_diagnostics_metrics, 'lambda_selection_diagnostic');
    saved = saveOneFigure(saved, out.figures, 'identity_competition', ...
        paths.figures_diagnostics_metrics, 'identity_competition');

    if isfield(out.figures, 'metrics') && isstruct(out.figures.metrics)
        saved = saveOneFigure(saved, out.figures.metrics, 'nrmse', ...
            paths.figures_diagnostics_metrics, 'nrmse_raw_affine_final');
    end

    if isfield(out.figures, 'convergence') && ...
            isstruct(out.figures.convergence)
        saved = saveOneFigure(saved, out.figures.convergence, 'iterations', ...
            paths.figures_diagnostics_metrics, 'nptw_iterations');
        saved = saveOneFigure(saved, out.figures.convergence, 'status', ...
            paths.figures_diagnostics_metrics, 'nptw_status');
    end

    if isfield(out.figures, 'sample_diagnostic') && ...
            isstruct(out.figures.sample_diagnostic)
        sampleFields = fieldnames(out.figures.sample_diagnostic);
        for i = 1:numel(sampleFields)
            fieldName = sampleFields{i};
            saved = saveOneFigure(saved, out.figures.sample_diagnostic, ...
                fieldName, paths.figures_diagnostics_samples, ...
                ['sample_diagnostic_' fieldName]);
        end
    end

    if isfield(out.figures, 'rejected')
        saved = saveFigureVector(saved, out.figures.rejected, ...
            paths.figures_diagnostics_rejected, 'rejected_sample');
    end
end

%% Metadata and file index

saved.run_metadata_txt = fullfile(paths.config, 'run_metadata.txt');
writeRunMetadata(saved.run_metadata_txt, config, out);

saved.saved_files_csv = fullfile(paths.summary, 'saved_files.csv');
writeSavedFilesIndex(saved, saved.saved_files_csv);

fprintf('\nSignalAlign results saved to:\n%s\n', paths.root);

end


function tf = hasSavableFigures(out)
tf = false;
if ~isfield(out, 'figures') || ~isstruct(out.figures)
    return;
end
tf = containsGraphicsHandle(out.figures);
end

function tf = containsGraphicsHandle(value)
if isgraphics(value)
    tf = any(isgraphics(value(:)));
    return;
end
if isstruct(value)
    tf = false;
    names = fieldnames(value);
    for i = 1:numel(names)
        if containsGraphicsHandle(value.(names{i}))
            tf = true;
            return;
        end
    end
    return;
end
if iscell(value)
    tf = false;
    for i = 1:numel(value)
        if containsGraphicsHandle(value{i})
            tf = true;
            return;
        end
    end
    return;
end
tf = false;
end

function saved = saveOneFigure(saved, parent, fieldName, folder, baseName)
if ~isfield(parent, fieldName)
    return;
end
h = parent.(fieldName);
valid = ~isempty(h) && any(isgraphics(h(:)));
if ~valid
    return;
end
h = h(find(isgraphics(h(:)), 1, 'first'));
figPath = fullfile(folder, [baseName '.fig']);
pngPath = fullfile(folder, [baseName '.png']);
savefig(h, figPath);
exportgraphics(h, pngPath, 'Resolution', 300);
saved.([baseName '_fig']) = figPath;
saved.([baseName '_png']) = pngPath;
end


function saved = saveFigureVector(saved, handles, folder, baseName)
validHandles = handles(isgraphics(handles));
for i = 1:numel(validHandles)
    stem = sprintf('%s_%03d', baseName, i);
    figPath = fullfile(folder, [stem '.fig']);
    pngPath = fullfile(folder, [stem '.png']);
    savefig(validHandles(i), figPath);
    exportgraphics(validHandles(i), pngPath, 'Resolution', 300);
    saved.([stem '_fig']) = figPath;
    saved.([stem '_png']) = pngPath;
end
end

function T = convertSummaryToTable(summaryData)
if istable(summaryData)
    T = summaryData;
elseif isstruct(summaryData)
    names = string(fieldnames(summaryData));
    values = strings(numel(names), 1);
    for k = 1:numel(names)
        values(k) = valueToString(summaryData.(char(names(k))));
    end
    T = table(names, values, 'VariableNames', {'Variable', 'Value'});
else
    T = table("summary", valueToString(summaryData), ...
        'VariableNames', {'Variable', 'Value'});
end
end

function writeRunMetadata(filename, config, out)
fid = fopen(filename, 'w');
if fid < 0
    error('Could not create metadata file: %s', filename);
end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, 'SignalAlign run metadata\n');
fprintf(fid, '========================\n\n');
fprintf(fid, 'Created at: %s\n', string(datetime('now')));
fprintf(fid, 'MATLAB version: %s\n', version);
if isfield(config, 'input_file')
    fprintf(fid, 'Input file: %s\n', string(config.input_file));
end
if isfield(config, 'output_folder')
    fprintf(fid, 'Output folder: %s\n', string(config.output_folder));
end
if isfield(out, 'selected_lambda2')
    fprintf(fid, 'Selected λ2: %.12g\n', out.selected_lambda2);
end
if isfield(out, 'lambda_resolution') && ...
        isfield(out.lambda_resolution, 'source')
    fprintf(fid, 'Lambda source: %s\n', string(out.lambda_resolution.source));
end
end

function writeSavedFilesIndex(saved, filename)
fields = fieldnames(saved);
names = strings(0, 1);
files = strings(0, 1);
for k = 1:numel(fields)
    value = saved.(fields{k});
    if ischar(value) || (isstring(value) && isscalar(value))
        value = string(value);
        if strlength(value) > 0
            names(end+1, 1) = string(fields{k}); %#ok<AGROW>
            files(end+1, 1) = value; %#ok<AGROW>
        end
    end
end
writetable(table(names, files, 'VariableNames', {'name', 'path'}), filename);
end

function str = valueToString(value)
if isempty(value)
    str = "";
elseif isstring(value)
    str = strjoin(value(:).', " ");
elseif ischar(value)
    str = string(value);
elseif isnumeric(value) || islogical(value)
    if isscalar(value)
        str = string(value);
    else
        str = "[" + strjoin(string(value(:).'), " ") + "]";
    end
elseif isdatetime(value)
    str = string(value);
else
    str = strip(string(evalc('disp(value)')));
end
end
