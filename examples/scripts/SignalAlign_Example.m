%% SignalAlign complete example: full ric workflow
%
% This example provides a complete, reusable template for running and
% interpreting SignalAlign. The ric cohort is used because it illustrates
% the normal workflow together with several informative safety mechanisms.
%
% The script covers:
%
%   1. Portable toolbox and data-location detection.
%   2. Configuration and execution of the complete two-stage pipeline.
%   3. Inspection of the selected reference and fixed affine anchors.
%   4. Review of the cohort-wide λ2 decision.
%   5. Raw, Affine and Final alignment overviews.
%   6. NRMSE improvement, convergence and validation outcomes.
%   7. Identity competition.
%   8. Detailed inspection of one informative sample.
%   9. Inspection of samples for which the affine result was retained.
%  10. Export of numerical results and MATLAB figures.
%
% The pipeline itself does not create figures automatically. This script
% creates each figure once, registers its handle in out.figures and saves
% everything through signalalign.saveAlignmentResults.

%% Locate the SignalAlign toolbox
%
% SignalAlign must already be available on the MATLAB path. The project root
% is obtained from the package location, so the example does not contain
% computer-specific absolute paths.

% Locate the repository from this example rather than from an arbitrary
% SignalAlign installation that may already be on the MATLAB path.
example_file = mfilename('fullpath');
assert(~isempty(example_file), ...
    'Run the complete example script, not an isolated section.');

example_folder = fileparts(example_file);
project_root = fileparts(fileparts(example_folder));

assert(isfile(fullfile(project_root,'+signalalign','defaultConfig.m')), ...
    'The example must remain under examples/scripts/ in SignalAlign.');

% Give precedence to the package shipped alongside this example.
addpath(project_root,'-begin');
config_function = which('signalalign.defaultConfig');
assert(strcmpi(char(config_function), ...
    fullfile(project_root,'+signalalign','defaultConfig.m')), ...
    'MATLAB resolved a different SignalAlign installation.');

% The standalone distribution stores ric.csv under data/. When SignalAlign
% is embedded in the benchmark, the input is under real_data/data/.
data_candidates = { ...
    fullfile(project_root,'data','ric.csv'), ...
    fullfile(fileparts(fileparts(project_root)), ...
        'real_data','data','ric.csv')};

input_file = '';
for i = 1:numel(data_candidates)
    if isfile(data_candidates{i})
        input_file = data_candidates{i};
        break
    end
end
assert(~isempty(input_file), ...
    ['Example data ric.csv were not found in the SignalAlign data folder ' ...
     'or the benchmark real_data/data folder.']);

fprintf('\nSignalAlign root folder:\n%s\n', project_root);
fprintf('Example data file:\n%s\n',input_file);
fprintf('\nSignalAlign function in use:\n');
which signalalign.runTwoStageAlignment -all

%% Configure the alignment

config = signalalign.defaultConfig();

config.input_file = input_file;

run_timestamp = char(datetime( ...
    'now', ...
    'Format', ...
    'yyyyMMdd_HHmmss'));

config.output_folder = fullfile( ...
    project_root, ...
    'results', ...
    ['example_ric_' run_timestamp]);

% Figures are created explicitly below.
config.show_plots = false;
config.diagnostics.enable = false;

assert( ...
    isfile(config.input_file), ...
    'Input file not found:\n%s', ...
    config.input_file);

fprintf('\n==========================================\n');
fprintf('SignalAlign complete example: ric\n');
fprintf('==========================================\n');
fprintf('Input file:\n%s\n', config.input_file);
fprintf('Output folder:\n%s\n', config.output_folder);

%% Run the complete SignalAlign pipeline
%
% The pipeline performs:
%
%   Raw signals
%       -> reference and fixed-anchor selection
%       -> constrained affine prewarp
%       -> cohort-wide λ2 sweep
%       -> cohort-level λ2 selection
%       -> NPTW with the selected λ2
%       -> identity competition
%       -> final sample-level validation

pipeline_timer = tic;
out = signalalign.runTwoStageAlignment(config);
elapsed_time = toc(pipeline_timer);

fprintf('\nPipeline completed in %.2f s.\n', elapsed_time);
fprintf('Selected λ2: %.6g\n', out.selected_lambda2);
fprintf('Selection source: %s\n', string(out.lambda_resolution.source));
fprintf('Ambiguous selection: %d\n', out.lambda_resolution.ambiguous);

%% Compute the numerical summaries

out.stage_metrics = signalalign.computeAlignmentStageMetrics(out);
out.summary = signalalign.summarizeAlignmentResults(out);

disp(out.summary);

%% Inspect the affine initialization
%
% SignalAlign first selects one reference chromatogram and two fixed
% reference anchors. These anchors define the global affine initialization.
% They do not need to solve the complete alignment problem; they provide a
% plausible starting point for the later local NPTW refinement.

fprintf('\nAffine initialization:\n');
fprintf('Reference sample: %d\n', out.ref_model.ref_local_idx);
fprintf('Early fixed reference anchor: %.6g\n', ...
    out.ref_model.fixed_ref_early_axis);
fprintf('Late fixed reference anchor: %.6g\n', ...
    out.ref_model.fixed_ref_late_axis);
fprintf('Anchor-pair selection method: %s\n', ...
    string(out.ref_model.anchor_pair_selection_method));

% Display the detected peaks of the selected reference together with the
% peaks used during anchor selection.
reference_idx = out.ref_model.ref_local_idx;
reference_signal = out.data.signals(reference_idx, :);
reference_peak_table = out.peak_tables{reference_idx};

peak_detection_figure = ...
    signalalign.diagnostics.plotPeakDetection( ...
        reference_signal, ...
        out.data.axis, ...
        reference_peak_table);

%% Review the cohort-wide λ2 decision
%
% SignalAlign evaluates the complete configured λ2 grid at cohort
% level. The selector identifies the admissible ridge of solutions and then
% resolves any remaining ambiguity conservatively.
%
% The complete sweep table is retained in out.lambda_sweep.summary. The
% smaller table below shows only the final candidate values.

lambda_sweep_table = out.lambda_sweep.summary;
lambda_candidates = out.lambda_resolution.final_candidates(:);

candidate_mask = ismember( ...
    lambda_sweep_table.lambda2, ...
    lambda_candidates);

lambda_candidate_table = lambda_sweep_table(candidate_mask, :);

fprintf('\nFinal λ2 candidates:\n');
disp(lambda_candidate_table);

if out.lambda_resolution.ambiguous
    fprintf(['The final candidate set was ambiguous. SignalAlign selected ' ...
        'the more strongly regularized admissible value: %.6g.\n'], ...
        out.selected_lambda2);
else
    fprintf('The cohort-level selector retained a unique value: %.6g.\n', ...
        out.selected_lambda2);
end

% Store the candidate table explicitly for later inspection.
out.lambda_candidate_table = lambda_candidate_table;

%% Inspect the complete alignment overview
%
% The map figure gives a cohort-level view of the Raw, Affine and Final
% stages. The curve figure overlays all chromatograms against the selected
% reference.
%
% A clean export structure is rebuilt immediately before plotting. This is
% the same robust pattern used by the Live Script version.

exported_overview = ...
    signalalign.exportAlignmentResults(out, config);

overview_figures = ...
    signalalign.plotFinalAlignmentOverview(exported_overview);

%% Compare Raw, Affine and Final NRMSE
%
% The affine stage should remove the dominant global deformation. NPTW then
% introduces the remaining smooth local correction. The Final distribution
% already includes identity competition and final validation.

[metric_figures, stage_metrics] = ...
    signalalign.plotMetricImprovement(out);

out.stage_metrics = stage_metrics;

fprintf('\nMedian NRMSE by stage:\n');
fprintf('Raw:    %.6f\n', median(stage_metrics.nrmse_raw, 'omitnan'));
fprintf('Affine: %.6f\n', median(stage_metrics.nrmse_affine, 'omitnan'));
fprintf('Final:  %.6f\n', median(stage_metrics.nrmse_final, 'omitnan'));

%% Inspect convergence and final validation
%
% Reaching the iteration limit does not automatically imply that a result
% is rejected. The final validation gate determines whether the NPTW
% candidate is accepted or whether the safer affine result is retained.

convergence_figures = ...
    signalalign.plotConvergenceSummary(out);

%% Inspect identity competition
%
% Identity competition is applied once, after the cohort-wide λ2 has
% been selected. It is a final sample-level safety mechanism, not part of
% λ2 selection.
%
% In ric, some affine initializations may be close to the identity. This is
% not necessarily a problem: when the initialization remains inside a useful
% basin of attraction, NPTW can still recover the remaining local
% misalignment.

identity_figure = ...
    signalalign.diagnostics.plotIdentityCompetitionOverview(out);

identity_table = table();
changed_identity_samples = zeros(0, 1);

if isfield(out.nptw_model, 'identity_competition') && ...
        istable(out.nptw_model.identity_competition)

    identity_table = out.nptw_model.identity_competition;

    if ismember( ...
            'selected_source', ...
            identity_table.Properties.VariableNames)

        changed_mask = ...
            string(identity_table.selected_source) ~= "identity";

        changed_identity_samples = ...
            identity_table.sample_idx(changed_mask);
    end

    fprintf('\nIdentity-competition decisions:\n');
    disp(identity_table);
else
    fprintf('\nNo identity-competition table was returned.\n');
end

out.identity_competition_table = identity_table;

%% Select and inspect one informative sample
%
% A sample changed by identity competition is preferred. If none was
% changed, the non-reference sample with the largest Final NRMSE is used.

if ~isempty(changed_identity_samples)
    diagnostic_sample_idx = changed_identity_samples(1);
    diagnostic_reason = 'changed by identity competition';
else
    details = out.nptw_model.details;
    valid_rows = ~startsWith(string(details.status), "reference");
    valid_indices = find(valid_rows);

    [~, local_idx] = max( ...
        details.nrmse_final(valid_rows), ...
        [], ...
        'omitnan');

    diagnostic_row = valid_indices(local_idx);
    diagnostic_sample_idx = details.sample_idx(diagnostic_row);
    diagnostic_reason = 'largest final NRMSE';
end

fprintf('\nDiagnostic sample: %d (%s).\n', ...
    diagnostic_sample_idx, ...
    diagnostic_reason);

sample_diagnostic_figures = ...
    signalalign.plotSampleAlignmentDiagnostics( ...
        out, ...
        diagnostic_sample_idx);

out.diagnostic_sample_idx = diagnostic_sample_idx;
out.diagnostic_sample_reason = diagnostic_reason;

%% Inspect samples for which the affine result was retained
%
% SignalAlign does not accept every NPTW candidate blindly. When the local
% refinement is less reliable than the affine initialization, the affine
% result is retained. For these samples, Affine and Final are expected to
% coincide.

[rejected_figures, rejected_sample_idx] = ...
    signalalign.plotRejectedSamples(out);

if isempty(rejected_sample_idx)
    fprintf('\nNo samples retained the affine result.\n');
else
    fprintf('\nSamples retaining the affine result:\n');
    disp(rejected_sample_idx(:).');
end

out.rejected_sample_idx = rejected_sample_idx;

%% Register and save all figures
%
% Do not call exportgraphics, print, saveas or savefig directly. The
% standard result exporter saves every registered handle once and creates
% the corresponding figures folders only when figures are present.

if ~isfield(out, 'figures') || ~isstruct(out.figures)
    out.figures = struct();
end

out.figures.peak_detection = peak_detection_figure;
out.figures.overview = overview_figures;
out.figures.metrics = metric_figures;
out.figures.convergence = convergence_figures;
out.figures.identity_competition = identity_figure;
out.figures.sample_diagnostic = sample_diagnostic_figures;
out.figures.rejected = rejected_figures;

saved = signalalign.saveAlignmentResults(out, config);

fprintf('\n========================================\n');
fprintf('Complete example finished successfully\n');
fprintf('========================================\n');
fprintf('Results and figures saved in:\n%s\n', saved.output_folder);

%% Interpretation
%
% The complete workflow should be interpreted as a sequence of complementary
% safeguards:
%
% * the affine prewarp removes the dominant global deformation;
% * cohort geometry selects one global λ2 without temporal
%   cross-validation;
% * NPTW performs the remaining smooth local correction;
% * identity competition revisits only difficult samples;
% * final validation retains the affine result when NPTW is not reliable.
%
% A good result is therefore not defined only by a lower median NRMSE. It
% should also combine plausible anchors, smooth warps, a high fraction of
% usable solutions and only selective intervention by the final safety
% mechanisms.
