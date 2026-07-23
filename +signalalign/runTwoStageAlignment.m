function out = runTwoStageAlignment(config)
%RUNTWOSTAGEALIGNMENT Run the complete SignalAlign alignment pipeline.
%
% out = signalalign.runTwoStageAlignment(config) runs the complete
% SignalAlign workflow for one-dimensional chromatographic signal
% alignment.
%
% This function acts as the main orchestration routine of the toolbox. 
% It coordinates the successive stages of the SignalAlign pipeline:
%
%   1. Load the input signal matrix
%   2. Detect chromatographic peaks
%   3. Select candidate reference signals
%   4. Select the final reference signal and fixed anchor peaks
%   5. Estimate the global affine slope band
%   6. Run the affine prewarp stage as a global initialization
%   7. Sweep candidate λ2 values over the complete cohort
%   8. Select a global λ2 from cohort ridge geometry
%   9. Apply identity competition once and compute final diagnostics
%
% In the SignalAlign workflow, the affine prewarp provides a constrained
% global initialization based on the selected reference, fixed anchors and
% geometric restrictions. The NPTW stage is then used as a local flexible
% refinement. The λ2 parameter controls the curvature/smoothness
% regularization of the non-parametric warp.
%
% Input:
%   config - Configuration structure returned by signalalign.defaultConfig.
%            The field config.input_file must point to a valid CSV file.
%
% Output:
%   out - Structure containing the input data, detected peaks, reference
%         model, affine prewarp model, cohort lambda2 selection, NPTW results,
%         summary metrics and diagnostic information.
%
% Notes:
%   The input CSV file must contain the signal axis in the first row and
%   one signal per subsequent row.
%
% See also:
%   signalalign.defaultConfig, signalalign.runAffinePrewarpStage,
%   signalalign.runNPTWStage, signalalign.exportAlignmentResults

if nargin < 1 || isempty(config)
    config = signalalign.defaultConfig();
end

if isempty(config.input_file)
    error('config.input_file must be specified.');
end

fprintf('\nSignalAlign two-stage alignment\n');
fprintf('Input file: %s\n',config.input_file);

%% Load data

fprintf('\nLoading data...\n');

data = signalalign.loadMatrixCsv( ...
    config.input_file);

fprintf('Loaded %d signals\n', ...
    size(data.signals,1));

fprintf('Signal length = %d\n', ...
    size(data.signals,2));

%% Detect peaks

fprintf('\nDetecting peaks...\n');

peak_tables = ...
    signalalign.detectPeaksAll( ...
        data.signals,...
        data.axis,...
        config.anchor);

fprintf('Peak detection finished\n');

%% Select reference candidates

fprintf('\nSelecting reference candidates...\n');

ref_candidates = ...
    signalalign.selectReferenceCandidates( ...
        data.signals, ...
        config.geometry);

fprintf('Preliminary reference index = %d\n', ...
    ref_candidates.prelim_ref_idx);

fprintf('Number of candidate references = %d\n', ...
    numel(ref_candidates.candidate_ref_idx));

%% Select reference signal and fixed anchors

fprintf('\nSelecting reference and fixed anchors...\n');

nTime = size(data.signals,2);

axis_index = (1:nTime)';

ref_model = ...
    signalalign.selectReferenceAndFixedAnchors( ...
        data.signals,...
        peak_tables,...
        ref_candidates,...
        axis_index,...
        config.geometry,...
        config.anchor);

fprintf('Selected reference = %d\n', ...
    ref_model.ref_local_idx);

fprintf('Fixed anchors = [%d %d]\n', ...
    ref_model.fixed_ref_early,...
    ref_model.fixed_ref_late);

%% Estimate global affine slope band

fprintf('\nEstimating global slope band...\n');

slope_model = ...
    signalalign.estimateSlopeBand( ...
        data.signals,...
        peak_tables,...
        ref_model,...
        ref_candidates,...
        axis_index,...
        config.geometry,...
        config.anchor);

fprintf('Global slope median = %.5f\n', ...
    slope_model.slope_band.median);

fprintf('Global slope band = [%.5f %.5f]\n', ...
    slope_model.slope_band.low,...
    slope_model.slope_band.high);

%% Run affine prewarp stage

if config.verbose
    fprintf('\nRunning affine prewarp stage...\n');
end

geometry_config = config.geometry;

if isfield(config, 'debug')
    geometry_config.debug = logical(config.debug);
else
    geometry_config.debug = false;
end

prewarp_model = ...
    signalalign.runAffinePrewarpStage( ...
        data.signals, ...
        peak_tables, ...
        ref_model, ...
        slope_model, ...
        geometry_config, ...
        config.anchor);

if config.verbose
    fprintf('Affine prewarp completed\n');
end

%% Select λ2

selection_enabled = true;
if isfield(config, 'lambda_selection') && ...
        isfield(config.lambda_selection, 'enable')
    selection_enabled = logical(config.lambda_selection.enable);
end

if selection_enabled
    lambda_values = config.lambda_selection.lambda_values;
    selection_options = config.lambda_selection;

    fprintf('\nRunning cohort-wide λ2 sweep...\n');

    lambda_sweep = signalalign.runLambda2CohortSweep( ...
        data.signals, prewarp_model, ref_model, lambda_values, config.nptw);

    lambda_sweep.config = config;
    lambda_sweep.data = data;
    lambda_sweep.reference_idx = ref_model.ref_local_idx;

    fprintf('\nAnalyzing cohort geometry across λ2...\n');
    lambda_diagnostics = signalalign.analyzeLambda2CohortGeometry( ...
        lambda_sweep, lambda_values);

    fprintf('\nSelecting the global λ2...\n');
    lambda_selection = signalalign.selectLambda2FromCohortGeometry( ...
        lambda_diagnostics, selection_options);
    resolved_lambda = signalalign.resolveLambda2Selection(lambda_selection);

    lambda2 = resolved_lambda.selected_lambda2;
    selected_idx = locate_lambda(lambda_values, lambda2);
    nptw_model_before_identity = lambda_sweep.models{selected_idx};

    alternative_models = struct('lambda2', {}, 'model', {});
    for i = 1:numel(resolved_lambda.alternatives)
        alt_lambda = resolved_lambda.alternatives(i);
        alt_idx = locate_lambda(lambda_values, alt_lambda);
        alternative_models(i).lambda2 = alt_lambda;
        alternative_models(i).model = lambda_sweep.models{alt_idx};
    end

    lambda_sweep_compact = lambda_sweep;
    if isfield(lambda_sweep_compact, 'models')
        lambda_sweep_compact = rmfield(lambda_sweep_compact, 'models');
    end
    lambda_sweep_compact.save_full_models = false;
else
    if ~isfield(config, 'nptw') || ~isfield(config.nptw, 'lambda2') || ...
            isempty(config.nptw.lambda2)
        error(['config.nptw.lambda2 must be specified when ', ...
            'config.lambda_selection.enable is false.']);
    end

    lambda2 = config.nptw.lambda2;
    fprintf('\nUsing manual λ2 = %.5g\n', lambda2);

    nptw_model_before_identity = signalalign.runNPTWStage( ...
        data.signals, prewarp_model, ref_model, lambda2, config.nptw);

    lambda_sweep_compact = struct();
    lambda_sweep_compact.lambda_values = lambda2;
    lambda_sweep_compact.summary = table();
    lambda_sweep_compact.sample_metrics = table();
    lambda_sweep_compact.save_full_models = false;

    lambda_diagnostics = struct();
    lambda_selection = struct();
    lambda_selection.preferred_lambda = lambda2;
    lambda_selection.final_lambdas = lambda2;
    lambda_selection.selection_ambiguity = false;
    lambda_selection.selection_reason = "Manual λ2 override.";

    resolved_lambda = struct();
    resolved_lambda.selected_lambda2 = lambda2;
    resolved_lambda.source = "manual_override";
    resolved_lambda.ambiguous = false;
    resolved_lambda.final_candidates = lambda2;
    resolved_lambda.alternatives = [];
    resolved_lambda.user_override = true;

    alternative_models = struct('lambda2', {}, 'model', {});
end

nptw_model = nptw_model_before_identity;

fprintf('\nSelected λ2 = %.5g\n', lambda2);
fprintf('Selection source: %s\n', resolved_lambda.source);

%% Apply identity competition once to the selected global solution

if isfield(config,'identity_competition') && ...
        isfield(config.identity_competition,'enable') && ...
        config.identity_competition.enable

    fprintf('\nRunning final identity competition...\n');

    temp = struct();
    temp.data = data;
    temp.peak_tables = peak_tables;
    temp.ref_model = ref_model;
    temp.slope_model = slope_model;
    temp.prewarp_model = prewarp_model;

    nptw_model = signalalign.applyIdentityCompetition( ...
        temp, nptw_model_before_identity, config);

    fprintf('Identity competition completed\n');
end

%% Build output structure

out = struct();
out.config = config;
out.data = data;
out.status = "completed";
out.peak_tables = peak_tables;
out.ref_candidates = ref_candidates;
out.ref_model = ref_model;
out.slope_model = slope_model;
out.prewarp_model = prewarp_model;
out.lambda_sweep = lambda_sweep_compact;
out.lambda_diagnostics = lambda_diagnostics;
out.lambda_selection = lambda_selection;
out.lambda_resolution = resolved_lambda;
out.selected_lambda2 = lambda2;
out.nptw_model_before_identity = nptw_model_before_identity;
out.nptw_model = nptw_model;
out.final_model = nptw_model;
out.alternative_lambda_models = alternative_models;
out.summary = signalalign.summarizeAlignmentResults(out);

% Compact per-sample metrics used by diagnostics and downstream reporting.
% These metrics compare only the three user-facing stages: raw, affine and
% final. They are stored in the result structure but are not shown
% automatically in the standard app interface.
out.stage_metrics = signalalign.computeAlignmentStageMetrics(out);

%% Stable user-facing export

out.exported = signalalign.exportAlignmentResults(out, config);

%% Standard and optional diagnostic figures

out.figures = struct();
out.figures.overview = struct();
out.figures.lambda_selection = gobjects(0);
out.figures.identity_competition = gobjects(0);

show_plots = isfield(config,'show_plots') && logical(config.show_plots);

if show_plots
    % The standard user-facing output contains only the two overview
    % figures: aligned curves and alignment maps (raw/prewarp/final).
    out.figures.overview = ...
        signalalign.plotFinalAlignmentOverview(out.exported);
end

% Lambda-selection and identity-competition figures are advanced
% diagnostics. They are disabled by default because the λ selector is
% based on multivariate cohort geometry rather than on a single curve with
% an obvious minimum or maximum.
diagnostics_enable = false;
show_lambda_diagnostic = false;
show_identity_diagnostic = false;

if isfield(config,'diagnostics') && isstruct(config.diagnostics)
    if isfield(config.diagnostics,'enable')
        diagnostics_enable = logical(config.diagnostics.enable);
    end
    if isfield(config.diagnostics,'show_lambda_selection')
        show_lambda_diagnostic = ...
            logical(config.diagnostics.show_lambda_selection);
    end
    if isfield(config.diagnostics,'show_identity_competition')
        show_identity_diagnostic = ...
            logical(config.diagnostics.show_identity_competition);
    end
end

if show_plots && diagnostics_enable
    if show_lambda_diagnostic
        out.figures.lambda_selection = ...
            signalalign.diagnostics.plotLambda2SelectionOverview(out);
    end

    if show_identity_diagnostic
        % The plotting function itself returns an empty graphics array when
        % identity competition did not modify any aligned signal.
        out.figures.identity_competition = ...
            signalalign.diagnostics.plotIdentityCompetitionOverview(out);
    end
end

end

function idx = locate_lambda(lambda_values,target)
lambda_values=lambda_values(:);
[d,idx]=min(abs(log10(lambda_values)-log10(target)));
if d>1e-10, error('λ2 %.6g was not found in the sweep.',target); end
end
