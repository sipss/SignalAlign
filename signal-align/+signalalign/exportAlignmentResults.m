function exported = exportAlignmentResults(out, config)
%EXPORTALIGNMENTRESULTS Create a stable user-facing result structure.
%
% exported = signalalign.exportAlignmentResults(out)
% exported = signalalign.exportAlignmentResults(out, config)
%
% reorganizes the internal output structure produced by
% signalalign.runTwoStageAlignment into a simplified and more stable
% structure intended for visualization, reporting, saving and downstream
% analysis.
%
% This function does not perform alignment, recompute warps or modify the
% numerical results. It only extracts and reorganizes selected fields from
% the SignalAlign pipeline output.
%
% The exported structure collects the main results of the two-stage
% workflow:
%
%   * raw input signals and signal axis
%   * affine prewarped signals and affine warps
%   * final aligned signals
%   * affine, fine and final total warps
%   * reference and fixed-anchor information
%   * λ2 cohort-sweep and selection information
%   * summary metrics and diagnostic tables
%
% Inputs:
%   out    - Output structure returned by
%            signalalign.runTwoStageAlignment.
%
%   config - Optional configuration structure. If omitted, the function
%            attempts to recover the configuration from out.config. If no
%            configuration is available, an empty structure is used.
%
% Output:
%   exported - User-facing structure containing metadata, configuration,
%              data matrices, reference information, affine and final warps,
%              metrics and diagnostics.
%
% Notes:
%   The internal structure returned by runTwoStageAlignment may evolve as
%   the toolbox develops. The exported structure is intended to provide a
%   more stable interface for examples, Live Scripts, saved results and
%   downstream analysis.
%
% See also:
%   signalalign.runTwoStageAlignment, signalalign.saveAlignmentResults

if nargin < 2 || isempty(config)
    if isfield(out, "config")
        config = out.config;
    else
        config = struct();
    end
end

exported = struct();

%% Metadata

exported.meta.created_at = datetime("now");
exported.meta.package = "SignalAlign";
exported.meta.description = "Two-stage chromatogram alignment export";

%% Configuration

exported.config = config;

%% Signal data

exported.data = struct();

exported.data.raw = getNestedFieldSafe(out, ["data", "signals"]);
exported.data.time = getNestedFieldSafe(out, ["data", "axis"]);

exported.data.prewarped = getNestedFieldSafe(out, ...
    ["prewarp_model", "prewarped_signals"]);

exported.data.aligned = getNestedFieldSafe(out, ...
    ["nptw_model", "aligned_signals"]);

%% Reference signal

exported.reference = struct();

exported.reference.index = getNestedFieldSafe(out, ...
    ["ref_model", "ref_local_idx"]);

exported.reference.signal = getNestedFieldSafe(out, ...
    ["ref_model", "reference_signal"]);

exported.reference.summary = getNestedFieldSafe(out, ...
    ["ref_model", "ref_summary"]);

exported.reference.candidates = getFieldSafe(out, ...
    ["ref_candidates"]);

%% Fixed anchors

exported.anchors = struct();

fixed_ref_early = getNestedFieldSafe(out, ...
    ["ref_model", "fixed_ref_early"]);

fixed_ref_late = getNestedFieldSafe(out, ...
    ["ref_model", "fixed_ref_late"]);

fixed_ref_early_axis = getNestedFieldSafe(out, ...
    ["ref_model", "fixed_ref_early_axis"]);

fixed_ref_late_axis = getNestedFieldSafe(out, ...
    ["ref_model", "fixed_ref_late_axis"]);

exported.anchors.fixed = [fixed_ref_early, fixed_ref_late];
exported.anchors.fixed_axis = [fixed_ref_early_axis, fixed_ref_late_axis];

exported.anchors.pair_details_all = getNestedFieldSafe(out, ...
    ["ref_model", "pair_details_all"]);

%% Affine slope model

exported.slope = getFieldSafe(out, ["slope_model"]);

%% λ2 cohort selection

exported.lambda = struct();

exported.lambda.selected = getFieldSafe(out, ...
    ["selected_lambda2"]);

if isempty(exported.lambda.selected)
    exported.lambda.selected = getNestedFieldSafe(out, ...
        ["nptw_model", "lambda2"]);
end

exported.lambda.grid = getNestedFieldSafe(out, ...
    ["lambda_sweep", "lambda_values"]);

exported.lambda.summary = getNestedFieldSafe(out, ...
    ["lambda_sweep", "summary"]);

exported.lambda.source = getNestedFieldSafe(out, ...
    ["lambda_resolution", "source"]);

exported.lambda.ambiguous = getNestedFieldSafe(out, ...
    ["lambda_resolution", "ambiguous"]);

exported.lambda.final_candidates = getNestedFieldSafe(out, ...
    ["lambda_resolution", "final_candidates"]);

exported.lambda.alternatives = getNestedFieldSafe(out, ...
    ["lambda_resolution", "alternatives"]);

exported.lambda.user_override = getNestedFieldSafe(out, ...
    ["lambda_resolution", "user_override"]);

exported.lambda.selection = getFieldSafe(out, ...
    ["lambda_selection"]);

exported.lambda.diagnostics = getFieldSafe(out, ...
    ["lambda_diagnostics"]);

%% Alignment results

exported.alignment = struct();

exported.alignment.affine_warps = getNestedFieldSafe(out, ...
    ["prewarp_model", "warps"]);

exported.alignment.fine_warps = getNestedFieldSafe(out, ...
    ["nptw_model", "fine_warps"]);

exported.alignment.total_warps = getNestedFieldSafe(out, ...
    ["nptw_model", "total_warps"]);

exported.alignment.prewarp_details = getNestedFieldSafe(out, ...
    ["prewarp_model", "details"]);

exported.alignment.nptw_details = getNestedFieldSafe(out, ...
    ["nptw_model", "details"]);

%% Peak detection results

exported.peaks = getFieldSafe(out, ["peak_tables"]);

%% Metrics and diagnostics

exported.metrics = getFieldSafe(out, ["summary"]);

exported.diagnostics = struct();

exported.diagnostics.prewarp_details = exported.alignment.prewarp_details;
exported.diagnostics.nptw_details = exported.alignment.nptw_details;
exported.diagnostics.lambda_selection = exported.lambda.selection;
exported.diagnostics.lambda_geometry = exported.lambda.diagnostics;
exported.diagnostics.slope = exported.slope;
exported.diagnostics.stage_metrics = getFieldSafe(out, ["stage_metrics"]);

%% Compact global summary

exported.summary = buildExportSummary(exported);

end

function value = getFieldSafe(s, candidateNames)
%GETFIELDSAFE Return the first available field from a structure.
%
% value = getFieldSafe(s, candidateNames) checks the field names listed in
% candidateNames and returns the first one found in structure s. If none of
% the fields is available, an empty value is returned.

value = [];

if isempty(s) || ~isstruct(s)
    return;
end

for k = 1:numel(candidateNames)
    name = char(candidateNames(k));
    if isfield(s, name)
        value = s.(name);
        return;
    end
end

end

function value = getNestedFieldSafe(s, path)
%GETNESTEDFIELDSAFE Return a nested field without throwing an error.
%
% value = getNestedFieldSafe(s, path) follows the field path specified by
% path and returns the corresponding value when all fields exist. If any
% field is missing, an empty value is returned.

value = [];

if isempty(s) || ~isstruct(s)
    return;
end

tmp = s;

for k = 1:numel(path)
    name = char(path(k));

    if isstruct(tmp) && isfield(tmp, name)
        tmp = tmp.(name);
    else
        return;
    end
end

value = tmp;

end

function summary = buildExportSummary(exported)
%BUILDEXPORTSUMMARY Build a compact summary from the exported structure.
%
% summary = buildExportSummary(exported) extracts the main scalar values
% that are useful for quick reporting, including the selected lambda2 value,
% reference index, fixed anchors and final alignment metrics when available.

summary = struct();

summary.selected_lambda = exported.lambda.selected;
summary.lambda_selection_source = exported.lambda.source;
summary.lambda_selection_ambiguous = exported.lambda.ambiguous;
summary.lambda_final_candidates = exported.lambda.final_candidates;
summary.lambda_alternatives = exported.lambda.alternatives;

summary.reference_index = exported.reference.index;
summary.fixed_anchors = exported.anchors.fixed;
summary.fixed_anchors_axis = exported.anchors.fixed_axis;

summary.n_signals = size(exported.data.raw, 1);
summary.n_time = size(exported.data.raw, 2);

metrics = exported.metrics;

if istable(metrics)

    if any(strcmp(metrics.Properties.VariableNames, "median_corr_final"))
        summary.median_corr_final = metrics.median_corr_final;
    elseif any(strcmp(metrics.Properties.VariableNames, "corr_final"))
        summary.median_corr_final = median(metrics.corr_final, "omitnan");
    end

    if any(strcmp(metrics.Properties.VariableNames, "median_nrmse_final"))
        summary.median_nrmse_final = metrics.median_nrmse_final;
    elseif any(strcmp(metrics.Properties.VariableNames, "nrmse_final"))
        summary.median_nrmse_final = median(metrics.nrmse_final, "omitnan");
    end

    if any(strcmp(metrics.Properties.VariableNames, "accepted_fraction"))
        summary.accepted_fraction = metrics.accepted_fraction;
    elseif any(strcmp(metrics.Properties.VariableNames, "accepted"))
        summary.accepted_fraction = mean(metrics.accepted, "omitnan");
    end

elseif isstruct(metrics)

    if isfield(metrics, "median_corr_final")
        summary.median_corr_final = metrics.median_corr_final;
    end

    if isfield(metrics, "median_nrmse_final")
        summary.median_nrmse_final = metrics.median_nrmse_final;
    end

    if isfield(metrics, "accepted_fraction")
        summary.accepted_fraction = metrics.accepted_fraction;
    end

end

end