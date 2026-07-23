function ref_candidates = selectReferenceCandidates(signals, geometry_config)
%SELECTREFERENCECANDIDATES Select preliminary reference candidates.
%
% ref_candidates = signalalign.selectReferenceCandidates(signals, geometry_config)
% selects a preliminary reference signal, a set of representative training
% samples and a set of candidate reference signals for the SignalAlign
% workflow.
%
% This function performs the first reference-selection steps before fixed
% anchor selection and affine prewarp estimation. It does not select anchor
% peaks and does not compute any warping function.
%
% The selection procedure combines:
%
%   1. blockwise medoid ranking of the input signals
%   2. selection of global training samples around the preliminary reference
%   3. construction of a candidate reference set
%
% Inputs:
%   signals         - Matrix of input signals, with one signal per row.
%
%   geometry_config - Geometry and reference-selection configuration
%                     structure. The following fields are used:
%                       n_ref_blocks
%                       n_training_samples
%                       n_reference_candidates
%
% Output:
%   ref_candidates  - Structure containing:
%                       prelim_ref_idx      preliminary reference index
%                       prelim_ref_summary  blockwise medoid ranking table
%                       training_idx        selected training sample indices
%                       candidate_ref_idx   candidate reference indices
%
% Notes:
%   The candidate reference set is later used together with detected peaks
%   to select the final reference signal and fixed anchor peaks. Those steps
%   are handled outside this function.
%
% See also:
%   signalalign.select_reference_blockwise_medoid_simple,
%   signalalign.select_global_training_samples,
%   signalalign.selectReferenceAndFixedAnchors

nSignals = size(signals,1);

n_ref_blocks = geometry_config.n_ref_blocks;

n_training_samples = ...
    min(geometry_config.n_training_samples,nSignals);

n_reference_candidates = ...
    min(geometry_config.n_reference_candidates,nSignals);

%% Preliminary reference ranking

[prelim_ref_idx, prelim_ref_summary] = ...
    signalalign.select_reference_blockwise_medoid_simple( ...
        signals, ...
        n_ref_blocks);

%% Training-sample selection

training_idx = ...
    signalalign.select_global_training_samples( ...
        signals, ...
        prelim_ref_idx, ...
        n_training_samples);

%% Candidate reference set

candidate_ref_idx = ...
    prelim_ref_summary.local_sample_idx( ...
        1:min(n_reference_candidates,height(prelim_ref_summary)));

candidate_ref_idx = unique( ...
    [prelim_ref_idx; candidate_ref_idx(:); training_idx(:)], ...
    'stable');

if numel(candidate_ref_idx) > n_reference_candidates
    candidate_ref_idx = candidate_ref_idx(1:n_reference_candidates);
end

%% Output structure

ref_candidates = struct();

ref_candidates.prelim_ref_idx = prelim_ref_idx;
ref_candidates.prelim_ref_summary = prelim_ref_summary;

ref_candidates.training_idx = training_idx;
ref_candidates.candidate_ref_idx = candidate_ref_idx;

end