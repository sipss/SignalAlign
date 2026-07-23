function resolved = resolveLambda2Selection(selection)
%RESOLVELAMBDA2SELECTION Resolve the final global lambda2 decision.
%
% resolved = signalalign.resolveLambda2Selection(selection) converts the
% candidate set produced by selectLambda2FromCohortGeometry into one lambda2
% used by the final NPTW model.
%
% A finite preferred_lambda is accepted as a unique automatic decision. If
% no preferred value is available and one candidate remains, that candidate
% is selected. If several candidates remain, the largest lambda2 is chosen
% as the conservative ambiguity default because it imposes the strongest
% regularization among the admissible solutions. An empty candidate set is
% treated as an error.
%
% Input:
%   selection - Structure with preferred_lambda and/or final_lambdas.
%
% Output:
%   resolved  - Structure with selected_lambda2, source, ambiguous,
%               final_candidates, alternatives and user_override.
%
% See also: signalalign.selectLambda2FromCohortGeometry,
%   signalalign.runTwoStageAlignment

preferred = NaN;
if isfield(selection,'preferred_lambda') && isscalar(selection.preferred_lambda) ...
        && isfinite(selection.preferred_lambda) && selection.preferred_lambda>0
    preferred = selection.preferred_lambda;
end
candidates=[];
if isfield(selection,'final_lambdas'), candidates=selection.final_lambdas(:); end
candidates=unique(candidates(isfinite(candidates)&candidates>0),'sorted');

if isfinite(preferred)
    selected=preferred; source="automatic_unique"; ambiguous=false;
    if isempty(candidates), candidates=selected; end
elseif numel(candidates)==1
    selected=candidates(1); source="automatic_single_candidate"; ambiguous=false;
elseif numel(candidates)>1
    selected=max(candidates); source="conservative_ambiguity_default"; ambiguous=true;
    warning('SignalAlign:AmbiguousLambda2Selection', ...
        ['λ2 selection is ambiguous. Candidates: %s. Using the most ', ...
         'rigid candidate, λ2 = %.6g. Review alternatives visually.'], ...
         mat2str(candidates'),selected);
else
    error('No valid λ2 candidate was produced.');
end
alternatives=candidates(abs(log10(candidates)-log10(selected))>1e-10);
resolved=struct('selected_lambda2',selected,'source',source, ...
    'ambiguous',ambiguous,'final_candidates',candidates, ...
    'alternatives',alternatives,'user_override',false);
end
