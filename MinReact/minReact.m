function [Jmin, minReactNo, info] = minReact(model, GrowthRateCutoff, tol, eliList, RxnClasses)
% MINREACT Identifies the minimal reactome(s) of a COBRA model while keeping
% at least GrowthRateCutoff x wild-type growth (Sambamoorthy & Raman 2020),
% adapted for MATLAB R2019b + COBRA Toolbox 3 + Gurobi.
%
% USAGE:
%    [Jmin, minReactNo] = minReact(model, GrowthRateCutoff, tol, eliList)
%    [Jmin, minReactNo, info] = minReact(model, GrowthRateCutoff, tol, eliList, RxnClasses)
%
% INPUTS:
%    model             COBRA model (solver must already be set by the caller)
%    GrowthRateCutoff  fraction of WT growth the MRM must keep (default 1)
%    tol               flux above which a reaction counts as active (default 1e-8, max 1e-8)
%    eliList           reactions that are always KEPT in the minimal reactome
%                      (never closed, never knocked out, always in Jmin)
%                      default: the ATP maintenance reaction found in the model
%    RxnClasses        (optional) pFBALocal output computed earlier for the SAME model
%                      and cutoff; pass info.RxnClasses from a previous call to skip
%                      pFBALocal (the classes do not depend on eliList)
%
% OUTPUTS:
%    Jmin              m x n 0/1 matrix, one row per minimal reactome found
%    minReactNo        number of reactions in each minimal reactome (NaN if none)
%    info              struct: RxnClasses (reuse for another eliList), LooplessFallback
%                      (true if pFBALocal fell back to plain FVA), JnzAll / JnzRxns
%                      (EVERY viable candidate and its size, not only the smallest)
%
% CHANGES 2026-11-29 (see review doc):
%  - No changeCobraSolver / changeCobraSolverParams / warning('off') here: the
%    pipeline sets Gurobi once, and global MILP params leaked into the whole session.
%  - eliList reactions are now KEPT in every candidate (forced into Jnz) instead of
%    requiring non-zero flux in a zero-norm solution. The old test rejected every
%    candidate for the extended list (all EX_ + transport) and for ATPM with lb = 0.
%  - Growth acceptance uses a relative tolerance (same rule as get_minimal_reactome);
%    biomass lb is set to cutoff*WT*(1-1e-6) so cutoff 1.0 is not numerically infeasible.
%  - The base (no knock-out) candidate goes through the same checks as the others.
%  - MLE reactions are closed again, as in the published algorithm (eliList excluded).
%  - Default eliList includes DM_atp_c_ (AGORA2 name) and uses a stable order.
%
% CHANGES 2026-12-03:
%  - Optional RxnClasses input (reuse pFBALocal between arms with the same cutoff).
%  - Third output 'info': RxnClasses, LooplessFallback flag, and all viable
%    candidates (JnzAll, JnzRxns), so alternatives larger than the minimum are kept.

REL_TOL = 1e-4;   % relative growth tolerance, must match get_minimal_reactome
ABS_TOL = 1e-7;   % absolute growth tolerance, must match get_minimal_reactome

if ~exist('GrowthRateCutoff', 'var') || isempty(GrowthRateCutoff)
    GrowthRateCutoff = 1;
end
if ~exist('tol', 'var') || isempty(tol) || tol > 1e-8
    tol = 1e-8;
end
if ~exist('eliList', 'var') || isempty(eliList)
    atp_candidates = {'ATPM', 'DM_atp_c_', 'rxn00062', 'NGAM', 'ATPM_c', 'maintenance'};
    found_atpm = intersect(atp_candidates, model.rxns, 'stable');
    if ~isempty(found_atpm)
        eliList = found_atpm(1);
    else
        eliList = {};
    end
end
eliList = cellstr(eliList(:));

nRxns = numel(model.rxns);

info = struct('RxnClasses', [], 'LooplessFallback', false, ...
    'JnzAll', zeros(0, nRxns), 'JnzRxns', zeros(0, 1));

% Wild-type growth
solnWT = optimizeCbModel(model, 'max', 'one');
if isempty(solnWT) || ~isfield(solnWT, 'stat') || solnWT.stat ~= 1 || isempty(solnWT.f) ...
        || ~isfinite(solnWT.f) || solnWT.f < 1e-6
    warning('minReact:Extinction', 'Model has no viable baseline growth on this diet.');
    Jmin = [];
    minReactNo = NaN;
    return;
end

targetGrowth = GrowthRateCutoff * solnWT.f;
acceptGrowth = max(targetGrowth * (1 - REL_TOL) - ABS_TOL, 1e-6);

modelNew = model;
bioIdx = find(model.c ~= 0);
modelNew.lb(bioIdx) = targetGrowth * (1 - 1e-6);

if ~isfield(modelNew, 'rules')
    modelNew = generateRules(modelNew);
end

% Protected reactions (indices); warn about names that are not in the model
[isPresent, rxnsNotToRemove] = ismember(eliList, model.rxns);
if any(~isPresent)
    warning('minReact:MissingProtectedRxn', '%d eliList reaction(s) not found in the model and ignored.', sum(~isPresent));
end
rxnsNotToRemove = rxnsNotToRemove(isPresent);
rxnsNotToRemove = rxnsNotToRemove(:);
protectMask = false(nRxns, 1);
protectMask(rxnsNotToRemove) = true;

% pFBA reaction classes
if ~exist('RxnClasses', 'var') || isempty(RxnClasses)
    RxnClasses = pFBALocal(modelNew, 'geneoption', 0, 'tol', tol);
end
info.RxnClasses = RxnClasses;
if isfield(RxnClasses, 'LooplessFallback')
    info.LooplessFallback = logical(RxnClasses.LooplessFallback);
end

pFBAOpt_Rxns  = local_ids(RxnClasses.pFBAOpt_Rxns, model.rxns);
Blocked_Rxns  = local_ids(RxnClasses.Blocked_Rxns, model.rxns);
ZeroFlux_Rxns = local_ids(RxnClasses.ZeroFlux_Rxns, model.rxns);
MLE_Rxns      = local_ids(RxnClasses.MLE_Rxns, model.rxns);

% Close zero-flux, blocked and MLE reactions, except protected ones
RxnsToRemove = setdiff([ZeroFlux_Rxns; Blocked_Rxns; MLE_Rxns], rxnsNotToRemove);
modelNew.lb(RxnsToRemove) = 0;
modelNew.ub(RxnsToRemove) = 0;

pFBAOpt_Rxns = setdiff(pFBAOpt_Rxns, rxnsNotToRemove);

JnzAll  = zeros(0, nRxns);
JnzRxns = zeros(0, 1);

% Candidate 0: the network itself (no knock-out); then one knock-out per pFBA-optimal reaction
for k = 0:numel(pFBAOpt_Rxns)
    modelMod = modelNew;
    if k > 0
        modelMod.lb(pFBAOpt_Rxns(k)) = 0;
        modelMod.ub(pFBAOpt_Rxns(k)) = 0;
    end

    % Zero-norm (capped-L1 approximation, solved as LPs by optimizeCbModel)
    solnMod = optimizeCbModel(modelMod, 'max', 'zero');
    if ~isfield(solnMod, 'x') || isempty(solnMod.x) || ~(solnMod.stat == 1 || solnMod.stat == 3)
        continue;
    end

    Jnz = abs(solnMod.x(1:nRxns)) > tol;
    Jnz = Jnz | protectMask;          % protected reactions are always kept

    % Viability of the reduced network
    modelMod.lb(~Jnz) = 0;
    modelMod.ub(~Jnz) = 0;
    modelMod.lb(bioIdx) = 0;          % test growth freely, then compare with the target
    solnModNew = optimizeCbModel(modelMod, 'max', 'one');

    if isfield(solnModNew, 'f') && ~isempty(solnModNew.f) && solnModNew.stat == 1 ...
            && solnModNew.f >= acceptGrowth
        JnzAll(end+1, :) = double(Jnz(:))'; %#ok<AGROW>
        JnzRxns(end+1, 1) = sum(Jnz);       %#ok<AGROW>
    end
end

info.JnzAll  = JnzAll;
info.JnzRxns = JnzRxns;

if isempty(JnzRxns)
    warning('minReact:NoMRM', 'No feasible minimal reactome found.');
    Jmin = [];
    minReactNo = NaN;
    return;
end

minReactNo = min(JnzRxns);
Jmin = unique(JnzAll(JnzRxns == minReactNo, :), 'rows');
end

function ids = local_ids(names, allRxns)
% Map reaction names to indices (names not found are dropped)
if isempty(names)
    ids = zeros(0, 1);
    return;
end
[tf, loc] = ismember(cellstr(names(:)), allRxns);
ids = loc(tf);
ids = ids(:);
end
