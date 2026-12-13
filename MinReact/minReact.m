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
%                      (every viable candidate and its size, not only the smallest)
%
% MODIFICATIONS RELATIVE TO THE ORIGINAL MinReact (see CHANGES.md):
%  - The solver and its parameters are not set here (no changeCobraSolver,
%    changeCobraSolverParams or warning('off')); the pipeline selects Gurobi once,
%    so no global MILP parameters persist in the session.
%  - eliList reactions are kept in every candidate (forced into Jnz) rather than
%    required to carry non-zero flux in a zero-norm solution; that requirement
%    rejected every candidate for the extended list (all EX_ and transport
%    reactions) and for ATPM with lb = 0.
%  - Growth acceptance uses a relative tolerance (same rule as get_minimal_reactome);
%    the biomass lb is set to cutoff*WT*(1-1e-6) so that a cutoff of 1.0 remains
%    numerically feasible.
%  - The base candidate (no knock-out) undergoes the same checks as the others.
%  - MLE reactions are closed, as in the published algorithm (eliList excluded).
%  - The default eliList includes DM_atp_c_ (AGORA2 name) and has a stable order.
%  - Optional RxnClasses input, so that pFBALocal results can be reused between arms
%    with the same cutoff.
%  - Third output 'info': RxnClasses, LooplessFallback flag and all viable
%    candidates (JnzAll, JnzRxns), so alternatives larger than the minimum are kept.
%  - Guard after closing blocked, zero-flux and MLE reactions: if growth is lost, the
%    MLE reactions required for growth are reopened (info.ReopenedRxns). This occurs
%    in low-growth models (e.g. Coprococcus catus on High_Fiber), where a required
%    reaction carries less than tol at the optimum.
%  - Candidate repair: if a reduced network fails, the fewest reactions with flux
%    below tol (largest first) are added back before the candidate is rejected.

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

info = struct('RxnClasses', [], 'LooplessFallback', false, 'ReopenedRxns', {{}}, ...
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
modelClosed = modelNew;
modelClosed.lb(RxnsToRemove) = 0;
modelClosed.ub(RxnsToRemove) = 0;

% Guard: at low growth an essential reaction can carry less flux than tol
% at the optimum (e.g. sink_PGPm1[c] in Coprococcus catus at 0.016 1/h), so FVA calls
% it MLE and closing it kills growth. If that happens, reopen the MLE reactions, then
% close them again one by one, keeping closed only those whose closure keeps growth.
info.ReopenedRxns = {};
if ~grows_enough(modelClosed, bioIdx, acceptGrowth)
    mleClosed = setdiff(MLE_Rxns, rxnsNotToRemove);
    modelTry  = modelClosed;
    modelTry.lb(mleClosed) = model.lb(mleClosed);
    modelTry.ub(mleClosed) = model.ub(mleClosed);
    if ~grows_enough(modelTry, bioIdx, acceptGrowth)
        % Last resort: close nothing (the zero-norm step below still removes reactions)
        modelTry = modelNew;
        mleClosed = RxnsToRemove;
    end
    reopened = [];
    for r = mleClosed(:)'
        t = modelTry; t.lb(r) = 0; t.ub(r) = 0;
        if grows_enough(t, bioIdx, acceptGrowth)
            modelTry = t;
        else
            reopened(end+1, 1) = r; %#ok<AGROW>
        end
    end
    info.ReopenedRxns = model.rxns(reopened);
    RxnsToRemove = setdiff(RxnsToRemove, reopened);
    warning('minReact:ReopenedRxns', '%d pre-closed reaction(s) were needed for growth and kept open: %s', ...
        numel(reopened), strjoin(info.ReopenedRxns(:)', ', '));
    modelClosed = modelTry;
end
modelNew = modelClosed;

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

    xMod = abs(solnMod.x(1:nRxns));
    Jnz = xMod > tol;
    Jnz = Jnz | protectMask;          % protected reactions are always kept

    % Viability of the reduced network
    modelBase = modelMod;
    modelMod.lb(~Jnz) = 0;
    modelMod.ub(~Jnz) = 0;
    modelMod.lb(bioIdx) = 0;          % test growth freely, then compare with the target
    solnModNew = optimizeCbModel(modelMod, 'max', 'one');

    % Repair: reactions with flux below tol (but not zero) can still be
    % needed at low growth. Add them back, largest flux first, as few as needed.
    if ~(isfield(solnModNew, 'f') && ~isempty(solnModNew.f) && solnModNew.stat == 1 ...
            && solnModNew.f >= acceptGrowth)
        small = find(~Jnz & xMod > 0);
        [~, ord] = sort(xMod(small), 'descend');
        small = small(ord);
        nOK = [];
        n = 1;
        while n <= numel(small)               % doubling search for a working count
            if reduced_grows(modelBase, Jnz, small(1:n), bioIdx, acceptGrowth), nOK = n; break; end
            if n == numel(small), break; end
            n = min(2 * n, numel(small));
        end
        if ~isempty(nOK)                      % binary search for the smallest count
            lo = floor(nOK / 2) + 1; hi = nOK;
            while lo < hi
                mid = floor((lo + hi) / 2);
                if reduced_grows(modelBase, Jnz, small(1:mid), bioIdx, acceptGrowth), hi = mid; else, lo = mid + 1; end
            end
            Jnz(small(1:hi)) = true;
            modelMod = modelBase;
            modelMod.lb(~Jnz) = 0;
            modelMod.ub(~Jnz) = 0;
            modelMod.lb(bioIdx) = 0;
            solnModNew = optimizeCbModel(modelMod, 'max', 'one');
        end
    end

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

function ok = grows_enough(m, bioIdx, acceptGrowth)
m.lb(bioIdx) = 0;
s = optimizeCbModel(m, 'max');
ok = isfield(s, 'f') && ~isempty(s.f) && s.stat == 1 && s.f >= acceptGrowth;
end

function ok = reduced_grows(m, Jnz, extra, bioIdx, acceptGrowth)
J = Jnz; J(extra) = true;
m.lb(~J) = 0; m.ub(~J) = 0;
ok = grows_enough(m, bioIdx, acceptGrowth);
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
