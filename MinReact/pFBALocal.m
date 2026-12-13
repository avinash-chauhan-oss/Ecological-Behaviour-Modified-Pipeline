function [RxnClasses] = pFBALocal(model, varargin)
% PFBALOCAL Classifies model reactions into essential, pFBA-optimal, ELE, MLE,
% zero-flux and blocked classes using parsimonious FBA (used by minReact).
% Adapted for MATLAB R2019b + COBRA Toolbox 3 + Gurobi (no fastFVA / CPLEX).
%
% USAGE:
%    RxnClasses = pFBALocal(model, 'geneoption', 0, 'tol', 1e-8, 'loopMethod', 'LLC-NS')
%
% OPTIONS:
%    'geneoption'  0 = minimise all fluxes, 1 = only gene-associated fluxes (default 1)
%    'tol'         flux tolerance for zero / blocked (default 1e-6)
%    'loopMethod'  allowLoops argument passed to fluxVariability for steps 1, 3 and 4
%                  (default 'LLC-NS'). Step 5 always uses plain FVA (see below).
%
% OUTPUT FIELDS:
%    Essential_Rxns, pFBAOpt_Rxns, ELE_Rxns, MLE_Rxns, ZeroFlux_Rxns, Blocked_Rxns
%    LooplessFallback  true if any loopless FVA was infeasible and was rerun as plain FVA
%    FallbackSteps     names of the steps that fell back (cell array)
%
% MODIFICATIONS RELATIVE TO THE ORIGINAL MinReact (see CHANGES.md):
%  - Blocked reactions are identified with all exchanges open (original MinReact
%    behaviour), so "blocked" means blocked in any medium. The zero-flux FVA uses
%    the actual diet.
%  - The loop method is a parameter (default LLC-NS).
%  - netFlux is fixed with a relative tolerance.
%  - Option parsing works when the model has no rxnGeneMat.
%  - Step 4: the MLE FVA runs before biomass is fixed (fluxVariability at 100%
%    already holds biomass at its own optimum, as in RamanLab's "fix, then FVA"),
%    and biomass is then fixed with a relative tolerance for step 5.
%  - Step 5: the FVA minimises netFlux; maximising it would allow ELE reactions to
%    carry ~netTol of slack flux and be counted as pFBA-optimal.
%  - Step 5 uses plain FVA. The fluxMeasure row touches every reaction, so the
%    loopless preprocessing (findMinNull) would treat all exchanges as internal.
%    At the minimum-flux optimum no loop can carry flux, so plain FVA is exact.
%  - Step 5 checks MinimizedFlux.stat, classifies with clsTol = max(tol, 1e-6)
%    (solver feasibility level), uses > / <= so no reaction lands in both classes,
%    strips the _f/_b/_r suffixes of convertToIrreversible and drops netFlux.
%  - If a loopless FVA (steps 1, 3, 4) reports the model infeasible (LP growth
%    that needs an energy-generating cycle), that FVA is rerun as plain FVA and
%    RxnClasses.LooplessFallback is set so the pipeline can log it.

GeneOption = 1;
tol        = 1e-6;
loopMethod = 'LLC-NS';

if mod(numel(varargin), 2) ~= 0
    error('pFBALocal: invalid number of parameter/value inputs.');
end
for i = 1:2:numel(varargin)
    switch lower(varargin{i})
        case 'geneoption', GeneOption = varargin{i+1};
        case 'tol',        tol        = varargin{i+1};
        case 'loopmethod', loopMethod = varargin{i+1};
        otherwise
            % 'map', 'mapoutname', 'skipclass', 'verbose' are accepted but unused
    end
end

fallbackSteps = {};

% Reactions active in a pFBA solution can never be blocked or zero-flux
safeSol = optimizeCbModel(model, 'max', 'one');
if safeSol.stat == 1
    safeRxns = model.rxns(abs(safeSol.x) > 1e-9);
else
    safeRxns = {};
end

% 1. Blocked reactions: all exchanges opened (any medium)
exIdx = findExcRxns(model, 0, 0);
tempmodel = model;
tempmodel.lb(exIdx) = -1000;
tempmodel.ub(exIdx) = 1000;
[minF, maxF, fb] = fva_with_fallback(tempmodel, 0.001, 'max', loopMethod);
if fb, fallbackSteps{end+1} = 'blocked'; end
Blocked_Rxns = model.rxns(abs(maxF) < tol & abs(minF) < tol);
Blocked_Rxns = setdiff(Blocked_Rxns, safeRxns);

model = removeRxns(model, Blocked_Rxns);
if isfield(model, 'rxnGeneMat') && isfield(model, 'genes')
    Ind2Remove = find(~any(model.rxnGeneMat, 1));
    model.genes(Ind2Remove) = {'dead_end'};
end

% 2. Essential reactions
grRatio = singleRxnDeletion(model);
grRatio(isnan(grRatio)) = 0;
pFBAEssentialRxns = model.rxns(grRatio < tol);

% 3. Zero-flux reactions on the actual diet
[minF, maxF, fb] = fva_with_fallback(model, 0.001, 'max', loopMethod);
if fb, fallbackSteps{end+1} = 'zeroflux'; end
ZeroFluxRxns = model.rxns(abs(maxF) < tol & abs(minF) < tol);
ZeroFluxRxns = setdiff(ZeroFluxRxns, safeRxns);
model = removeRxns(model, ZeroFluxRxns);

% 4. MLE reactions: carry no flux at optimal growth
FBAsoln = optimizeCbModel(model);
if FBAsoln.stat ~= 1 || isempty(FBAsoln.f) || isnan(FBAsoln.f)
    error('pFBALocal: optimizeCbModel failed before fluxVariability.');
end
bioIdx = find(model.c ~= 0);

% fluxVariability at 100% holds biomass at its own optimum (computed under loopMethod)
[minFlux, maxFlux, fb] = fva_over_objectives(model, bioIdx, loopMethod, 'max');
if fb, fallbackSteps{end+1} = 'MLE'; end
tmp = max(abs([minFlux(:), maxFlux(:)]), [], 2) < tol;
MLE_Rxns = setdiff(model.rxns(tmp), ZeroFluxRxns);

% Fix biomass at the optimum for step 5 (relative tolerance keeps it feasible)
bioTol = max(tol, 1e-6 * abs(FBAsoln.f));
model.lb(bioIdx) = max(model.lb(bioIdx), FBAsoln.x(bioIdx) - bioTol);
FBAtest = optimizeCbModel(model);
if FBAtest.stat ~= 1
    error('pFBALocal: model became infeasible after fixing biomass.');
end

% 5. pFBA-optimal vs ELE reactions
[MinimizedFlux, modelIrrevFM] = minimizeModelFlux_local(model, GeneOption);
if isempty(MinimizedFlux) || MinimizedFlux.stat ~= 1 || isempty(MinimizedFlux.f) || ~isfinite(MinimizedFlux.f)
    error('pFBALocal: minimizeModelFlux_local failed.');
end
netTol = max(tol, 1e-6 * abs(MinimizedFlux.f));
modelIrrevFM = changeRxnBounds(modelIrrevFM, 'netFlux', MinimizedFlux.f - netTol, 'l');
modelIrrevFM = changeRxnBounds(modelIrrevFM, 'netFlux', MinimizedFlux.f + netTol, 'u');

% Objective in modelIrrevFM is netFlux -> MINIMISE it; plain FVA (exact at the minimum)
netIdxIrr = find(modelIrrevFM.c ~= 0);
[minFlux, maxFlux] = fva_over_objectives(modelIrrevFM, netIdxIrr, 1, 'min');

clsTol = max(tol, 1e-6);
rng5   = abs(minFlux) + abs(maxFlux);
pFBAopt_Rxns = unique(regexprep(modelIrrevFM.rxns(rng5 >  clsTol), '_(f|b|r)$', ''));
ELE_Rxns     = unique(regexprep(modelIrrevFM.rxns(rng5 <= clsTol), '_(f|b|r)$', ''));
pFBAopt_Rxns = setdiff(pFBAopt_Rxns, [MLE_Rxns(:); {'netFlux'}]);
ELE_Rxns     = setdiff(ELE_Rxns, [pFBAopt_Rxns(:); MLE_Rxns(:); {'netFlux'}]);

pFBAopt_Rxns(ismember(pFBAopt_Rxns, pFBAEssentialRxns)) = [];

RxnClasses.Essential_Rxns   = pFBAEssentialRxns;
RxnClasses.pFBAOpt_Rxns     = pFBAopt_Rxns;
RxnClasses.ELE_Rxns         = ELE_Rxns;
RxnClasses.MLE_Rxns         = MLE_Rxns;
RxnClasses.ZeroFlux_Rxns    = ZeroFluxRxns;
RxnClasses.Blocked_Rxns     = Blocked_Rxns;
RxnClasses.LooplessFallback = ~isempty(fallbackSteps);
RxnClasses.FallbackSteps    = fallbackSteps;
end

function [mn, mx, usedFallback] = fva_with_fallback(model, optPct, osenseStr, loopMethod)
% FVA under loopMethod; if the loopless problem is infeasible, rerun as plain FVA
usedFallback = false;
try
    [mn, mx] = fluxVariability(model, optPct, osenseStr, model.rxns, 0, loopMethod);
catch ME
    isLoopless = ~(isnumeric(loopMethod) || islogical(loopMethod)) || ~loopMethod;
    if isLoopless && ~isempty(strfind(ME.message, 'infeasible'))
        warning('pFBALocal:LooplessFallback', ...
            'Loopless FVA infeasible (%s); rerunning as plain FVA.', ME.message);
        [mn, mx] = fluxVariability(model, optPct, osenseStr, model.rxns, 0, 1);
        usedFallback = true;
    else
        rethrow(ME);
    end
end
end

function [minFlux, maxFlux, usedFallback] = fva_over_objectives(model, objIdx, loopMethod, osenseStr)
% FVA at 100% of each objective reaction in turn; returns the widest range
if nargin < 4 || isempty(osenseStr), osenseStr = 'max'; end
minFlux = [];
maxFlux = [];
usedFallback = false;
for k = 1:numel(objIdx)
    tmpModel = model;
    tmpModel.c(:) = 0;
    tmpModel.c(objIdx(k)) = 1;
    [mn, mx, fb] = fva_with_fallback(tmpModel, 100, osenseStr, loopMethod);
    usedFallback = usedFallback || fb;
    if isempty(minFlux)
        minFlux = mn;
        maxFlux = mx;
    else
        minFlux = min(minFlux, mn);
        maxFlux = max(maxFlux, mx);
    end
end
end

function [MinimizedFlux, modelIrrev] = minimizeModelFlux_local(model, GeneOption)
modelIrrev = convertToIrreversible(model);
if nargin == 1, GeneOption = 0; end
if GeneOption == 0
    modelIrrev.S(end+1, :) = ones(size(modelIrrev.S(1, :)));
else
    Ind = find(sum(modelIrrev.rxnGeneMat, 2) > 0);
    modelIrrev.S(end+1, :) = zeros(size(modelIrrev.S(1, :)));
    modelIrrev.S(end, Ind) = 1;
end
modelIrrev.b(end+1) = 0;
if isfield(modelIrrev, 'csense')
    modelIrrev.csense(end+1) = 'E';
end
modelIrrev.mets{end+1} = 'fluxMeasure';
modelIrrev = addReaction(modelIrrev, 'netFlux', {'fluxMeasure'}, -1, false, 0, inf, 0, '', '');
modelIrrev.c = zeros(length(modelIrrev.rxns), 1);
modelIrrev = changeObjective(modelIrrev, 'netFlux');
MinimizedFlux = optimizeCbModel(modelIrrev, 'min');
end
