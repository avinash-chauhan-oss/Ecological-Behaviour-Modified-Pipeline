function [model, mapInfo] = applyDiet(model, dietTable, compartment, dietName)
% APPLYDIET Enforces dietary exchange constraints on a metabolic model.
% Compatible with MATLAB R2019b. (fixed 2026-11-29)
%
% INPUTS:
%   model       - COBRA model structure.
%   dietTable   - Struct with fields .rxns (cell/string array) and .lbs (numeric),
%                 or empty [] for Unconstrained / No_Diet.
%   compartment - External/lumen compartment suffix (e.g., '(e)', '[u]').
%   dietName    - Condition name ('High_Fiber', 'Western', 'Unconstrained', 'No_Diet').
%
% OUTPUTS:
%   model       - COBRA model with updated exchange bounds.
%   mapInfo     - struct: nDiet (unique diet entries), nMapped, mapRate (0-1),
%                 unmapped (cell of diet reactions not found), nPositiveLbs,
%                 o2Closed (true if every O2 exchange is closed).
%
% CHANGES 2026-11-29:
%  - Unconstrained: biomass exchange blocks uptake only (lb = 0, ub = 1000). Closing its
%    ub too forced growth to 0, so every model was WT_Extinction in that condition.
%  - Oxygen exchange is closed in EVERY condition (also when a diet lists it), and this
%    is checked after the bounds are set.
%  - Errors if lower-casing exchange names creates collisions (ismember would silently
%    take the first match).
%  - Diet values are applied as uptake (lb = -abs(value)); positive values are counted.
%  - Returns the diet mapping rate so callers can log it.

if nargin < 3 || isempty(compartment)
    compartment = '(e)';
end
if nargin < 4
    dietName = '';
end

mapInfo = struct('nDiet', 0, 'nMapped', 0, 'mapRate', NaN, 'unmapped', {{}}, ...
    'nPositiveLbs', 0, 'o2Closed', false);

rxnsCell = model.rxns(:);

% Restrict strictly to exchange reactions in the target compartment (e.g., lumen [u])
exIdx = startsWith(rxnsCell, 'EX_') & endsWith(rxnsCell, compartment);
if ~any(exIdx)
    altComp = strrep(strrep(compartment, '(', '['), ')', ']');
    exIdx = startsWith(rxnsCell, 'EX_') & endsWith(rxnsCell, altComp);
end
if ~any(exIdx)
    if strcmp(compartment, '[u]')
        warning('applyDiet:NoLumenExchanges', ...
            'No EX_*[u] lumen exchanges found; leaving community model unchanged.');
        return;
    end
    exIdx = startsWith(rxnsCell, 'EX_');
end

o2Idx    = exIdx & ~cellfun(@isempty, regexpi(rxnsCell, '^EX_o2(\(|\[|_|$)'));
bioExIdx = exIdx & (contains(lower(rxnsCell), 'biomass') | ...
    ~cellfun(@isempty, regexpi(rxnsCell, '^EX_bio[0-9]+(\(|\[|_|$)')));

% Lower-case collision check on the exchanges we match against
cleanModel = regexprep(lower(rxnsCell), '\s+', '');
exClean = cleanModel(exIdx);
if numel(unique(exClean)) < numel(exClean)
    [~, firstIdx] = unique(exClean, 'stable');
    dupNames = exClean(setdiff(1:numel(exClean), firstIdx));
    error('applyDiet:CaseCollision', ...
        'Lower-casing exchange names creates collisions (%s). Diet matching would be ambiguous.', ...
        strjoin(unique(dupNames), ', '));
end

if isempty(dietTable) || strcmpi(dietName, 'Unconstrained') || strcmpi(dietName, 'No_Diet')
    % Unconstrained / No_Diet: open all exchanges, oxygen closed, no biomass uptake
    model.lb(exIdx) = -1000;
    model.ub(exIdx) = 1000;
else
    % Close uptake on all target-compartment exchanges; allow waste secretion
    model.lb(exIdx) = 0;
    model.ub(exIdx) = 1000;

    dietRxns = cellstr(dietTable.rxns(:));
    dietRxns = regexprep(dietRxns, 'EX_H2\b', 'EX_h2');
    dietRxns = regexprep(dietRxns, 'EX_glc\b', 'EX_glc_D');
    dietRxns = strrep(dietRxns, '(e)', compartment);

    cleanDiet = regexprep(lower(dietRxns), '\s+', '');
    [cleanDiet, firstIdx] = unique(cleanDiet, 'stable');
    dietLbs = double(dietTable.lbs(firstIdx));
    dietLbs = dietLbs(:);

    mapInfo.nPositiveLbs = sum(dietLbs > 0);
    dietLbs = -abs(dietLbs);   % diet values are uptake rates

    % Match strictly against target-compartment exchanges
    targetPositions = find(exIdx);
    [tf, relLoc] = ismember(cleanDiet, cleanModel(targetPositions));
    matchedIdx = targetPositions(relLoc(tf));

    model.lb(matchedIdx) = dietLbs(tf);
    model.ub(matchedIdx) = 1000;

    mapInfo.nDiet    = numel(cleanDiet);
    mapInfo.nMapped  = sum(tf);
    mapInfo.mapRate  = mapInfo.nMapped / max(mapInfo.nDiet, 1);
    mapInfo.unmapped = dietRxns(firstIdx(~tf));
end

% Oxygen closed (anaerobic gut) and biomass uptake blocked, in every condition
model.lb(o2Idx) = 0;
model.ub(o2Idx) = 0;
model.lb(bioExIdx) = 0;
model.ub(bioExIdx) = 1000;

mapInfo.o2Closed = all(model.lb(o2Idx) == 0 & model.ub(o2Idx) == 0);
if ~mapInfo.o2Closed
    error('applyDiet:O2Open', 'Oxygen exchange is not closed after applying the diet.');
end
end
