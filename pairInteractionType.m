function [type, a1, a2, ok, gc1, gc2, gm1, gm2] = pairInteractionType(T, row, arm, diet, th)
% PAIRINTERACTIONTYPE Interaction class of one pair for one arm and diet, read from
% Community_Results_Wide_52Models.csv (shared by Plot1-7, so the rule lives in one place).
%
%   arm  : 'WT', 'MRM_cut1', 'MRM_ext' or 'MRM_cut05'
%   diet : 'High_Fiber', 'Western' or 'Unconstrained'
%   th   : alpha threshold (default 0.1)
%
% Growth in the pair  = <arm>_M1_Pair_<diet>  / <arm>_M2_Pair_<diet>
% Growth alone        = <arm>_M1_Alone_<diet> / <arm>_M2_Alone_<diet>
% (both from the same joined model, so pair and alone use the same lumen diet)
%
% Status 'OK'            -> pair growth from the community optimum
% Status 'INFEASIBLE_*'  -> members cannot coexist at the 0.001 floor: type 9
% any other status       -> ok = false ("Failed": MRM failed / not PASS / missing /
%                           solver error). Technical, not biological: skip the pair.
%
% type (see interactionCategories): 1 Mutualism, 2 Commensalism, 3 Neutralism,
%   4 Amensalism, 5 Parasitism, 6 Competition, 7 Obligate rescue,
%   8 Ambiguous, 9 No coexistence, 10 Low-growth rescue
%   10 = [2026-12-03] status INFEASIBLE_AT_FLOOR_LOW_GROWTH: the pair cannot hold both
%        members at 0.001 but both grow at >= 1e-6 (in the first run every such pair had
%        a member that cannot grow alone). Pair growths are from that low-growth optimum.
%   7 = at least one member cannot grow alone but grows in the pair (calcAlpha
%       would otherwise give exactly 1.0 there and hide this case)
%   8 = [2026-12-03] the class is not the same across the FVA range of the split
%       (flowchart 4: "FVA at the optimum confirms the split is unique"). The class
%       is computed at the reported split and at the two extreme splits
%       (M1_Max, M2_Min) and (M1_Min, M2_Max); if they differ, the pair is Ambiguous.
%   9 = [2026-12-03] the members cannot coexist at the imposed 0.001 floor. These
%       were counted as gc = 0 before, which turned non-growers into Neutralism /
%       Amensalism artefacts.

if nargin < 5 || isempty(th)
    S = pipelineSettings();
    th = S.alphaThreshold;
end

type = NaN; a1 = NaN; a2 = NaN; ok = false;
gc1 = NaN; gc2 = NaN; gm1 = NaN; gm2 = NaN;

st = cellValue(T, row, sprintf('%s_Status_%s', arm, diet));
if ~ischar(st)
    return;
end

gm1 = numValue(T, row, sprintf('%s_M1_Alone_%s', arm, diet));
gm2 = numValue(T, row, sprintf('%s_M2_Alone_%s', arm, diet));
if isnan(gm1) || isnan(gm2)
    return;
end

if strcmp(st, 'INFEASIBLE_AT_FLOOR_LOW_GROWTH')
    ok = true;
    type = 10;           % coexist only below the 0.001 floor
    gc1 = numValue(T, row, sprintf('%s_M1_Pair_%s', arm, diet));
    gc2 = numValue(T, row, sprintf('%s_M2_Pair_%s', arm, diet));
    return;
elseif startsWith(st, 'INFEASIBLE')
    ok = true;
    type = 9;            % No coexistence at the 0.001 floor
    return;
elseif ~strcmp(st, 'OK')
    return;              % Failed (technical)
end

gc1 = numValue(T, row, sprintf('%s_M1_Pair_%s', arm, diet));
gc2 = numValue(T, row, sprintf('%s_M2_Pair_%s', arm, diet));
if isnan(gc1) || isnan(gc2)
    return;
end

ok = true;
a1 = calcAlpha(gc1, gm1);
a2 = calcAlpha(gc2, gm2);
type = classOf(gc1, gc2, gm1, gm2, th);

% Ambiguous rule: same class at both extreme splits of the FVA range
m1min = numValue(T, row, sprintf('%s_M1_Min_%s', arm, diet));
m1max = numValue(T, row, sprintf('%s_M1_Max_%s', arm, diet));
m2min = numValue(T, row, sprintf('%s_M2_Min_%s', arm, diet));
m2max = numValue(T, row, sprintf('%s_M2_Max_%s', arm, diet));
if ~any(isnan([m1min, m1max, m2min, m2max]))
    tA = classOf(m1max, m2min, gm1, gm2, th);
    tB = classOf(m1min, m2max, gm1, gm2, th);
    if tA ~= type || tB ~= type
        type = 8;
    end
end
end

function type = classOf(gc1, gc2, gm1, gm2, th)
S = pipelineSettings();
viab = S.viabilityTol;
if (gm1 < viab && gc1 >= viab) || (gm2 < viab && gc2 >= viab)
    type = 7;
else
    type = classifyInteraction(calcAlpha(gc1, gm1), calcAlpha(gc2, gm2), th);
end
end

function v = cellValue(T, row, col)
v = [];
if ~ismember(col, T.Properties.VariableNames)
    return;
end
x = T.(col)(row);
if iscell(x), x = x{1}; end
if isstring(x), x = char(x); end
if ischar(x)
    v = x;
end
end

function v = numValue(T, row, col)
v = NaN;
if ~ismember(col, T.Properties.VariableNames)
    return;
end
x = T.(col)(row);
if iscell(x), x = str2double(x{1}); end
v = double(x);
end
