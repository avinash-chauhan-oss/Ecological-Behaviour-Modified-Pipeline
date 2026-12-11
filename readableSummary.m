function C = readableSummary(T)
% READABLESUMMARY  Turns a Minimal_Reactomes summary table into text for the CSV,
% with one convention for every column (2026-12-11):
%   - blank cell = not applicable / not computed:
%       * any NaN
%       * every column of an arm that was not run (status SKIPPED, NOT_RUN,
%         WT_Extinction..., DIET_FAIL..., LOAD_FAIL... or empty)
%       * rescue columns (SupplementedGrowth, AddedNutrients) when the model was
%         not rescued
%       * diet-mapping columns in the Unconstrained condition (no diet file)
%       * Ext_Protected_OK when there is no eco MRM to check
%   - yes / no for every flag column (WasSupplemented, Ext_Protected_OK,
%     LooplessFallback_*)
%   - 0 is always a real value (e.g. WTGrowth 0 = no growth on the plain diet)
% Works for minReactModels_Summary.csv (long) and minReactModels_WideSummary.csv
% (wide: the same columns, prefixed HF_ / WES_ / UNC_). The meaning of every column is in
% minReactModels_ColumnGuide.csv (writeColumnGuide.m).
%
% INPUT  T - table as built in Minimal_Reactomes.m
% OUTPUT C - table with the same column names, every column a cellstr

names = T.Properties.VariableNames;
nR = height(T);
C = table();
for j = 1:numel(names)
    full = names{j};
    [pfx, base] = split_prefix(full);
    v = T.(full);
    out = repmat({''}, nR, 1);
    for i = 1:nR
        x = cell_value(v, i);
        out{i} = to_text(x, is_flag(base));
    end

    arm = arm_of(base);
    for i = 1:nR
        if ~isempty(arm) && ~arm_was_run(T, pfx, arm, i)
            out{i} = '';
        elseif is_supp_col(base) && ~was_supplemented(T, pfx, i)
            out{i} = '';
        elseif is_diet_col(base) && is_unconstrained(T, pfx, i)
            out{i} = '';
        elseif strcmp(base, 'Ext_Protected_OK') && ~has_ext_mrm(T, pfx, i)
            out{i} = '';   % no eco MRM, nothing to check
        end
    end
    C.(full) = out;
end
end

% ---------------------------------------------------------------------------
function [pfx, base] = split_prefix(name)
    tok = regexp(name, '^(HF|WES|UNC)_(.*)$', 'tokens', 'once');
    if isempty(tok), pfx = ''; base = name; else, pfx = tok{1}; base = tok{2}; end
end

function tf = is_flag(base)
    tf = any(strcmp(base, {'WasSupplemented', 'Ext_Protected_OK'})) || startsWith(base, 'LooplessFallback_');
end

function col = col_name(pfx, base)
% Wide-file columns are <prefix>_<long column name>
    if isempty(pfx), col = base; else, col = [pfx '_' base]; end
end

function tf = is_supp_col(base)
    tf = any(strcmp(base, {'SupplementedGrowth', 'AddedNutrients'}));
end

function tf = is_diet_col(base)
    tf = any(strcmp(base, {'DietEntries', 'DietMapped', 'DietMapRate'}));
end

function arm = arm_of(base)
% Arm a column belongs to ('' = not arm specific). Status columns themselves are kept.
    arm = '';
    if startsWith(base, 'Status_'), return; end
    tok = regexpi(base, '(cut05|cut1|ext)', 'tokens', 'once');
    if ~isempty(tok), arm = lower(tok{1}); end
end

function s = status_of(T, pfx, arm, i)
    col = col_name(pfx, ['Status_' arm]);
    s = '';
    if ismember(col, T.Properties.VariableNames)
        v = T.(col);
        if iscell(v), s = v{i}; elseif isstring(v), s = char(v(i)); end
    end
end

function tf = arm_was_run(T, pfx, arm, i)
    s = status_of(T, pfx, arm, i);
    tf = ~(isempty(s) || any(strcmp(s, {'SKIPPED', 'NOT_RUN'})) || ...
        startsWith(s, {'WT_Extinction', 'DIET_FAIL', 'LOAD_FAIL'}));
end

function tf = was_supplemented(T, pfx, i)
    col = col_name(pfx, 'WasSupplemented');
    tf = false;
    if ismember(col, T.Properties.VariableNames)
        x = cell_value(T.(col), i);
        tf = (islogical(x) || isnumeric(x)) && ~isempty(x) && ~isnan(double(x)) && logical(x);
        if ischar(x), tf = any(strcmpi(x, {'yes', 'true', '1'})); end
    end
end

function tf = has_ext_mrm(T, pfx, i)
    col = col_name(pfx, 'MRM_ext_Rxns');
    tf = true;
    if ismember(col, T.Properties.VariableNames)
        x = cell_value(T.(col), i);
        tf = isnumeric(x) && ~isempty(x) && ~isnan(x);
    end
end

function tf = is_unconstrained(T, pfx, i)
    if isempty(pfx)
        tf = ismember('Diet', T.Properties.VariableNames) && strcmpi(cell_value(T.Diet, i), 'Unconstrained');
    else
        tf = strcmp(pfx, 'UNC');
    end
end

function x = cell_value(v, i)
    if iscell(v), x = v{i}; elseif isstring(v), x = char(v(i)); else, x = v(i); end
end

function s = to_text(x, flag)
    if ischar(x)
        s = x;
    elseif isempty(x) || ((isnumeric(x) || islogical(x)) && isnan(double(x)))
        s = '';
    elseif flag
        if logical(x), s = 'yes'; else, s = 'no'; end
    elseif islogical(x)
        s = sprintf('%d', x);
    else
        s = sprintf('%.15g', x);
    end
end
