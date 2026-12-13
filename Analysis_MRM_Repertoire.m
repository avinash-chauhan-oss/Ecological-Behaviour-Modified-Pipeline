% ANALYSIS_MRM_REPERTOIRE  Reaction-repertoire analyses of the minimal reactome models.
% Compatible with MATLAB R2019b.
%
% 1. Exchange-repertoire loss: per organism and diet, how many exchange, transport
%    and internal reactions each MRM arm deleted relative to WT
%    (Arm: cut1 = strict, ext = eco, cut05 = strict at 0.5). Blank = no MRM.
%    -> MRM_RepertoireLoss.csv
% 2. Diet-specific MRM comparison: Jaccard similarity between the diet-specific
%    MRMs of the same organism (3 diets x strict/eco = up to 6 MRMs per organism).
%    -> MRM_DietJaccard.csv (one row per organism and MRM pair)
%
% Reads minReactModels/<Diet>/<Model>.mat written by Minimal_Reactomes.m.

S_PIPE    = pipelineSettings();   % shared settings (RUN_CUT05, diets, models)
RUN_CUT05 = S_PIPE.runCut05;
base_dir  = pwd;
mt_dir    = fullfile(base_dir, S_PIPE.mrmDir);
dietLabels = S_PIPE.dietLabels;
% Arm names (cut1 / ext / cut05) as used throughout the pipeline
arms = {'cut1', 'ext'};
if RUN_CUT05
    arms{end+1} = 'cut05';
end
armLabel = arms;

% Explicit model list: listing a single diet folder would omit models that are absent
% from that folder (e.g. extinct on High Fiber) from every diet
modelNames = cellfun(@(f) f(1:end-4), S_PIPE.modelFiles, 'UniformOutput', false);

lossRows = {};
jacRows  = {};
for m = 1:numel(modelNames)
    name = modelNames{m};
    wtModel = load_cobra_model(fullfile(base_dir, [name '.mat']));
    [wtEx, wtTr] = interface_masks(wtModel);
    wtExN = wtModel.rxns(wtEx); wtTrN = wtModel.rxns(wtTr); wtInN = wtModel.rxns(~wtEx & ~wtTr);

    mrmSets = {};
    mrmTags = {};
    for d = 1:numel(dietLabels)
        f = fullfile(mt_dir, dietLabels{d}, [name '.mat']);
        if ~isfile(f), continue; end
        S = load(f);
        for a = 1:numel(arms)
            fld = ['minimalModel_' arms{a}];
            st  = '';
            if isfield(S, ['status_' arms{a}]), st = S.(['status_' arms{a}]); end
            if ~isfield(S, fld) || isempty(S.(fld)) || ~isstruct(S.(fld))
                lossRows(end+1, :) = {name, dietLabels{d}, armLabel{a}, st, NaN, NaN, NaN, NaN, NaN, NaN}; %#ok<SAGROW>
                continue;
            end
            mrm = S.(fld);
            r = mrm.rxns;
            lossRows(end+1, :) = {name, dietLabels{d}, armLabel{a}, st, ...
                sum(~ismember(wtExN, r)), numel(wtExN), ...
                sum(~ismember(wtTrN, r)), numel(wtTrN), ...
                sum(~ismember(wtInN, r)), numel(wtInN)}; %#ok<SAGROW>
            mrmSets{end+1} = r;                                   %#ok<SAGROW>
            mrmTags{end+1} = [dietLabels{d} '_' armLabel{a}];      %#ok<SAGROW>
        end
    end

    for i = 1:numel(mrmSets)
        for j = i+1:numel(mrmSets)
            J = numel(intersect(mrmSets{i}, mrmSets{j})) / numel(union(mrmSets{i}, mrmSets{j}));
            jacRows(end+1, :) = {name, mrmTags{i}, mrmTags{j}, J}; %#ok<SAGROW>
        end
    end
end

LossT = cell2table(cellsToText(lossRows), 'VariableNames', {'Model', 'Diet', 'Arm', 'Status', ...
    'EX_Deleted', 'EX_WT', 'Transport_Deleted', 'Transport_WT', 'Internal_Deleted', 'Internal_WT'});
writetable(LossT, fullfile(base_dir, 'MRM_RepertoireLoss.csv'));   % blank = arm has no MRM
JacT = cell2table(cellsToText(jacRows), 'VariableNames', {'Model', 'MRM_A', 'MRM_B', 'Jaccard'});
writetable(JacT, fullfile(base_dir, 'MRM_DietJaccard.csv'));
fprintf('Wrote MRM_RepertoireLoss.csv (%d rows) and MRM_DietJaccard.csv (%d rows).\n', height(LossT), height(JacT));

% Summary: median number of deleted reactions per arm
for a = 1:numel(armLabel)
    sel = strcmp(LossT.Arm, armLabel{a});
    fprintf('%-8s median deleted: EX %g, transport %g, internal %g\n', armLabel{a}, ...
        median(str2double(LossT.EX_Deleted(sel)), 'omitnan'), median(str2double(LossT.Transport_Deleted(sel)), 'omitnan'), ...
        median(str2double(LossT.Internal_Deleted(sel)), 'omitnan'));
end

function [isExch, isTransp] = interface_masks(model)
    % Same definition as Minimal_Reactomes.m
    isExch = startsWith(model.rxns, 'EX_');
    isExt  = endsWith(model.mets, '[e]') | endsWith(model.mets, '(e)');
    isTransp = (any(model.S(isExt, :) ~= 0, 1))' & ~isExch;
end

function model = load_cobra_model(path)
    S = load(path);
    fn = fieldnames(S);
    model = [];
    for k = 1:numel(fn)
        tmp = S.(fn{k});
        if iscell(tmp) && ~isempty(tmp), tmp = tmp{1}; end
        if isstruct(tmp) && isfield(tmp, 'rxns'), model = tmp; break; end
    end
    if isempty(model), error('No COBRA model in %s', path); end
    model.rxns = strtrim(model.rxns(:));
    model.mets = strtrim(model.mets(:));
end
