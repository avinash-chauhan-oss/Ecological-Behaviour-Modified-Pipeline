% MINIMAL_REACTOMES (fixed 2026-11-29, updated 2026-12-03, 2026-12-11)
% Compatible with MATLAB R2019b. MATLAB + COBRA Toolbox + Gurobi; the wild-type
% rescue (step 2) calls COBRApy's minimal_medium in Python (see findMinimalSupplement.m
% and cobrapy_minimal_supplement.py; set-up in README.md).
%
% Pipeline per model-condition (High_Fiber, Western, Unconstrained):
%   1) Apply plain diet and record plain-diet WTGrowth.
%   2) If WTGrowth < 1e-6, find a minimal supplement with COBRApy's
%      minimal_medium (MILP: fewest extra exchange uptakes beyond the diet that
%      restore growth; oxygen stays closed, biomass exchange keeps secretion
%      open; drug compounds only if nothing else works). Apply the supplement ONLY while building
%      the MRM; save plain WTGrowth (0), SupplementedGrowth, and the list of
%      added nutrients separately (Pairwise can re-apply it, see
%      APPLY_SUPPLEMENT_IN_PAIR there).
%   3) Run MinReact arms at Cutoff = 1.0:
%        - cut1  : Strict arm (ATPM-only eliList).
%        - ext   : Extended arm (ATPM + all EX_ & transport reactions).
%        - cut05 : Optional 0.5 cutoff arm (controlled by RUN_CUT05).
%   4) Confirm every protected exchange & transport reaction survives in ext.
%   5) On failure or unreducible model, save [] (never save full WT model).
%
% 2026-12-03:
%   - pFBALocal reaction classes are computed once for cut1 and reused for ext
%     (same model, same cutoff; eliList is applied after the classification).
%   - LooplessFallback_<arm> columns record whether pFBALocal had to rerun a
%     loopless FVA as plain FVA (LP growth needed an energy-generating cycle).
%   - Every viable minReact candidate is saved (Jall_<arm>, sparse logical) next
%     to the minimum-size alternatives (Jmin_<arm>).
%
% 2026-12-11:
%   - The rescue uses COBRApy's cobra.medium.minimal_medium (minimize_components)
%     instead of the MATLAB/Gurobi MILP find_minimal_supplement. MATLAB R2019b
%     cannot load the Python that COBRApy 0.32 needs, so findMinimalSupplement.m
%     runs cobrapy_minimal_supplement.py as a separate process. A COBRApy set-up
%     check runs before the models (Python, cobra, gurobipy version, licence).
%   - Shared settings (models, diets, RUN_CUT05, thresholds, COBRApy options) come
%     from pipelineSettings.m; diets are read by loadPipelineDiets.m.

OverallTimer = tic;

% --- CONFIGURATION: shared settings live in pipelineSettings.m ---
S_PIPE            = pipelineSettings();
RUN_CUT05         = S_PIPE.runCut05;         % separate 0.5 cutoff arm
RESCUE_MIN_GROWTH = S_PIPE.rescueMinGrowth;  % rescue target growth (1/h), capped at 95% of max
VIABILITY_TOL     = S_PIPE.viabilityTol;     % extinction / 'WT grows on the plain diet' / MRM grows
rescueOpts        = S_PIPE.rescue;           % COBRApy options (Python path, solver, time limit)
rng(0);                    % Fixed seed (no random sampling is used, kept for reproducibility)

base_dir   = pwd;
diet_dir   = fullfile(base_dir, 'Diets');
output_dir = fullfile(base_dir, S_PIPE.mrmDir);

if ~exist(output_dir, 'dir'), mkdir(output_dir); end

% Record full console log to disk
diary(fullfile(output_dir, 'Minimal_Reactomes_log.txt'));
diaryCleanup = onCleanup(@() diary('off')); %#ok<NASGU>

fprintf('\n-----------------------------------------------------\n');
fprintf('GENERATING MINIMAL REACTOMES\n');
fprintf('-----------------------------------------------------\n');

% Pre-flight check on minReact.m (confirm Gurobi is not overridden)
check_minreact_solver_override();

changeCobraSolver('gurobi', 'LP', 0);
changeCobraSolver('gurobi', 'MILP', 0);

% Pre-flight check of the COBRApy rescue (fails now instead of hours into the run)
[~, ~, cobrapyErr, cobrapyInfo] = findMinimalSupplement('selftest', [], rescueOpts);
if ~isempty(cobrapyErr)
    error(['COBRApy rescue is not set up: %s\nSee README.md (COBRApy set-up) or set ' ...
        'rescue.python in pipelineSettings.m.'], cobrapyErr);
end
fprintf('COBRApy rescue: Python %s, cobra %s, solver %s\n', cobrapyInfo.python, ...
    cobrapyInfo.cobra, cobrapyInfo.solver);
% Parallel workers use exactly the Python and helper script checked here
rescueOpts.python = cobrapyInfo.executable;
rescueOpts.helper = fullfile(fileparts(which('findMinimalSupplement')), 'cobrapy_minimal_supplement.py');

model_names = S_PIPE.modelFiles;   % pipelineModelNames.m
model_files = struct('name', model_names, 'isdir', num2cell(false(size(model_names))));
nModels = numel(model_files);

% 3 conditions: High_Fiber, Western, and Unconstrained (O2 closed, no biomass uptake)
dietLabels = S_PIPE.dietLabels;
dietShort  = S_PIPE.dietShort;
nDiets     = numel(dietLabels);
DietTables = loadPipelineDiets(diet_dir, S_PIPE);
for d = 1:nDiets
    folder = fullfile(output_dir, dietLabels{d});
    if ~exist(folder, 'dir'), mkdir(folder); end
end

if isempty(gcp('nocreate'))
    parpool('local');
end

summaryHeaders = { ...
    'Model', 'Diet', 'WTGrowth', 'SupplementedGrowth', 'WasSupplemented', 'AddedNutrients', 'WTRxns', ...
    'MRM_cut1_Growth', 'MRM_cut1_Rxns', 'Status_cut1', ...
    'MRM_ext_Growth',  'MRM_ext_Rxns',  'Status_ext', 'Ext_Protected_OK', 'Ext_Missing_Protected_Count', ...
    'MRM_cut05_Growth','MRM_cut05_Rxns','Status_cut05' ...
};
nBaseCols = numel(summaryHeaders);
% [FIX 2026-11-29] extra columns: diet mapping, NGAM used, internal reaction counts
extraHeaders = {'DietEntries', 'DietMapped', 'DietMapRate', 'NGAM_Rxn', ...
    'WT_InternalRxns', 'MRM_cut1_InternalRxns', 'MRM_ext_InternalRxns', 'MRM_cut05_InternalRxns', ...
    'Jmin_cut1_nAlt', 'Jmin_ext_nAlt', 'Jmin_cut05_nAlt', ...
    'LooplessFallback_cut1', 'LooplessFallback_ext', 'LooplessFallback_cut05'};
summaryHeaders = [summaryHeaders, extraHeaders];
nCols = numel(summaryHeaders);

ParpoolResults = cell(nModels, 1);
fprintf('\nExecuting parallel reduction across %d models (%d conditions)...\n', nModels, nDiets);

parfor m = 1:nModels
    changeCobraSolver('gurobi', 'LP', 0);
    changeCobraSolver('gurobi', 'MILP', 0);

    ModelTimer = tic;
    file = model_files(m).name;
    modelPath = fullfile(base_dir, file);
    [~, modelName] = fileparts(file);

    localResults = cell(nDiets, nCols);
    for dd = 1:nDiets
        localResults(dd, nBaseCols+1:nCols) = {NaN, NaN, NaN, '', NaN, NaN, NaN, NaN, NaN, NaN, NaN, false, false, false};
    end
    for dd = 1:nDiets
        localResults(dd, 1:nBaseCols) = {modelName, dietLabels{dd}, NaN, NaN, false, '', NaN, ...
            NaN, NaN, 'NOT_RUN', NaN, NaN, 'NOT_RUN', false, NaN, NaN, NaN, 'SKIPPED'};
    end

    try
        S = load(modelPath);
        fn = fieldnames(S);
        model = [];
        for k = 1:numel(fn)
            tmp = S.(fn{k});
            if isstruct(tmp) && isfield(tmp, 'rxns')
                model = tmp;
                break;
            end
        end
        if iscell(model), model = model{1}; end
        if isempty(model), error('No valid COBRA model struct found in .mat file.'); end
        model.rxns = strtrim(model.rxns(:));
        model.mets = strtrim(model.mets(:));
    catch ME
        fprintf('[ERROR] Loading %s failed: %s\n', file, ME.message);
        for dd = 1:nDiets
            errMsg = ['LOAD_FAIL: ' ME.message];
            localResults(dd, 1:nBaseCols) = {modelName, dietLabels{dd}, NaN, NaN, false, '', NaN, ...
                NaN, NaN, errMsg, NaN, NaN, errMsg, false, NaN, NaN, NaN, errMsg};
        end
        ParpoolResults{m} = localResults;
        continue;
    end

    WTRxns = numel(model.rxns);

    % Compute protected reaction lists ONCE per model (invariant across diets)
    % MRM-strict (cut1/cut05): the ATP maintenance reaction, chosen in priority order
    atp_candidates = {'ATPM', 'DM_atp_c_', 'rxn00062', 'NGAM', 'ATPM_c', 'maintenance'};
    found_atpm = intersect(atp_candidates, model.rxns, 'stable');
    if isempty(found_atpm)
        eliList = {};
        ngamName = 'NONE';
        fprintf('[WARN] %s: no NGAM/ATP maintenance reaction found; strict arm protects nothing.\n', modelName);
    else
        eliList = found_atpm(1);
        ngamName = found_atpm{1};
    end

    % MRM-eco (ext): every EX_ reaction plus every reaction with a metabolite in [e]/(e)
    [isExch, isTransp] = classify_interface_rxns(model);
    eliList_extended = unique([eliList(:); model.rxns(isExch | isTransp)], 'stable');
    WTInternal = sum(~isExch & ~isTransp);

    for d = 1:nDiets
        dietLabel = dietLabels{d};
        saveFile  = fullfile(output_dir, dietLabel, [modelName '.mat']);

        try
            [plainModel, mapInfo] = applyDiet(model, DietTables{d}, '(e)', dietLabel);
            localResults(d, nBaseCols+1:nBaseCols+5) = {mapInfo.nDiet, mapInfo.nMapped, mapInfo.mapRate, ngamName, WTInternal};
            if ~isempty(DietTables{d})
                fprintf('[DIET] %s/%s: %d of %d diet entries mapped (%.1f%%)%s\n', modelName, dietLabel, ...
                    mapInfo.nMapped, mapInfo.nDiet, 100 * mapInfo.mapRate, ...
                    local_iif(mapInfo.nPositiveLbs > 0, sprintf(', %d positive diet values converted to uptake', mapInfo.nPositiveLbs), ''));
            end
        catch ME
            fprintf('[ERROR] Diet error for %s/%s: %s\n', modelName, dietLabel, ME.message);
            errMsg = ['DIET_FAIL: ' ME.message];
            localResults(d, 1:nBaseCols) = {modelName, dietLabel, NaN, NaN, false, '', WTRxns, ...
                NaN, NaN, errMsg, NaN, NaN, errMsg, false, NaN, NaN, NaN, errMsg};
            continue;
        end

        % 1. Plain-diet WT growth check
        WTsol_plain = optimizeCbModel(plainModel, 'max', 'one');
        WTgrowth_plain = 0;
        if ~isempty(WTsol_plain) && WTsol_plain.stat == 1 && WTsol_plain.f >= VIABILITY_TOL
            WTgrowth_plain = WTsol_plain.f;
        end

        buildModel      = plainModel;
        wasSupplemented = false;
        suppGrowth      = NaN;
        addedRxns       = {};
        addedLbs        = [];
        addedStr        = '';
        refGrowth       = WTgrowth_plain;

        % 2. Rescue via COBRApy minimal_medium if WT fails on plain diet
        if WTgrowth_plain < VIABILITY_TOL
            if strcmpi(dietLabel, 'Unconstrained')
                localResults(d, 1:nBaseCols) = {modelName, dietLabel, 0, NaN, false, '', WTRxns, ...
                    NaN, NaN, 'WT_Extinction', NaN, NaN, 'WT_Extinction', false, NaN, NaN, NaN, 'WT_Extinction'};
                continue;
            end

            [addedRxns, addedLbs, rescueErr] = findMinimalSupplement(plainModel, RESCUE_MIN_GROWTH, rescueOpts);
            rescueOK = isempty(rescueErr) && ~isempty(addedRxns);
            if isempty(rescueErr) && isempty(addedRxns)
                rescueErr = 'NO_SUPPLEMENT_FOUND';
            end

            if rescueOK
                % Apply supplement ONLY to buildModel for MRM construction
                for ai = 1:numel(addedRxns)
                    rIdx = find(strcmp(buildModel.rxns, addedRxns{ai}), 1);
                    if ~isempty(rIdx)
                        buildModel.lb(rIdx) = min(buildModel.lb(rIdx), addedLbs(ai));
                    end
                end
                WTsol_supp = optimizeCbModel(buildModel, 'max', 'one');
                if ~isempty(WTsol_supp) && WTsol_supp.stat == 1 && WTsol_supp.f >= VIABILITY_TOL
                    wasSupplemented = true;
                    suppGrowth      = WTsol_supp.f;
                    refGrowth       = suppGrowth;
                    pairStrs = cell(numel(addedRxns), 1);
                    for ai = 1:numel(addedRxns)
                        pairStrs{ai} = sprintf('%s:%.4g', addedRxns{ai}, addedLbs(ai));
                    end
                    addedStr = strjoin(pairStrs, ';');
                else
                    rescueErr = 'Supplemented_Solve_Infeasible';
                    fprintf('[WARN] Supplemented solve failed for %s/%s\n', modelName, dietLabel);
                end
            else
                fprintf('[WARN] Minimal-supplement rescue failed for %s/%s: %s\n', modelName, dietLabel, rescueErr);
            end

            if ~wasSupplemented
                failTag = 'WT_Extinction';
                if ~isempty(rescueErr)
                    failTag = ['WT_Extinction (' rescueErr ')'];
                end
                localResults(d, 1:nBaseCols) = {modelName, dietLabel, 0, NaN, false, '', WTRxns, ...
                    NaN, NaN, failTag, NaN, NaN, failTag, false, NaN, NaN, NaN, failTag};
                continue;
            end
        end

        % 3. Run MinReact arms (cut1 at 1.0, ext at 1.0, optional cut05 at 0.5)
        %    pFBALocal classes depend only on the model and the cutoff, so cut1's are
        %    reused for ext (identical results, one pFBALocal run saved).
        [mrm_cut1_model, mrm_cut1_growth, mrm_cut1_rxns, mrm_cut1_status, Jmin_cut1, info_cut1] = ...
            get_minimal_reactome(buildModel, 1.0, refGrowth, eliList, []);

        [mrm_ext_model, mrm_ext_growth, mrm_ext_rxns, mrm_ext_status, Jmin_ext, info_ext] = ...
            get_minimal_reactome(buildModel, 1.0, refGrowth, eliList_extended, info_cut1.RxnClasses);

        if RUN_CUT05
            [mrm_cut05_model, mrm_cut05_growth, mrm_cut05_rxns, mrm_cut05_status, Jmin_cut05, info_cut05] = ...
                get_minimal_reactome(buildModel, 0.5, refGrowth, eliList, []);
        else
            mrm_cut05_model  = [];
            mrm_cut05_growth = NaN;
            mrm_cut05_rxns   = NaN;
            mrm_cut05_status = 'SKIPPED';
            Jmin_cut05       = [];
            info_cut05       = empty_mr_info();
        end

        % 4. Post-reduction check: confirm all protected EX & transport reactions survived in ext
        ext_protected_ok  = false;
        ext_missing_count = NaN;
        ext_missing_rxns  = {};
        if ~isempty(mrm_ext_model) && isstruct(mrm_ext_model)
            ext_missing_rxns  = setdiff(eliList_extended, mrm_ext_model.rxns, 'stable');
            ext_missing_count = numel(ext_missing_rxns);
            ext_protected_ok  = (ext_missing_count == 0);
            if ~ext_protected_ok
                fprintf('[WARN] %s/%s ext MRM missing %d protected EX/transport rxns!\n', ...
                    modelName, dietLabel, ext_missing_count);
                mrm_ext_status = [mrm_ext_status '_MISSING_PROTECTED'];
            end
        end

        % 5. Tag supplemented arms. [FIX 2026-11-29] The old step re-applied the plain
        % diet to the saved MRMs, but Pairwise_Community opens every EX_ reaction and
        % applies the diet on the community lumen [u], so that step had no effect.
        % The saved MRMs now keep their build bounds; the supplement is stored in
        % addedNutrients / addedNutrientLbs for Pairwise (APPLY_SUPPLEMENT_IN_PAIR).
        if wasSupplemented
            pass_states = {'PASS', 'SuboptimalMRM'};
            if ismember(mrm_cut1_status, pass_states),  mrm_cut1_status  = ['Supplemented_' mrm_cut1_status];  end
            if ismember(mrm_ext_status, pass_states),   mrm_ext_status   = ['Supplemented_' mrm_ext_status];   end
            if ismember(mrm_cut05_status, pass_states), mrm_cut05_status = ['Supplemented_' mrm_cut05_status]; end
        end

        % Save struct (failed/unreducible arms are strictly []; {cell} is unwrapped to scalar field by MATLAB struct())
        saveStruct = struct( ...
            'minimalModel_cut1',     mrm_cut1_model, ...
            'minimalModel_ext',      mrm_ext_model, ...
            'minimalModel_cut05',    mrm_cut05_model, ...
            'WTgrowth_plain',        WTgrowth_plain, ...
            'SupplementedGrowth',    suppGrowth, ...
            'wasSupplemented',       wasSupplemented, ...
            'addedNutrients',        {addedRxns}, ...
            'addedNutrientLbs',      addedLbs, ...
            'addedNutrientsStr',     addedStr, ...
            'MRMgrowth_cut1',        mrm_cut1_growth, ...
            'MRMgrowth_ext',         mrm_ext_growth, ...
            'MRMgrowth_cut05',       mrm_cut05_growth, ...
            'WTRxns',                WTRxns, ...
            'MRMRxns_cut1',          mrm_cut1_rxns, ...
            'MRMRxns_ext',           mrm_ext_rxns, ...
            'MRMRxns_cut05',         mrm_cut05_rxns, ...
            'modelName',             modelName, ...
            'dietName',              dietLabel, ...
            'status_cut1',           mrm_cut1_status, ...
            'status_ext',            mrm_ext_status, ...
            'status_cut05',          mrm_cut05_status, ...
            'ext_protected_ok',      ext_protected_ok, ...
            'ext_missing_protected', {ext_missing_rxns}, ...
            'Jmin_cut1',             Jmin_cut1, ...
            'Jmin_ext',              Jmin_ext, ...
            'Jmin_cut05',            Jmin_cut05, ...
            'Jall_cut1',             info_cut1.JnzAll, ...
            'Jall_ext',              info_ext.JnzAll, ...
            'Jall_cut05',            info_cut05.JnzAll, ...
            'loopless_fallback',     [info_cut1.LooplessFallback, info_ext.LooplessFallback, info_cut05.LooplessFallback], ...
            'Jmin_rxns',             {model.rxns}, ...
            'eliList_strict',        {eliList}, ...
            'diet_mapRate',          mapInfo.mapRate, ...
            'diet_unmapped',         {mapInfo.unmapped});
        parsave(saveFile, saveStruct);

        localResults(d, 1:nBaseCols) = {modelName, dietLabel, WTgrowth_plain, suppGrowth, wasSupplemented, addedStr, WTRxns, ...
            mrm_cut1_growth, mrm_cut1_rxns, mrm_cut1_status, ...
            mrm_ext_growth,  mrm_ext_rxns,  mrm_ext_status, ext_protected_ok, ext_missing_count, ...
            mrm_cut05_growth, mrm_cut05_rxns, mrm_cut05_status};
        localResults(d, nBaseCols+6:nCols) = {count_internal(mrm_cut1_model), count_internal(mrm_ext_model), ...
            count_internal(mrm_cut05_model), size(Jmin_cut1, 1), size(Jmin_ext, 1), size(Jmin_cut05, 1), ...
            info_cut1.LooplessFallback, info_ext.LooplessFallback, info_cut05.LooplessFallback};
    end

    fprintf('%s processed in %.2f mins.\n', modelName, toc(ModelTimer)/60);
    ParpoolResults{m} = localResults;
end

MasterResults = vertcat(ParpoolResults{:});
Elapsed = toc(OverallTimer);

fprintf('\n------------------------------------------------\n');
fprintf('ALL MODELS COMPLETED\nTotal Time : %.2f minutes\n', Elapsed/60);

if ~isempty(MasterResults)
    ResultTable = cell2table(MasterResults, 'VariableNames', summaryHeaders);
    % [2026-12-11] Readable CSV: blank = not applicable, yes/no flags, 0 = real zero;
    % every column is explained in minReactModels_ColumnGuide.csv
    writetable(readableSummary(ResultTable), fullfile(output_dir, 'minReactModels_Summary.csv'));
    writeColumnGuide(fullfile(output_dir, 'minReactModels_ColumnGuide.csv'));

    % Wide summary: one row per model, every long column repeated per condition as
    % <HF|WES|UNC>_<long column name> (2026-12-11: same names as the long file)
    models = unique(ResultTable.Model, 'stable');
    WideTable = table(models(:), 'VariableNames', {'Model'});
    longCols = setdiff(ResultTable.Properties.VariableNames, {'Model', 'Diet'}, 'stable');
    if ~RUN_CUT05
        longCols = longCols(~contains(longCols, 'cut05'));
    end
    nM = height(WideTable);
    for d = 1:nDiets
        rowOf = zeros(nM, 1);
        for i = 1:nM
            idx = find(strcmp(ResultTable.Model, WideTable.Model{i}) & strcmp(ResultTable.Diet, dietLabels{d}), 1);
            if ~isempty(idx), rowOf(i) = idx; end
        end
        for c = 1:numel(longCols)
            src  = ResultTable.(longCols{c});
            vals = cell(nM, 1);            % [] = model missing for this condition -> blank
            for i = 1:nM
                if rowOf(i) == 0, continue; end
                if iscell(src), vals{i} = src{rowOf(i)}; else, vals{i} = src(rowOf(i)); end
            end
            WideTable.([dietShort{d} '_' longCols{c}]) = vals;
        end
    end

    wideFile = fullfile(output_dir, 'minReactModels_WideSummary.csv');
    writetable(readableSummary(WideTable), wideFile);
    fprintf('Wide summary saved to %s\n', wideFile);
end


% --- LOCAL HELPER FUNCTIONS ---

function info = empty_mr_info()
    info = struct('RxnClasses', [], 'LooplessFallback', false, 'JnzAll', sparse(false(0, 0)), 'JnzRxns', zeros(0, 1));
end

function [minimalModel, MRMgrowth, MRMRxns, status, Jmin, mrInfo] = get_minimal_reactome(currentModel, st, refGrowth, eliList, RxnClasses)
    % Jmin: all alternative minimal reactomes (rows, 0/1 over currentModel.rxns), saved for variability analysis
    % mrInfo: RxnClasses (reusable for another eliList at the same cutoff), LooplessFallback,
    %         JnzAll (every viable candidate, sparse logical rows), JnzRxns (their sizes)
    S_ = pipelineSettings();   % viability threshold and minReact tolerance
    viab = S_.viabilityTol;
    Jmin         = [];
    mrInfo       = empty_mr_info();
    % Strictly empty/NaN defaults: NEVER return the unreduced WT model on failure
    minimalModel = [];
    MRMgrowth    = NaN;
    MRMRxns      = NaN;
    status       = 'Unreducible';

    nOrigRxns = numel(currentModel.rxns);

    try
        if nargin < 5, RxnClasses = []; end
        [Jmin_temp, ~, mrOut] = minReact(currentModel, st, S_.minReactTol, eliList, RxnClasses);
        Jmin = double(Jmin_temp);
        mrInfo.RxnClasses       = mrOut.RxnClasses;
        mrInfo.LooplessFallback = logical(mrOut.LooplessFallback);
        mrInfo.JnzAll           = sparse(logical(mrOut.JnzAll));
        mrInfo.JnzRxns          = mrOut.JnzRxns;
        if mrInfo.LooplessFallback
            fprintf('[WARN] pFBALocal used the plain-FVA fallback (loopless FVA infeasible).\n');
        end
    catch ME
        status = ['MINREACT_FAILED: ' ME.message];
        fprintf('[ERROR] minReact failed: %s\n', ME.message);
        return;
    end

    if isempty(Jmin)
        status = 'MINREACT_EMPTY';
        return;
    end

    viableFound = false;
    best_f      = -Inf;
    best_model  = [];
    best_rxns   = Inf;

    min_threshold = max(st * refGrowth, viab);

    for alt = 1:size(Jmin, 1)
        keepMask = logical(Jmin(alt, :))';
        if sum(keepMask) >= nOrigRxns || sum(keepMask) == 0
            continue;
        end

        candidateModel = removeRxns(currentModel, currentModel.rxns(~keepMask));
        if isempty(candidateModel.rxns) || numel(candidateModel.rxns) >= nOrigRxns
            continue;
        end

        cSol = optimizeCbModel(candidateModel, 'max', 'one');
        if ~isempty(cSol) && cSol.stat == 1 && cSol.f >= viab
            if cSol.f > best_f
                best_f     = cSol.f;
                best_model = candidateModel;
                best_rxns  = numel(candidateModel.rxns);
            end

            if cSol.f >= min_threshold * (1 - 1e-4) - 1e-7
                if ~viableFound || numel(candidateModel.rxns) < MRMRxns
                    viableFound  = true;
                    minimalModel = candidateModel;
                    MRMgrowth    = cSol.f;
                    MRMRxns      = numel(candidateModel.rxns);
                    status       = 'PASS';
                end
            end
        end
    end

    if ~viableFound && ~isempty(best_model) && best_f >= viab && best_rxns < nOrigRxns
        minimalModel = best_model;
        MRMgrowth    = best_f;
        MRMRxns      = best_rxns;
        status       = 'SuboptimalMRM';
    end
end

function check_minreact_solver_override()
    mrPath = which('minReact');
    if isempty(mrPath)
        warning('minReact.m was not found on the MATLAB path.');
        return;
    end
    try
        txt = fileread(mrPath);
        lines = regexp(txt, '\r?\n', 'split');
        for li = 1:numel(lines)
            codePart = regexprep(lines{li}, '%.*$', '');
            if contains(codePart, 'initCobraToolbox') || contains(codePart, 'ibm_cplex') ...
                    || contains(codePart, 'changeCobraSolver')
                warning('minReact.m line %d contains "%s". Remove it so the Gurobi settings from this script are used.', ...
                    li, strtrim(codePart));
            end
        end
    catch ME
        warning('Could not read minReact.m for the pre-flight check: %s (%s)', ME.message, ME.identifier);
    end
    % [FIX 2026-11-29] The MinReact folder ships old COBRA 2 copies of sparseLP and
    % fastFVA in subfolders. If they are on the path they shadow the COBRA Toolbox 3
    % versions. Add only the MinReact root folder (addpath, not genpath).
    mrDir = fileparts(mrPath);
    shadowNames = {'sparseLP', 'fastFVA', 'optimizeCardinality'};
    for k = 1:numel(shadowNames)
        fPath = which(shadowNames{k});
        if ~isempty(fPath) && startsWith(fPath, mrDir) && ~strcmp(fileparts(fPath), mrDir)
            warning('%s resolves to %s (old COBRA 2 copy). Remove the MinReact subfolders from the path.', ...
                shadowNames{k}, fPath);
        end
    end
end

% find_minimal_supplement / is_drug_exchange moved to findMinimalSupplement.m
% (2026-12-11, COBRApy minimal_medium rescue).

function [isExch, isTransp] = classify_interface_rxns(model)
% Exchange = starts with EX_; transporter = any metabolite in the extracellular
% compartment [e] / (e) (and not an exchange)
    isExch = startsWith(model.rxns, 'EX_');
    isExt  = endsWith(model.mets, '[e]') | endsWith(model.mets, '(e)');
    isTransp = (any(model.S(isExt, :) ~= 0, 1))' & ~isExch;
end

function n = count_internal(m)
% Number of internal (non-exchange, non-transport) reactions; NaN if no model
    if isempty(m) || ~isstruct(m)
        n = NaN;
        return;
    end
    [isExch, isTransp] = classify_interface_rxns(m);
    n = sum(~isExch & ~isTransp);
end

function out = local_iif(cond, a, b)
    if cond
        out = a;
    else
        out = b;
    end
end

function parsave(fname, dataStruct)
    save(fname, '-struct', 'dataStruct', '-v7.3');
end