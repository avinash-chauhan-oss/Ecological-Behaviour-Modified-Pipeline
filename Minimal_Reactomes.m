% MINIMAL_REACTOMES (fixed 2026-11-29, updated 2026-12-03)
% Compatible with MATLAB R2019b. Pure MATLAB + COBRA Toolbox + Gurobi (no Python).
%
% Pipeline per model-condition (High_Fiber, Western, Unconstrained):
%   1) Apply plain diet and record plain-diet WTGrowth.
%   2) If WTGrowth < 1e-6, find a minimal supplement in MATLAB (MILP: fewest
%      extra exchange uptakes that restore growth; oxygen stays closed, biomass
%      exchange keeps secretion open). Apply the supplement ONLY while building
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
%   - Minimal supplement: picked by actual extra uptake flux, intTol 1e-9,
%     guards for an empty MILP result, warning when the MILP is not proven optimal.

OverallTimer = tic;

% --- CONFIGURATION ---
RUN_CUT05        = false; % Set true only if you want the separate 0.5 cutoff arm
RESCUE_MIN_GROWTH = 0.01;  % Target growth (1/h) for the minimal-supplement rescue (capped at 95% of max)
VIABILITY_TOL     = 1e-6;  % Same threshold for extinction and for 'WT grows on the plain diet'
rng(0);                    % Fixed seed (no random sampling is used, kept for reproducibility)

base_dir   = pwd;
diet_dir   = fullfile(base_dir, 'Diets');
output_dir = fullfile(base_dir, 'minReactModels');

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

model_names = {
    'Acidaminococcus_fermentans_DSM_20731.mat'; 'Akkermansia_muciniphila_ATCC_BAA_835.mat';
    'Alistipes_finegoldii_DSM_17242.mat'; 'Alistipes_putredinis_DSM_17216.mat'; 'Alistipes_shahii_WAL_8301.mat';
    'Bacteroides_caccae_ATCC_43185.mat'; 'Bacteroides_coprocola_M16_DSM_17136.mat'; 'Bacteroides_eggerthii_DSM_20697.mat';
    'Bacteroides_fragilis_NCTC_9343.mat'; 'Bacteroides_intestinalis_341_DSM_17393.mat'; 'Bacteroides_stercoris_ATCC_43183.mat';
    'Bacteroides_thetaiotaomicron_VPI_5482.mat'; 'Bacteroides_uniformis_ATCC_8492.mat'; 'Bifidobacterium_adolescentis_ATCC_15703.mat';
    'Bifidobacterium_bifidum_PRL2010.mat'; 'Bifidobacterium_longum_NCC2705.mat'; 'Bilophila_wadsworthia_3_1_6.mat';
    'Blautia_wexlerae_DSM_19850.mat'; 'Citrobacter_amalonaticus_Y19.mat'; 'Clostridium_clostridioforme_CM201.mat';
    'Collinsella_tanakaei_YIT_12063.mat'; 'Coprococcus_catus_GD_7.mat'; 'Desulfovibrio_desulfuricans_subsp_desulfuricans_DSM_642.mat';
    'Desulfovibrio_piger_ATCC_29098.mat'; 'Dialister_invisus_DSM_15470.mat'; 'Dorea_longicatena_DSM_13814.mat';
    'Enterobacter_cloacae_EcWSU1.mat'; 'Enterococcus_faecium_TX1330.mat'; 'Escherichia_coli_str_K_12_substr_MG1655.mat';
    'Eubacterium_rectale_M104_1.mat'; 'Faecalibacterium_prausnitzii_L2_6.mat'; 'Fusobacterium_varium_ATCC_27725.mat';
    'Haemophilus_parainfluenzae_T3T1.mat'; 'Helicobacter_pylori_26695.mat'; 'Klebsiella_pneumoniae_pneumoniae_MGH78578.mat';
    'Lactobacillus_mucosae_LM1.mat'; 'Lactobacillus_reuteri_SD2112_ATCC_55730.mat'; 'Megasphaera_elsdenii_DSM_20460.mat';
    'Parabacteroides_distasonis_ATCC_8503.mat'; 'Parabacteroides_johnsonii_DSM_18315.mat'; 'Phascolarctobacterium_succinatutens_YIT_12067.mat';
    'Prevotella_ruminicola_23.mat'; 'Pseudoflavonifractor_capillosus_strain_ATCC_29799.mat'; 'Roseburia_intestinalis_L1_82.mat';
    'Roseburia_inulinivorans_DSM_16841.mat'; 'Ruminococcus_bromii_L2_63.mat'; 'Ruminococcus_callidus_ATCC_2776001.mat';
    'Ruminococcus_torques_ATCC_27756.mat'; 'Shigella_flexneri_2002017.mat'; 'Streptococcus_salivarius_JIM8777.mat';
    'Subdoligranulum_variabile_DSM_15176.mat'; 'Veillonella_atypica_ACS_049_V_Sch6.mat'
};
model_files = struct('name', model_names, 'isdir', num2cell(false(size(model_names))));
nModels = numel(model_files);

% 3 conditions: High_Fiber, Western, and Unconstrained (O2 closed, no biomass uptake)
dietFileNames = {'high_fiber_vmh', 'Western_VMH', ''};
dietLabels    = {'High_Fiber',     'Western',     'Unconstrained'};
dietShort     = {'HF',             'WES',         'UNC'};
nDiets = numel(dietLabels);

DietTables = cell(nDiets, 1);
DietPaths  = cell(nDiets, 1);
for d = 1:nDiets
    if ~isempty(dietFileNames{d})
        file = fullfile(diet_dir, [dietFileNames{d} '.txt']);
        DietPaths{d} = file;
        T = readtable(file, 'FileType', 'text', 'Delimiter', '\t', 'ReadVariableNames', false);
        rxns = strtrim(cellstr(T{:,1}));
        rxns = strrep(rxns, '[u]', '(e)');
        rxns = strrep(rxns, 'EX_H2(e)', 'EX_h2(e)');
        rxns = strrep(rxns, 'EX_glc(e)', 'EX_glc_D(e)');
        DietTables{d}.rxns = rxns;
        DietTables{d}.lbs  = double(T{:,2});
    else
        DietPaths{d}  = '';
        DietTables{d} = [];
    end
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

        % 2. Rescue via a MATLAB minimal supplement if WT fails on plain diet
        if WTgrowth_plain < VIABILITY_TOL
            if strcmpi(dietLabel, 'Unconstrained')
                localResults(d, 1:nBaseCols) = {modelName, dietLabel, 0, NaN, false, '', WTRxns, ...
                    NaN, NaN, 'WT_Extinction', NaN, NaN, 'WT_Extinction', false, NaN, NaN, NaN, 'WT_Extinction'};
                continue;
            end

            [addedRxns, addedLbs, rescueErr] = find_minimal_supplement(plainModel, RESCUE_MIN_GROWTH);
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
                if ~isempty(WTsol_supp) && WTsol_supp.stat == 1 && WTsol_supp.f >= 1e-6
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
    writetable(ResultTable, fullfile(output_dir, 'minReactModels_Summary.csv'));

    models = unique(ResultTable.Model, 'stable');
    WideTable = table(models(:), 'VariableNames', {'Model'});

    for d = 1:nDiets
        nM = height(WideTable);
        wt       = nan(nM, 1);
        supp_g   = nan(nM, 1);
        was_supp = false(nM, 1);
        wt_rxns  = nan(nM, 1);
        mrm_c1   = nan(nM, 1); rxn_c1   = nan(nM, 1); st_c1   = repmat({''}, nM, 1);
        mrm_ext  = nan(nM, 1); rxn_ext  = nan(nM, 1); st_ext  = repmat({''}, nM, 1);
        ext_ok   = false(nM, 1);
        mrm_c05  = nan(nM, 1); rxn_c05  = nan(nM, 1); st_c05  = repmat({''}, nM, 1);

        for i = 1:nM
            idx = find(strcmp(ResultTable.Model, WideTable.Model{i}) & ...
                       strcmp(ResultTable.Diet, dietLabels{d}), 1);
            if ~isempty(idx)
                wt(i)       = ResultTable.WTGrowth(idx);
                supp_g(i)   = ResultTable.SupplementedGrowth(idx);
                was_supp(i) = ResultTable.WasSupplemented(idx);
                wt_rxns(i)  = ResultTable.WTRxns(idx);
                mrm_c1(i)   = ResultTable.MRM_cut1_Growth(idx);
                rxn_c1(i)   = ResultTable.MRM_cut1_Rxns(idx);
                st_c1{i}    = ResultTable.Status_cut1{idx};
                mrm_ext(i)  = ResultTable.MRM_ext_Growth(idx);
                rxn_ext(i)  = ResultTable.MRM_ext_Rxns(idx);
                st_ext{i}   = ResultTable.Status_ext{idx};
                ext_ok(i)   = ResultTable.Ext_Protected_OK(idx);
                mrm_c05(i)  = ResultTable.MRM_cut05_Growth(idx);
                rxn_c05(i)  = ResultTable.MRM_cut05_Rxns(idx);
                st_c05{i}   = ResultTable.Status_cut05{idx};
            end
        end

        pfx = dietShort{d};
        WideTable.([pfx '_WT_Growth'])     = wt;
        WideTable.([pfx '_Supp_Growth'])   = supp_g;
        WideTable.([pfx '_Was_Supp'])      = was_supp;
        WideTable.([pfx '_WT_Rxns'])       = wt_rxns;
        WideTable.([pfx '_MRM_cut1'])      = mrm_c1;
        WideTable.([pfx '_Rxns_cut1'])     = rxn_c1;
        WideTable.([pfx '_Status_cut1'])   = st_c1;
        WideTable.([pfx '_MRM_ext'])       = mrm_ext;
        WideTable.([pfx '_Rxns_ext'])      = rxn_ext;
        WideTable.([pfx '_Status_ext'])    = st_ext;
        WideTable.([pfx '_Ext_Prot_OK'])   = ext_ok;
        WideTable.([pfx '_DietMapRate'])   = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'DietMapRate');
        WideTable.([pfx '_WT_IntRxns'])    = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'WT_InternalRxns');
        WideTable.([pfx '_IntRxns_cut1'])  = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'MRM_cut1_InternalRxns');
        WideTable.([pfx '_IntRxns_ext'])   = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'MRM_ext_InternalRxns');
        WideTable.([pfx '_LooplessFallback_cut1']) = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'LooplessFallback_cut1');
        WideTable.([pfx '_LooplessFallback_ext'])  = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'LooplessFallback_ext');
        if RUN_CUT05
            WideTable.([pfx '_MRM_cut05'])    = mrm_c05;
            WideTable.([pfx '_Rxns_cut05'])   = rxn_c05;
            WideTable.([pfx '_Status_cut05']) = st_c05;
            WideTable.([pfx '_IntRxns_cut05']) = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'MRM_cut05_InternalRxns');
            WideTable.([pfx '_LooplessFallback_cut05']) = pick_col(ResultTable, WideTable.Model, dietLabels{d}, 'LooplessFallback_cut05');
        end
    end

    wideFile = fullfile(output_dir, 'minReactModels_WideSummary.csv');
    writetable(WideTable, wideFile);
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
        [Jmin_temp, ~, mrOut] = minReact(currentModel, st, 1e-8, eliList, RxnClasses);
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

    min_threshold = max(st * refGrowth, 1e-6);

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
        if ~isempty(cSol) && cSol.stat == 1 && cSol.f >= 1e-6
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

    if ~viableFound && ~isempty(best_model) && best_f >= 1e-6 && best_rxns < nOrigRxns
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

function [addedRxns, addedLbs, errMsg] = find_minimal_supplement(model, minGrowth)
% Fewest extra exchange uptakes that let the model grow (MATLAB replacement of the
% old COBRApy minimal_medium helper). Oxygen stays closed; the biomass exchange is
% never used as a nutrient and keeps secretion open.
%   addedRxns : exchange reactions whose uptake must be increased
%   addedLbs  : new lower bounds (negative = uptake) for those reactions
    addedRxns = {};
    addedLbs  = [];
    errMsg    = '';
    try
        rx     = model.rxns(:);
        exMask = startsWith(rx, 'EX_');
        o2Mask = ~cellfun(@isempty, regexpi(rx, '^EX_o2(\(|\[|_|$)'));
        bioMask = contains(lower(rx), 'biomass') | ~cellfun(@isempty, regexpi(rx, '^EX_bio[0-9]+(\(|\[|_|$)'));
        cand   = exMask & ~o2Mask & ~bioMask;

        plainLb = model.lb;
        bioIdx  = find(model.c ~= 0);
        model.lb(bioMask & exMask) = 0;
        model.ub(bioMask & exMask) = 1000;

        % Step 1: how much growth is possible if every candidate can take up 10 (then 1000)
        maxG = NaN;
        for openVal = [10, 1000]
            openModel = model;
            openModel.lb(cand) = min(plainLb(cand), -openVal);
            openModel.ub(cand) = max(openModel.ub(cand), 0);
            sol = optimizeCbModel(openModel, 'max');
            if ~isempty(sol) && sol.stat == 1 && sol.f >= 1e-6
                maxG = sol.f;
                break;
            end
        end
        if isnan(maxG)
            errMsg = 'Infeasible anaerobically even with all non-O2 exchanges open';
            return;
        end
        targetG = min(minGrowth, 0.95 * maxG);

        % Step 2: MILP, minimise the (weighted) number of exchanges whose uptake exceeds the diet
        LP = buildOptProblemFromModel(openModel);
        [m, n] = size(LP.A);
        candIdx = find(cand & (openModel.lb < plainLb - 1e-12));
        k = numel(candIdx);
        if k == 0
            errMsg = 'No candidate exchanges to supplement';
            return;
        end
        U = plainLb(candIdx) - openModel.lb(candIdx);   % extra uptake allowed when y = 1

        % v_j + U_j * y_j >= plainLb_j  (extra uptake only if y_j = 1)
        Arow = sparse(1:k, candIdx, 1, k, n);
        Ybin = sparse(1:k, 1:k, U, k, k);

        MILP = struct();
        MILP.A       = [LP.A, sparse(m, k); Arow, Ybin];
        MILP.b       = [LP.b(:); plainLb(candIdx)];
        MILP.csense  = [LP.csense(:); repmat('G', k, 1)];
        MILP.lb      = [LP.lb(:); zeros(k, 1)];
        MILP.ub      = [LP.ub(:); ones(k, 1)];
        MILP.lb(bioIdx) = max(MILP.lb(bioIdx), targetG);
        % [2026-12-03] Drug / xenobiotic compounds (metabolites used by an AGORA2
        % 'Drug metabolism' reaction, e.g. 7-aminoclonazepam) cost 100 instead of 1,
        % so they are chosen only when no set of physiological nutrients works.
        w = ones(k, 1);
        w(is_drug_exchange(openModel, candIdx)) = 100;
        MILP.c       = [zeros(n, 1); w];
        MILP.osense  = 1;   % minimise
        MILP.vartype = [repmat('C', n, 1); repmat('B', k, 1)];
        MILP.x0      = [];

        % intTol 1e-9: with the default 1e-5 a binary at ~1e-5 could allow
        % 1e-4..1e-2 of uptake that the y variables do not report
        solM = solveCobraMILP(MILP, 'timeLimit', 300, 'printLevel', 0, 'intTol', 1e-9);
        if isempty(solM) || ~isfield(solM, 'stat') || ~(solM.stat == 1 || solM.stat == 3) ...
                || ~isfield(solM, 'full') || isempty(solM.full)
            statVal = NaN;
            if ~isempty(solM) && isfield(solM, 'stat'), statVal = solM.stat; end
            errMsg = sprintf('MINIMAL_SUPPLEMENT_MILP_STAT_%g', statVal);
            return;
        end
        if solM.stat == 3
            warning('minSupp:NotProven', 'Supplement MILP stopped early (stat 3); the supplement may not be minimal.');
        end

        % Pick by the actual extra uptake flux (not by y): never drops a trace
        % nutrient the solution uses, never adds one it does not use
        v = solM.full(1:n);
        pick = v(candIdx) < plainLb(candIdx) - 1e-9;
        sel  = candIdx(pick);
        addedRxns = rx(sel);
        addedLbs  = min(plainLb(sel), -max(1.10 * abs(v(sel)), 0.1));
    catch ME
        errMsg = ['MINIMAL_SUPPLEMENT_ERROR: ' ME.message];
        addedRxns = {};
        addedLbs  = [];
    end
end

function tf = is_drug_exchange(model, exIdx)
% True for exchanges whose metabolite (any compartment) takes part in a reaction of
% the 'Drug metabolism' subsystem. Models without subSystems: all false.
    tf = false(numel(exIdx), 1);
    if ~isfield(model, 'subSystems'), return; end
    ss = model.subSystems(:);
    for i = 1:numel(ss)
        while iscell(ss{i}) && ~isempty(ss{i}), ss{i} = ss{i}{1}; end
        if ~ischar(ss{i}), ss{i} = ''; end
    end
    drugRxn = strcmpi(strtrim(ss), 'Drug metabolism');
    if ~any(drugRxn), return; end
    metBase  = regexprep(model.mets, '\[[^\]]*\]$|\([^\)]*\)$', '');
    drugMets = unique(metBase(any(model.S(:, drugRxn) ~= 0, 2)));
    drugMets = setdiff(drugMets, {'h', 'h2o', 'nad', 'nadh', 'nadp', 'nadph', 'nh4', 'co2', 'o2', 'pi', 'atp', 'adp'});
    for j = 1:numel(exIdx)
        exMets = metBase(model.S(:, exIdx(j)) ~= 0);
        tf(j) = any(ismember(exMets, drugMets));
    end
end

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

function v = pick_col(T, models, dietLabel, colName)
    v = nan(numel(models), 1);
    for i = 1:numel(models)
        idx = find(strcmp(T.Model, models{i}) & strcmp(T.Diet, dietLabel), 1);
        if ~isempty(idx)
            v(i) = T.(colName)(idx);
        end
    end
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