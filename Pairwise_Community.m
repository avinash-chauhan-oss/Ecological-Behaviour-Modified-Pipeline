% PAIRWISE COMMUNITY ANALYSIS (WT & MRM) (fixed 2026-11-29, updated 2026-12-03)
%
% 2026-12-03:
%   - An MRM arm is used only if Minimal_Reactomes marked it PASS or
%     Supplemented_PASS; any other status (e.g. SuboptimalMRM) is written as
%     'MRM_STATUS_<status>' and the pair is left out of that arm.
%   - Error logs include ME.identifier; assert_csense reports a missing csense
%     correctly.
%   - Coupling constraints are NOT used (by design, matches flowchart 3); see README.
% Compatible with MATLAB R2019b.
%
% Evaluates pairwise communities for 52 AGORA2 models under three conditions:
%   1) High_Fiber    (original diet; member supplements optional, see below)
%   2) Western       (original diet; member supplements optional, see below)
%   3) Unconstrained (oxygen closed, no biomass uptake)
%
% Diets are applied ONCE, on the community lumen exchanges (EX_*[u]). Each
% member's own EX_ bounds are opened before joining, so any diet stored in the
% saved MRM .mat files is ignored here by design.
%
% Coexistence is IMPOSED, as in the standard method (simulatePairwiseInteractions):
% each member's biomass has a floor of 0.001 in the joint model. No fixed
% abundance ratio (e.g. 10:1) is used. Biomass cannot be passed between members
% through the lumen, and the merged model is checked for csense size and open
% IEX bounds before use (see also Validate_PreRun.m).
%
% For WT and every MRM arm (cut1, ext, and optional cut05):
%   - Saves total community growth and each member's biomass flux in the pair.
%   - Computes growth alone in the same joined model (partner rxns zeroed, 0.001 floor removed).
%   - Runs FVA on both biomass reactions with total biomass >= 99.99% of optimum.
%   - Distinguishes low-growth (<0.001) vs. no-coexistence (<1e-6) on floor failure.
%   - Logs all errors and writes pair status + partner supplementation columns.

OverallTimer = tic;
rng(0); % fixed seed (no random sampling is used, kept for reproducibility)

% --- CONFIGURATION ---
RUN_CUT05  = false; % Must match Minimal_Reactomes.m setting
APPLY_SUPPLEMENT_IN_PAIR = false; % true = also open the minimal supplement that
                                  % Minimal_Reactomes found for a member that could
                                  % not grow on the plain diet (WT and MRM arms alike)

base_dir   = pwd;
diet_dir   = fullfile(base_dir, 'Diets');
mt_dir     = fullfile(base_dir, 'minReactModels');
output_csv = fullfile(base_dir, 'Community_Results_Wide_52Models.csv');

% Record full console log to disk
diary(fullfile(base_dir, 'Pairwise_Community_log.txt'));
diaryCleanup = onCleanup(@() diary('off')); %#ok<NASGU>

fprintf('\n-----------------------------------------------------\n');
fprintf('INITIATING PAIRWISE COMMUNITY ANALYSIS\n');
fprintf('-----------------------------------------------------\n');

changeCobraSolver('gurobi', 'LP', 0);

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

Pairs  = nchoosek(1:nModels, 2);
nPairs = size(Pairs, 1);

% 3 conditions: High_Fiber, Western, and Unconstrained (O2 & biomass exchange closed)
% Only these two diet files (VMH tables) are used; any other file in Diets\ is ignored.
dietFileNames = {'high_fiber_vmh', 'Western_VMH', ''};
dietLabels    = {'High_Fiber',     'Western',     'Unconstrained'};
nDiets = numel(dietLabels);
DietTables = cell(nDiets, 1);

for d = 1:nDiets
    if ~isempty(dietFileNames{d})
        file = fullfile(diet_dir, [dietFileNames{d} '.txt']);
        T = readtable(file, 'FileType', 'text', 'Delimiter', '\t', 'ReadVariableNames', false);
        rxns = strtrim(cellstr(T{:,1}));
        rxns = strrep(rxns, '[u]', '(e)');
        rxns = strrep(rxns, 'EX_H2(e)', 'EX_h2(e)');
        rxns = strrep(rxns, 'EX_glc(e)', 'EX_glc_D(e)');
        DietTables{d}.rxns = rxns;
        DietTables{d}.lbs  = double(T{:,2});
    else
        DietTables{d} = [];
    end
end

if RUN_CUT05
    mrmCuts = {'cut1', 'ext', 'cut05'};
else
    mrmCuts = {'cut1', 'ext'};
end
nCuts = numel(mrmCuts);

% 13 metrics per arm + 1 Partner_Supp flag per diet
colsPerArm  = 13;
colsPerDiet = 1 + colsPerArm * (1 + nCuts);
nHeaders    = 1 + nDiets * colsPerDiet;

headers  = cell(1, nHeaders);
isStrCol = false(1, nHeaders);
headers{1}  = 'Community';
isStrCol(1) = true;

idxH = 2;
for d = 1:nDiets
    dn = dietLabels{d};
    headers{idxH}  = sprintf('Partner_Supp_%s', dn);
    isStrCol(idxH) = true;
    idxH = idxH + 1;

    armNames = [{'WT'}, cellfun(@(c) ['MRM_' c], mrmCuts, 'UniformOutput', false)];
    for a = 1:numel(armNames)
        an = armNames{a};
        armCols = { ...
            sprintf('%s_Status_%s',   an, dn), ...
            sprintf('%s_Rxns_%s',     an, dn), ...
            sprintf('%s_Growth_%s',   an, dn), ...
            sprintf('%s_M1_Pair_%s',  an, dn), ...
            sprintf('%s_M2_Pair_%s',  an, dn), ...
            sprintf('%s_M1_Alone_%s', an, dn), ...
            sprintf('%s_M2_Alone_%s', an, dn), ...
            sprintf('%s_M1_Min_%s',   an, dn), ...
            sprintf('%s_M1_Max_%s',   an, dn), ...
            sprintf('%s_M2_Min_%s',   an, dn), ...
            sprintf('%s_M2_Max_%s',   an, dn), ...
            sprintf('%s_M1_FVAWidth_%s', an, dn), ...
            sprintf('%s_M2_FVAWidth_%s', an, dn) ...
        };
        headers(idxH : idxH + colsPerArm - 1) = armCols;
        isStrCol(idxH) = true;
        idxH = idxH + colsPerArm;
    end
end

if isempty(gcp('nocreate'))
    parpool('local');
end

WorkerResults = cell(nPairs, 1);
fprintf('Evaluating %d pairwise communities across %d conditions...\n', nPairs, nDiets);

parfor p = 1:nPairs
    changeCobraSolver('gurobi', 'LP', 0);

    idx1 = Pairs(p, 1);
    idx2 = Pairs(p, 2);
    [~, name1] = fileparts(model_files(idx1).name);
    [~, name2] = fileparts(model_files(idx2).name);
    communityName = [name1 '_AND_' name2];

    % Pre-initialize homogeneous column types (char -> '', numeric -> NaN)
    LocalRow = cell(1, nHeaders);
    for cIdx = 1:nHeaders
        if isStrCol(cIdx)
            LocalRow{cIdx} = '';
        else
            LocalRow{cIdx} = NaN;
        end
    end
    LocalRow{1} = communityName;

    % --- BUILD JOINED WT MODEL ---
    wtBuildOK    = false;
    wtBuildErr   = '';
    WT_Community = [];
    bioIdx1_WT   = [];
    bioIdx2_WT   = [];

    try
        S1 = load(fullfile(base_dir, model_files(idx1).name));
        fn1 = fieldnames(S1); model1_WT = [];
        for k = 1:numel(fn1)
            tmp = S1.(fn1{k});
            if isstruct(tmp) && isfield(tmp, 'rxns') && isfield(tmp, 'mets'), model1_WT = tmp; break; end
        end

        S2 = load(fullfile(base_dir, model_files(idx2).name));
        fn2 = fieldnames(S2); model2_WT = [];
        for k = 1:numel(fn2)
            tmp = S2.(fn2{k});
            if isstruct(tmp) && isfield(tmp, 'rxns') && isfield(tmp, 'mets'), model2_WT = tmp; break; end
        end

        if iscell(model1_WT), model1_WT = model1_WT{1}; end
        if iscell(model2_WT), model2_WT = model2_WT{1}; end
        if isempty(model1_WT) || isempty(model2_WT)
            error('Could not locate COBRA model struct in WT .mat files.');
        end

        model1_WT.rxns = strtrim(model1_WT.rxns(:));
        model2_WT.rxns = strtrim(model2_WT.rxns(:));

        model1_WT = ensure_member_csense(model1_WT);
        model2_WT = ensure_member_csense(model2_WT);

        model1_WT = open_member_exchanges(model1_WT);
        model2_WT = open_member_exchanges(model2_WT);

        bio1_WT = model1_WT.rxns(model1_WT.c ~= 0);
        bio2_WT = model2_WT.rxns(model2_WT.c ~= 0);
        if isempty(bio1_WT) || isempty(bio2_WT)
            error('Missing biomass objective reaction in WT model.');
        end

        [model1_WT, model2_WT] = strip_noncore_fields(model1_WT, model2_WT);

        WT_Community = createMultipleSpeciesModel( ...
            {model1_WT; model2_WT}, {bio1_WT{1}; bio2_WT{1}}, ...
            'nameTagsModels', {'model1_'; 'model2_'}, 'mergeGenesFlag', false);

        WT_Community.rxns = strtrim(WT_Community.rxns(:));
        WT_Community = check_and_close_merged(WT_Community);
        WT_Community.c(:) = 0;

        bioIdx1_WT = find(strcmp(WT_Community.rxns, ['model1_' bio1_WT{1}]), 1);
        bioIdx2_WT = find(strcmp(WT_Community.rxns, ['model2_' bio2_WT{1}]), 1);
        if isempty(bioIdx1_WT), bioIdx1_WT = find(endsWith(WT_Community.rxns, ['model1_' bio1_WT{1}]), 1); end
        if isempty(bioIdx2_WT), bioIdx2_WT = find(endsWith(WT_Community.rxns, ['model2_' bio2_WT{1}]), 1); end

        if isempty(bioIdx1_WT) || isempty(bioIdx2_WT)
            error('Biomass reactions not found after joining WT community.');
        end

        WT_Community.c(bioIdx1_WT)  = 1;
        WT_Community.c(bioIdx2_WT)  = 1;
        WT_Community.lb(bioIdx1_WT) = 0.001;
        WT_Community.lb(bioIdx2_WT) = 0.001;
        wtBuildOK = true;
    catch ME
        wtBuildErr = ['WT_BUILD_ERROR: ' ME.message];
        fprintf('[ERROR] Pair %s WT build failed: %s (%s)\n', communityName, ME.message, ME.identifier);
    end

    % --- EVALUATE ALL 3 CONDITIONS ---
    for d = 1:nDiets
        col = 2 + (d - 1) * colsPerDiet;
        dietLabel = dietLabels{d};

        mtFile1 = fullfile(mt_dir, dietLabel, [name1 '.mat']);
        mtFile2 = fullfile(mt_dir, dietLabel, [name2 '.mat']);
        MS1 = []; MS2 = [];
        suppFlag = 'Unknown';

        if exist(mtFile1, 'file') && exist(mtFile2, 'file')
            try
                MS1 = load(mtFile1);
                MS2 = load(mtFile2);
                s1 = isfield(MS1, 'wasSupplemented') && logical(MS1.wasSupplemented);
                s2 = isfield(MS2, 'wasSupplemented') && logical(MS2.wasSupplemented);
                if s1 && s2
                    suppFlag = 'Both';
                elseif s1
                    suppFlag = 'M1';
                elseif s2
                    suppFlag = 'M2';
                else
                    suppFlag = 'None';
                end
            catch ME
                suppFlag = 'LOAD_ERROR';
                fprintf('[ERROR] Pair %s (%s) MRM .mat load failed: %s (%s)\n', communityName, dietLabel, ME.message, ME.identifier);
            end
        else
            suppFlag = 'Missing_MRM_File';
        end
        LocalRow{col} = suppFlag;

        % --- 1. WT COMMUNITY ---
        wCol = col + 1;
        if wtBuildOK
            try
                WT_Current = applyDiet(WT_Community, DietTables{d}, '[u]', dietLabel);
                if APPLY_SUPPLEMENT_IN_PAIR
                    WT_Current = apply_member_supplements(WT_Current, MS1, MS2);
                end
                [stWT, rxnsWT, totWT, m1pWT, m2pWT, m1aWT, m2aWT, m1minWT, m1maxWT, m2minWT, m2maxWT] = ...
                    evaluate_community(WT_Current, bioIdx1_WT, bioIdx2_WT);
                LocalRow(wCol : wCol + colsPerArm - 1) = ...
                    {stWT, rxnsWT, totWT, m1pWT, m2pWT, m1aWT, m2aWT, m1minWT, m1maxWT, m2minWT, m2maxWT, ...
                     m1maxWT - m1minWT, m2maxWT - m2minWT};
            catch ME
                fprintf('[ERROR] Pair %s (%s/WT) solve failed: %s (%s)\n', communityName, dietLabel, ME.message, ME.identifier);
                LocalRow{wCol} = ['ERROR: ' ME.message];
            end
        else
            LocalRow{wCol} = wtBuildErr;
        end

        % --- 2. MRM COMMUNITIES ---
        for c = 1:nCuts
            cutName = mrmCuts{c};
            mCol = col + 1 + c * colsPerArm;

            if isempty(MS1) || isempty(MS2)
                LocalRow{mCol} = 'MISSING_MRM_FILE';
                continue;
            end

            mrmField = ['minimalModel_' cutName];
            hasM1 = isfield(MS1, mrmField) && isstruct(MS1.(mrmField)) && ~isempty(MS1.(mrmField));
            hasM2 = isfield(MS2, mrmField) && isstruct(MS2.(mrmField)) && ~isempty(MS2.(mrmField));

            if ~hasM1 && ~hasM2
                LocalRow{mCol} = 'BOTH_MRM_FAILED';
                continue;
            elseif ~hasM1
                LocalRow{mCol} = 'M1_MRM_FAILED';
                continue;
            elseif ~hasM2
                LocalRow{mCol} = 'M2_MRM_FAILED';
                continue;
            end

            % Only arms that Minimal_Reactomes marked PASS / Supplemented_PASS
            % (SuboptimalMRM and other states did not keep the target growth)
            st1 = mrm_status(MS1, cutName);
            st2 = mrm_status(MS2, cutName);
            if ~is_pass_status(st1) || ~is_pass_status(st2)
                LocalRow{mCol} = sprintf('MRM_STATUS_%s|%s', st1, st2);
                continue;
            end

            try
                model1_MT = MS1.(mrmField);
                model2_MT = MS2.(mrmField);
                while iscell(model1_MT), model1_MT = model1_MT{1}; end
                while iscell(model2_MT), model2_MT = model2_MT{1}; end

                model1_MT.rxns = strtrim(model1_MT.rxns(:));
                model2_MT.rxns = strtrim(model2_MT.rxns(:));

                model1_MT = ensure_member_csense(model1_MT);
                model2_MT = ensure_member_csense(model2_MT);

                model1_MT = open_member_exchanges(model1_MT);
                model2_MT = open_member_exchanges(model2_MT);

                bio1_MT = find(model1_MT.c ~= 0, 1);
                bio2_MT = find(model2_MT.c ~= 0, 1);
                if isempty(bio1_MT) || isempty(bio2_MT)
                    error('Missing biomass objective reaction in MRM model.');
                end

                bioRxn1 = model1_MT.rxns{bio1_MT};
                bioRxn2 = model2_MT.rxns{bio2_MT};

                [model1_MT, model2_MT] = strip_noncore_fields(model1_MT, model2_MT);

                MT_Community = createMultipleSpeciesModel( ...
                    {model1_MT; model2_MT}, {bioRxn1; bioRxn2}, ...
                    'nameTagsModels', {'model1_'; 'model2_'}, 'mergeGenesFlag', false);

                MT_Community.rxns = strtrim(MT_Community.rxns(:));
                MT_Community = check_and_close_merged(MT_Community);
                MT_Community.c(:) = 0;

                bioIdx1_MT = find(strcmp(MT_Community.rxns, ['model1_' bioRxn1]), 1);
                bioIdx2_MT = find(strcmp(MT_Community.rxns, ['model2_' bioRxn2]), 1);
                if isempty(bioIdx1_MT), bioIdx1_MT = find(endsWith(MT_Community.rxns, ['model1_' bioRxn1]), 1); end
                if isempty(bioIdx2_MT), bioIdx2_MT = find(endsWith(MT_Community.rxns, ['model2_' bioRxn2]), 1); end

                if isempty(bioIdx1_MT) || isempty(bioIdx2_MT)
                    error('Biomass reactions not found after joining MRM community.');
                end

                MT_Community.c(bioIdx1_MT)  = 1;
                MT_Community.c(bioIdx2_MT)  = 1;
                MT_Community.lb(bioIdx1_MT) = 0.001;
                MT_Community.lb(bioIdx2_MT) = 0.001;

                MT_Current = applyDiet(MT_Community, DietTables{d}, '[u]', dietLabel);
                if APPLY_SUPPLEMENT_IN_PAIR
                    MT_Current = apply_member_supplements(MT_Current, MS1, MS2);
                end
                [stMT, rxnsMT, totMT, m1pMT, m2pMT, m1aMT, m2aMT, m1minMT, m1maxMT, m2minMT, m2maxMT] = ...
                    evaluate_community(MT_Current, bioIdx1_MT, bioIdx2_MT);

                LocalRow(mCol : mCol + colsPerArm - 1) = ...
                    {stMT, rxnsMT, totMT, m1pMT, m2pMT, m1aMT, m2aMT, m1minMT, m1maxMT, m2minMT, m2maxMT, ...
                     m1maxMT - m1minMT, m2maxMT - m2minMT};
            catch ME
                fprintf('[ERROR] Pair %s (%s/MRM_%s) failed: %s (%s)\n', communityName, dietLabel, cutName, ME.message, ME.identifier);
                LocalRow{mCol} = ['ERROR: ' ME.message];
            end
        end
    end

    WorkerResults{p} = LocalRow;
end

Results = vertcat(WorkerResults{:});
% [2026-12-11] Readable CSV: blank = not applicable / not computed (no NaN), numbers
% with 15 significant digits, 0 = a real zero. Every column is explained in
% Community_Results_ColumnGuide.csv. Plot1-7 read blanks as NaN, as before.
ResultTable = cell2table(cells_to_text(Results), 'VariableNames', headers);
writetable(ResultTable, output_csv);
write_community_column_guide(fullfile(base_dir, 'Community_Results_ColumnGuide.csv'), dietLabels, mrmCuts);

fprintf('\n-----------------------------------------------------\n');
fprintf('ANALYSIS COMPLETE\nTotal Time : %.2f minutes\n', toc(OverallTimer)/60);
fprintf('Data saved to: %s\n', output_csv);
fprintf('-----------------------------------------------------\n');


% --- LOCAL HELPER FUNCTIONS ---

function C = cells_to_text(C)
    % Every cell as text: NaN or empty -> '' (blank), numbers -> %.15g, text unchanged
    for k = 1:numel(C)
        x = C{k};
        if ischar(x)
            continue;
        elseif isstring(x)
            C{k} = char(x);
        elseif isempty(x) || ((isnumeric(x) || islogical(x)) && isnan(double(x)))
            C{k} = '';
        else
            C{k} = sprintf('%.15g', double(x));
        end
    end
end

function write_community_column_guide(outFile, dietLabels, mrmCuts)
    % What every column of Community_Results_Wide_52Models.csv means
    arms = strjoin([{'WT'}, strcat('MRM_', mrmCuts)], ', ');
    G = {
    '(all columns)', 'Conventions', 'Blank = not applicable or not computed. 0 is always a real value. Growth in 1/h.', ''
    'Community', 'Pair of AGORA2 models', '<model 1>_AND_<model 2> (M1 = first, M2 = second)', ''
    'Partner_Supp_<diet>', 'Which members needed the minimal-supplement rescue in Minimal_Reactomes for this diet', 'None; M1; M2; Both; Missing_MRM_File; LOAD_ERROR. Pairs grow on the plain diet (APPLY_SUPPLEMENT_IN_PAIR = false), so a rescued member usually cannot grow alone here', ''
    '<arm>_Status_<diet>', ['Outcome of the pair simulation for one arm (' arms ')'], 'OK = both members grow at the 0.001 floor; INFEASIBLE_AT_FLOOR_LOW_GROWTH = cannot hold both at 0.001 but both grow at >= 1e-6 (class Low-growth rescue); INFEASIBLE_AT_FLOOR_NO_COEXISTENCE = cannot coexist even at 1e-6 (class No coexistence); SOLVER_STAT_<n> = solver problem; MRM_STATUS_<s1>|<s2> = a member MRM is not PASS / Supplemented_PASS (pair not run); M1_MRM_FAILED / M2_MRM_FAILED / BOTH_MRM_FAILED / MISSING_MRM_FILE = no MRM (pair not run); ERROR: / WT_BUILD_ERROR: <message>', 'never blank'
    '<arm>_Rxns_<diet>', 'Reactions in the joined pair model', 'count', 'pair not run'
    '<arm>_Growth_<diet>', 'Total community growth (M1 + M2) at the optimum', '1/h; for LOW_GROWTH: the optimum with a 1e-6 floor', 'NO_COEXISTENCE, or pair not run'
    '<arm>_M1_Pair_<diet> / _M2_Pair_', 'Growth of each member in the pair at that optimum', '1/h', 'NO_COEXISTENCE, or pair not run'
    '<arm>_M1_Alone_<diet> / _M2_Alone_', 'Growth of each member alone in the same joined model (partner switched off, no floor)', '1/h; 0 = cannot grow alone on this diet', 'solver could not decide, or pair not run'
    '<arm>_M1_Min_<diet> / _M1_Max_ / _M2_Min_ / _M2_Max_', 'Range (FVA) of each member''s growth while the community keeps 99.99% of its optimum', '1/h', 'status not OK (LOW_GROWTH, NO_COEXISTENCE, not run)'
    '<arm>_M1_FVAWidth_<diet> / _M2_FVAWidth_', 'Max - Min of that range; large = the split between members is not unique (class may be Ambiguous)', '1/h', 'status not OK'
    '<diet>', 'Condition suffix', strjoin(dietLabels, ', '), ''
    };
    T = cell2table(G, 'VariableNames', {'Column', 'Meaning', 'Values_or_units', 'Blank_means'});
    writetable(T, outFile);
end

function st = mrm_status(MS, cutName)
    st = 'UNKNOWN';
    f = ['status_' cutName];
    if isfield(MS, f) && ischar(MS.(f))
        st = MS.(f);
    end
end

function tf = is_pass_status(st)
    tf = any(strcmp(st, {'PASS', 'Supplemented_PASS'}));
end

function m = ensure_member_csense(m)
    % AGORA member models often have no csense (all equalities). Create it
    % explicitly here; the merged model is then checked with assert_csense.
    if ~isfield(m, 'csense') || isempty(m.csense)
        m.csense = repmat('E', size(m.S, 1), 1);
    end
    assert_csense(m, 'member model');
end

function assert_csense(m, where)
    nc = 0;
    if isfield(m, 'csense'), nc = numel(m.csense); end
    if nc ~= size(m.S, 1)
        error('Pairwise:csense', 'csense missing or wrong length in %s (%d constraints, %d csense entries).', ...
            where, size(m.S, 1), nc);
    end
end

function comm = check_and_close_merged(comm)
    % After joining: csense sized correctly, all IEX reactions open at +/-1000,
    % then biomass can only leave a member (no feeding on the partner's biomass).
    assert_csense(comm, 'merged community');
    if ~isfield(comm, 'b') || numel(comm.b) ~= size(comm.S, 1)
        comm.b = zeros(size(comm.S, 1), 1);
    end
    iexIdx = find(~cellfun(@isempty, regexp(comm.rxns, '^model[12]_IEX_', 'once')));
    isBio  = contains(lower(comm.rxns(iexIdx)), 'biomass');
    nonBio = iexIdx(~isBio);
    bad = nonBio(comm.lb(nonBio) ~= -1000 | comm.ub(nonBio) ~= 1000);
    if ~isempty(bad)
        error('Pairwise:IEXBounds', '%d IEX reactions are not open at +/-1000 after joining (e.g. %s).', ...
            numel(bad), comm.rxns{bad(1)});
    end
    comm = close_biomass_transfer(comm);
end

function comm = close_biomass_transfer(comm)
    % Member -> lumen only for biomass IEX reactions; no biomass uptake from the lumen
    bioIEX = find(~cellfun(@isempty, regexp(comm.rxns, '^model[12]_IEX_', 'once')) & ...
        contains(lower(comm.rxns), 'biomass'));
    for r = bioIEX(:)'
        mets = find(comm.S(:, r));
        memberMet = mets(~cellfun(@isempty, regexp(comm.mets(mets), '^model[12]_', 'once')));
        if isempty(memberMet)
            comm.lb(r) = 0; comm.ub(r) = 0;   % cannot tell the direction: close it
        elseif comm.S(memberMet(1), r) < 0
            comm.lb(r) = 0;                   % positive flux = member -> lumen
        else
            comm.ub(r) = 0;                   % negative flux = member -> lumen
        end
    end
    bioEX = startsWith(comm.rxns, 'EX_') & contains(lower(comm.rxns), 'biomass');
    comm.lb(bioEX) = 0;   % no biomass enters the community; secretion stays open
end

function model = open_member_exchanges(model)
    % Open a member's exchanges before joining (the diet is applied later on the
    % community lumen). [FIX 2026-11-29] The biomass exchange only secretes.
    ex = startsWith(model.rxns, 'EX_');
    model.lb(ex) = -1000;
    model.ub(ex) = 1000;
    bioEx = ex & (contains(lower(model.rxns), 'biomass') | ...
        ~cellfun(@isempty, regexpi(model.rxns, '^EX_bio[0-9]+(\(|\[|_|$)')));
    model.lb(bioEx) = 0;
end

function commModel = apply_member_supplements(commModel, MS1, MS2)
    % Re-apply each supplemented member's minimal supplement on the community
    % lumen exchanges (EX_x(e) in the member -> EX_x[u] in the community).
    members = {MS1, MS2};
    for k = 1:2
        MS = members{k};
        if isempty(MS) || ~isfield(MS, 'wasSupplemented') || ~logical(MS.wasSupplemented)
            continue;
        end
        if ~isfield(MS, 'addedNutrients') || ~isfield(MS, 'addedNutrientLbs')
            continue;
        end
        rxns = MS.addedNutrients;
        if ischar(rxns), rxns = {rxns}; end
        lbs = double(MS.addedNutrientLbs(:));
        for r = 1:min(numel(rxns), numel(lbs))
            lumenName = regexprep(rxns{r}, '(\(e\)|\[e\])$', '[u]');
            idx = find(strcmp(commModel.rxns, lumenName), 1);
            if ~isempty(idx)
                commModel.lb(idx) = min(commModel.lb(idx), lbs(r));
            end
        end
    end
end

function [m1, m2] = strip_noncore_fields(m1, m2)
    % [FIX 2026-12-03] coupling constraints are OFF by design, so the coupling fields
    % (C, d, dsense, ctrs, ...) are removed from both members before joining.
    % Some models carry them, and mergeTwoModels/createMultipleSpeciesModel then
    % returned a community with C but no d ("Reference to non-existent field 'd'").
    % Coupling, if wanted later, is added after joining (coupleRxnList2Rxn).
    coreFields = {'rxns','mets','S','lb','ub','c','b','csense','description'};
    allF = union(fieldnames(m1), fieldnames(m2));
    for k = 1:numel(allF)
        if ~ismember(allF{k}, coreFields)
            if isfield(m1, allF{k}), m1 = rmfield(m1, allF{k}); end
            if isfield(m2, allF{k}), m2 = rmfield(m2, allF{k}); end
        end
    end
end

function [status, nRxns, totalG, m1Pair, m2Pair, m1Alone, m2Alone, m1Min, m1Max, m2Min, m2Max] = ...
    evaluate_community(commModel, bioIdx1, bioIdx2)

    nRxns  = numel(commModel.rxns);
    totalG = NaN; m1Pair = NaN; m2Pair = NaN;
    m1Min  = NaN; m1Max  = NaN; m2Min  = NaN; m2Max = NaN;

    % 1. Growth alone in the same joined model (partner zeroed, 0.001 floor removed)
    [m1Alone, m2Alone] = compute_growth_alone(commModel, bioIdx1, bioIdx2);

    % 2. Community FBA (max combined biomass, floor = 0.001)
    sol = optimizeCbModel(commModel, 'max', 'one');

    if ~isempty(sol) && sol.stat == 1 && sol.f >= 0.002 - 1e-6
        status = 'OK';
        totalG = sol.f;
        m1Pair = sol.x(bioIdx1);
        m2Pair = sol.x(bioIdx2);

        % 3. FVA on both biomass reactions with total >= 99.99% of optimum
        [m1Min, m1Max, m2Min, m2Max] = community_fva(commModel, bioIdx1, bioIdx2, sol.f);
    elseif ~isempty(sol) && sol.stat == 0
        % Diagnostic check: distinguish low-growth coexistence (>=1e-6) from true non-coexistence
        diagModel = commModel;
        diagModel.lb(bioIdx1) = 1e-6;
        diagModel.lb(bioIdx2) = 1e-6;
        solDiag = optimizeCbModel(diagModel, 'max');
        if ~isempty(solDiag) && solDiag.stat == 1 && solDiag.f >= 2e-6 - 1e-9
            status = 'INFEASIBLE_AT_FLOOR_LOW_GROWTH';
            % [2026-12-03] keep the growths of this low-growth optimum (floor 1e-6),
            % so the pair can be classed as Low-growth rescue instead of No coexistence
            totalG = solDiag.f;
            m1Pair = solDiag.x(bioIdx1);
            m2Pair = solDiag.x(bioIdx2);
        else
            status = 'INFEASIBLE_AT_FLOOR_NO_COEXISTENCE';
        end
    else
        statCode = NaN;
        if ~isempty(sol) && isfield(sol, 'stat'), statCode = sol.stat; end
        status = sprintf('SOLVER_STAT_%g', statCode);
    end
end

function [M1_Alone, M2_Alone] = compute_growth_alone(commModel, bioIdx1, bioIdx2)
    M1_Alone = NaN;
    M2_Alone = NaN;

    m1Rxns = startsWith(commModel.rxns, 'model1_');
    m2Rxns = startsWith(commModel.rxns, 'model2_');

    % Organism 1 alone: zero all Organism 2 reactions, remove 0.001 floor, maximize bioIdx1
    m1Model = commModel;
    m1Model.lb(m2Rxns)  = 0;
    m1Model.ub(m2Rxns)  = 0;
    m1Model.lb(bioIdx1) = 0;
    m1Model.lb(bioIdx2) = 0;
    m1Model.c(:)        = 0;
    m1Model.c(bioIdx1)  = 1;
    sol1 = optimizeCbModel(m1Model, 'max');
    if ~isempty(sol1) && sol1.stat == 1
        M1_Alone = max(0, sol1.f);
    elseif ~isempty(sol1) && sol1.stat == 0
        M1_Alone = 0;
    end

    % Organism 2 alone: zero all Organism 1 reactions, remove 0.001 floor, maximize bioIdx2
    m2Model = commModel;
    m2Model.lb(m1Rxns)  = 0;
    m2Model.ub(m1Rxns)  = 0;
    m2Model.lb(bioIdx1) = 0;
    m2Model.lb(bioIdx2) = 0;
    m2Model.c(:)        = 0;
    m2Model.c(bioIdx2)  = 1;
    sol2 = optimizeCbModel(m2Model, 'max');
    if ~isempty(sol2) && sol2.stat == 1
        M2_Alone = max(0, sol2.f);
    elseif ~isempty(sol2) && sol2.stat == 0
        M2_Alone = 0;
    end
end

function [M1_Min, M1_Max, M2_Min, M2_Max] = community_fva(model, bioIdx1, bioIdx2, totalGrowth)
    M1_Min = NaN; M1_Max = NaN;
    M2_Min = NaN; M2_Max = NaN;

    [nMets, nRxns] = size(model.S);
    newRow = sparse(1, nRxns);
    newRow(bioIdx1) = 1;
    newRow(bioIdx2) = 1;

    assert_csense(model, 'community_fva');
    model.S    = [model.S; newRow];
    model.b    = [model.b(:); 0.9999 * totalGrowth];
    model.mets = [model.mets(:); {'CommunityBiomassFloor9999'}];
    model.csense = [model.csense(:); 'G'];
    assert_csense(model, 'community_fva (after adding the floor row)');

    model.c(:) = 0;
    model.c(bioIdx1) = 1;
    solMin = optimizeCbModel(model, 'min');
    if ~isempty(solMin) && solMin.stat == 1, M1_Min = max(0, solMin.f); end
    solMax = optimizeCbModel(model, 'max');
    if ~isempty(solMax) && solMax.stat == 1, M1_Max = max(0, solMax.f); end

    model.c(:) = 0;
    model.c(bioIdx2) = 1;
    solMin = optimizeCbModel(model, 'min');
    if ~isempty(solMin) && solMin.stat == 1, M2_Min = max(0, solMin.f); end
    solMax = optimizeCbModel(model, 'max');
    if ~isempty(solMax) && solMax.stat == 1, M2_Max = max(0, solMax.f); end
end