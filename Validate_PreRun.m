% VALIDATE_PRERUN  Checks to run BEFORE the full Minimal_Reactomes / Pairwise rerun.
% Compatible with MATLAB R2019b. Fails loudly (error at the end) if any check fails.
%
% Checks
%   1. Diet mapping rate per model per diet (and no lower-case name collisions)
%   2. All applied exchange lower bounds <= 0 (no forced secretion), O2 closed
%   3. csense present and correctly sized after joining
%   4. All IEX bounds open at +/-1000 after joining (biomass IEX excluded)
%   5. Biomass transfer between organisms blocked (LP: no member can import biomass)
%   6. Merge preservation: organism 1 alone in the joint model == its monoculture
%      growth (relative tolerance 1e-6), and the same for organism 2
%   7. Status accounting in the output CSVs, if they already exist
%   8. COBRApy rescue (2026-12-11): Python, cobra and gurobipy found, gurobipy
%      matches Gurobi 13 and the full licence is used (self-test), then every
%      model/diet that cannot grow on the plain diet is rescued with
%      findMinimalSupplement and grows with the supplement
%
% Uses the same model list, diets and applyDiet as the pipeline.

N_PAIRS_TO_TEST = Inf;    % set e.g. 100 for a quick check; Inf = all 1,326 pairs
MIN_MAP_RATE    = 0.05;   % warn if fewer than 5% of diet entries map to a model
REL_TOL         = 1e-6;   % merge preservation tolerance
RUN_RESCUE_TEST = true;   % check 8: run the COBRApy rescue on every non-growing model/diet
% Same COBRApy settings as Minimal_Reactomes.m
rescueOpts = struct('python', '', 'solver', 'gurobi', 'timeLimit', 300, 'tol', 1e-9, ...
    'gurobiMajor', 13, 'verbose', true);

base_dir = pwd;
diet_dir = fullfile(base_dir, 'Diets');
changeCobraSolver('gurobi', 'LP', 0);
rng(0);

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
nModels = numel(model_names);

% Only these two diet files (VMH tables) are used; any other file in Diets\ is ignored.
dietFileNames = {'high_fiber_vmh', 'Western_VMH', ''};
dietLabels    = {'High_Fiber',     'Western',     'Unconstrained'};
nDiets = numel(dietLabels);
DietTables = cell(nDiets, 1);
for d = 1:nDiets
    if ~isempty(dietFileNames{d})
        Tdiet = readtable(fullfile(diet_dir, [dietFileNames{d} '.txt']), 'FileType', 'text', ...
            'Delimiter', '\t', 'ReadVariableNames', false);
        rxns = strtrim(cellstr(Tdiet{:,1}));
        rxns = strrep(rxns, '[u]', '(e)');
        rxns = strrep(rxns, 'EX_H2(e)', 'EX_h2(e)');
        rxns = strrep(rxns, 'EX_glc(e)', 'EX_glc_D(e)');
        DietTables{d}.rxns = rxns;
        DietTables{d}.lbs  = double(Tdiet{:,2});
    end
end

failures = {};

% Check 8, part 1: COBRApy set-up self-test first, so a missing Python / licence
% shows up at once (the rescue itself is tested in check 8 below)
fprintf('\n== Check 8 (set-up): COBRApy ==\n');
[~, ~, cpErr, cpInfo] = findMinimalSupplement('selftest', [], rescueOpts);
if ~isempty(cpErr)
    failures{end+1} = ['COBRApy set-up: ' cpErr];
    warning('Validate:COBRApy', 'COBRApy set-up failed: %s', cpErr);
else
    fprintf('Python %s (%s), cobra %s, solver %s', cpInfo.python, cpInfo.executable, cpInfo.cobra, cpInfo.solver);
    if isfield(cpInfo, 'gurobipy'), fprintf(', gurobipy %s', cpInfo.gurobipy); end
    fprintf('\n');
end

%% Load models, checks 1-2, monoculture growth
fprintf('\n== Checks 1-2: diet mapping, lower bounds, oxygen ==\n');
models = cell(nModels, 1);
monoGrowth = nan(nModels, nDiets);
mapRows = {};
for m = 1:nModels
    models{m} = load_cobra_model(fullfile(base_dir, model_names{m}));
    [~, mName] = fileparts(model_names{m});
    for d = 1:nDiets
        try
            [md, info] = applyDiet(models{m}, DietTables{d}, '(e)', dietLabels{d});
        catch ME
            failures{end+1} = sprintf('%s/%s applyDiet: %s', mName, dietLabels{d}, ME.message); %#ok<SAGROW>
            continue;
        end
        ex = startsWith(md.rxns, 'EX_');
        if any(md.lb(ex) > 0)
            failures{end+1} = sprintf('%s/%s: %d exchanges with lb > 0', mName, dietLabels{d}, sum(md.lb(ex) > 0)); %#ok<SAGROW>
        end
        if ~info.o2Closed
            failures{end+1} = sprintf('%s/%s: O2 exchange open', mName, dietLabels{d}); %#ok<SAGROW>
        end
        if ~isempty(DietTables{d})
            mapRows(end+1, :) = {mName, dietLabels{d}, info.nDiet, info.nMapped, info.mapRate, info.nPositiveLbs}; %#ok<SAGROW>
            if info.nMapped == 0
                failures{end+1} = sprintf('%s/%s: no diet entry mapped', mName, dietLabels{d}); %#ok<SAGROW>
            elseif info.mapRate < MIN_MAP_RATE
                warning('%s/%s: only %.1f%% of diet entries mapped', mName, dietLabels{d}, 100 * info.mapRate);
            end
        end
        sol = optimizeCbModel(md, 'max');
        if sol.stat == 1, monoGrowth(m, d) = sol.f; else, monoGrowth(m, d) = 0; end
    end
end
MapTable = cell2table(mapRows, 'VariableNames', {'Model', 'Diet', 'DietEntries', 'Mapped', 'MapRate', 'PositiveValues'});
writetable(MapTable, fullfile(base_dir, 'Validate_DietMapping.csv'));
fprintf('Diet mapping written to Validate_DietMapping.csv (median rate %.1f%%)\n', 100 * median(MapTable.MapRate));

%% Checks 3-6 on pairs
fprintf('\n== Checks 3-6: merged communities ==\n');
Pairs = nchoosek(1:nModels, 2);
% Models that carry coupling-constraint fields (C/d/dsense/ctrs); these broke joining before
hasCpl = find(cellfun(@(m) any(isfield(m, {'C', 'd', 'dsense', 'ctrs'})), models));
fprintf('Models with coupling fields (removed before joining): %d', numel(hasCpl));
if ~isempty(hasCpl), fprintf(' -> %s', strjoin(strrep(model_names(hasCpl), '.mat', ''), ', ')); end
fprintf('\n');
if isfinite(N_PAIRS_TO_TEST) && N_PAIRS_TO_TEST < size(Pairs, 1)
    pick = randperm(size(Pairs, 1), N_PAIRS_TO_TEST);
    if numel(hasCpl) >= 2   % always test one pair where both members carry coupling fields
        cplPair = find(ismember(Pairs(:, 1), hasCpl) & ismember(Pairs(:, 2), hasCpl), 1);
        if ~ismember(cplPair, pick), pick(end) = cplPair; end
    end
    Pairs = Pairs(pick, :);
end
nP = size(Pairs, 1);
pairFail = cell(nP, 1);
if isempty(gcp('nocreate')), parpool('local'); end
parfor p = 1:nP
    changeCobraSolver('gurobi', 'LP', 0);
    msgs = {};
    i1 = Pairs(p, 1); i2 = Pairs(p, 2);
    tag = sprintf('%s_AND_%s', strrep(model_names{i1}, '.mat', ''), strrep(model_names{i2}, '.mat', ''));
    try
        [comm, b1, b2] = join_pair(models{i1}, models{i2});
        % 3. csense
        if ~isfield(comm, 'csense') || numel(comm.csense) ~= size(comm.S, 1)
            msgs{end+1} = 'csense missing or wrong size';
        end
        % 4. IEX bounds
        iex = find(~cellfun(@isempty, regexp(comm.rxns, '^model[12]_IEX_', 'once')));
        nb  = iex(~contains(lower(comm.rxns(iex)), 'biomass'));
        if any(comm.lb(nb) ~= -1000 | comm.ub(nb) ~= 1000)
            msgs{end+1} = sprintf('%d IEX reactions not at +/-1000', sum(comm.lb(nb) ~= -1000 | comm.ub(nb) ~= 1000));
        end
        comm = close_biomass_transfer(comm);
        % 5. biomass transfer: maximise import of biomass into each member
        bioIEX = iex(contains(lower(comm.rxns(iex)), 'biomass'));
        for r = bioIEX(:)'
            mets = find(comm.S(:, r));
            mm = mets(~cellfun(@isempty, regexp(comm.mets(mets), '^model[12]_', 'once')));
            if isempty(mm), continue; end
            importSign = sign(comm.S(mm(1), r));      % flux sign that ADDS biomass to the member
            t = comm; t.c(:) = 0; t.c(r) = importSign;
            s = optimizeCbModel(t, 'max');
            if s.stat == 1 && s.f > 1e-9
                msgs{end+1} = sprintf('member can import biomass via %s (%.3g)', comm.rxns{r}, s.f);
            end
        end
        % 6. merge preservation for each diet and each organism
        m1R = startsWith(comm.rxns, 'model1_'); m2R = startsWith(comm.rxns, 'model2_');
        for d = 1:nDiets
            cdm = applyDiet(comm, DietTables{d}, '[u]', dietLabels{d});
            cdm.lb([b1 b2]) = 0;
            for org = 1:2
                t = cdm;
                if org == 1
                    t.lb(m2R) = 0; t.ub(m2R) = 0; t.c(:) = 0; t.c(b1) = 1; ref = monoGrowth(i1, d);
                else
                    t.lb(m1R) = 0; t.ub(m1R) = 0; t.c(:) = 0; t.c(b2) = 1; ref = monoGrowth(i2, d);
                end
                s = optimizeCbModel(t, 'max');
                g = 0; if s.stat == 1, g = s.f; end
                if isnan(ref)   % [2026-12-03] a NaN comparison is always false, so it never failed
                    msgs{end+1} = sprintf('%s org%d: monoculture growth is NaN', dietLabels{d}, org);
                elseif abs(g - ref) > REL_TOL * max(abs(ref), 1e-6)
                    msgs{end+1} = sprintf('%s org%d: joint %.6g vs mono %.6g', dietLabels{d}, org, g, ref);
                end
            end
        end
    catch ME
        msgs{end+1} = ['ERROR ' ME.identifier ': ' ME.message];
    end
    if ~isempty(msgs)
        pairFail{p} = [tag ': ' strjoin(msgs, '; ')];
    end
end
pf = pairFail(~cellfun(@isempty, pairFail));
failures = [failures, pf(:)'];
fprintf('%d of %d pairs failed checks 3-6\n', numel(pf), nP);

%% Check 8: COBRApy rescue (the set-up self-test ran at the start)
fprintf('\n== Check 8: COBRApy rescue ==\n');
if isempty(cpErr)
    if RUN_RESCUE_TEST
        rescueRows = {};
        for m = 1:nModels
            [~, mName] = fileparts(model_names{m});
            for d = 1:nDiets
                if isempty(DietTables{d}) || ~(monoGrowth(m, d) < 1e-6), continue; end
                md = applyDiet(models{m}, DietTables{d}, '(e)', dietLabels{d});
                [aR, aL, rErr, rInfo] = findMinimalSupplement(md, 0.01, rescueOpts);
                g = NaN;
                if isempty(rErr)
                    for k = 1:numel(aR)
                        md.lb(strcmp(md.rxns, aR{k})) = aL(k);
                    end
                    s = optimizeCbModel(md, 'max');
                    g = 0; if s.stat == 1, g = s.f; end
                    if g < 1e-6
                        rErr = 'model does not grow with the supplement';
                    end
                end
                if ~isempty(rErr)
                    failures{end+1} = sprintf('%s/%s rescue: %s', mName, dietLabels{d}, rErr); %#ok<SAGROW>
                end
                pairs = strcat(aR(:), ':', arrayfun(@(x) sprintf('%.4g', x), aL(:), 'UniformOutput', false));
                rescueRows(end+1, :) = {mName, dietLabels{d}, strjoin(pairs', ';'), g, ...
                    local_iif(isempty(rErr), 'OK', rErr)}; %#ok<SAGROW>
            end
        end
        if ~isempty(rescueRows)
            RT = cell2table(rescueRows, 'VariableNames', {'Model', 'Diet', 'AddedNutrients', 'SupplementedGrowth', 'Status'});
            writetable(RT, fullfile(base_dir, 'Validate_Rescue.csv'));
            fprintf('%d rescue case(s) written to Validate_Rescue.csv\n', size(RT, 1));
        else
            fprintf('No model/diet needs a rescue.\n');
        end
    end
end

%% Check 7: status accounting in existing outputs
fprintf('\n== Check 7: status accounting ==\n');
sumFile  = fullfile(base_dir, 'minReactModels', 'minReactModels_Summary.csv');
commFile = fullfile(base_dir, 'Community_Results_Wide_52Models.csv');
if isfile(sumFile)
    S = readtable(sumFile, 'PreserveVariableNames', true);
    stNeed = {'Status_cut1', 'Status_ext', 'Status_cut05'};
    if ~any(ismember(stNeed, S.Properties.VariableNames))
        fprintf(['Summary CSV is from an older pipeline version (no Status_ columns); skipped.\n' ...
                 '  Minimal_Reactomes will overwrite it: %s\n'], sumFile);
        stNeed = {};
    end
    for c = stNeed
        if ~ismember(c{1}, S.Properties.VariableNames)
            failures{end+1} = sprintf('Summary CSV: column %s missing', c{1}); %#ok<SAGROW>
            continue
        end
        v = S.(c{1});
        if ~iscell(v) || any(cellfun(@isempty, v))
            failures{end+1} = sprintf('Summary CSV: empty or missing values in %s', c{1}); %#ok<SAGROW>
        end
    end
else
    fprintf('Summary CSV not found yet (run after Minimal_Reactomes to check statuses).\n');
end
if isfile(commFile)
    C = readtable(commFile, 'PreserveVariableNames', true);
    stCols = C.Properties.VariableNames(contains(C.Properties.VariableNames, '_Status_'));
    for c = stCols
        v = C.(c{1});
        if ~iscell(v) || any(cellfun(@isempty, v))
            failures{end+1} = sprintf('Community CSV: empty status in %s', c{1}); %#ok<SAGROW>
        end
    end
end

%% Report
if ~isempty(failures)
    fid = fopen(fullfile(base_dir, 'Validate_PreRun_failures.txt'), 'w');
    fprintf(fid, '%s\n', failures{:});
    fclose(fid);
    fprintf('\n%d check(s) failed. First ones:\n', numel(failures));
    fprintf('  %s\n', failures{1:min(20, end)});
    error('Validate_PreRun:Failed', '%d validation check(s) failed. See Validate_PreRun_failures.txt.', numel(failures));
end
fprintf('\nAll pre-run checks passed.\n');

%% Local functions
function out = local_iif(cond, a, b)
    if cond, out = a; else, out = b; end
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

function [comm, b1, b2] = join_pair(m1, m2)
    % Same joining steps as Pairwise_Community_fixed.m
    ms = {m1, m2}; bio = cell(2, 1);
    for k = 1:2
        m = ms{k};
        if ~isfield(m, 'csense') || isempty(m.csense), m.csense = repmat('E', size(m.S, 1), 1); end
        ex = startsWith(m.rxns, 'EX_');
        m.lb(ex) = -1000; m.ub(ex) = 1000;
        bioEx = ex & (contains(lower(m.rxns), 'biomass') | ~cellfun(@isempty, regexpi(m.rxns, '^EX_bio[0-9]+(\(|\[|_|$)')));
        m.lb(bioEx) = 0;
        bio{k} = m.rxns{find(m.c ~= 0, 1)};
        keep = {'rxns','mets','S','lb','ub','c','b','csense','description'};  % coupling fields dropped, as in Pairwise
        f = fieldnames(m);
        m = rmfield(m, f(~ismember(f, keep)));
        ms{k} = m;
    end
    comm = createMultipleSpeciesModel({ms{1}; ms{2}}, {bio{1}; bio{2}}, ...
        'nameTagsModels', {'model1_'; 'model2_'}, 'mergeGenesFlag', false);
    comm.rxns = strtrim(comm.rxns(:));
    comm.c(:) = 0;
    b1 = find(strcmp(comm.rxns, ['model1_' bio{1}]), 1);
    b2 = find(strcmp(comm.rxns, ['model2_' bio{2}]), 1);
    if isempty(b1) || isempty(b2), error('Biomass reactions not found after joining.'); end
end

function comm = close_biomass_transfer(comm)
    % Same rule as Pairwise_Community_fixed.m
    bioIEX = find(~cellfun(@isempty, regexp(comm.rxns, '^model[12]_IEX_', 'once')) & ...
        contains(lower(comm.rxns), 'biomass'));
    for r = bioIEX(:)'
        mets = find(comm.S(:, r));
        mm = mets(~cellfun(@isempty, regexp(comm.mets(mets), '^model[12]_', 'once')));
        if isempty(mm)
            comm.lb(r) = 0; comm.ub(r) = 0;
        elseif comm.S(mm(1), r) < 0
            comm.lb(r) = 0;
        else
            comm.ub(r) = 0;
        end
    end
    bioEX = startsWith(comm.rxns, 'EX_') & contains(lower(comm.rxns), 'biomass');
    comm.lb(bioEX) = 0;
end
