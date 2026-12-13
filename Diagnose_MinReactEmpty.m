% DIAGNOSE_MINREACTEMPTY  Diagnoses models for which MinReact returns no minimal
% reactome although the wild type grows (status MINREACT_EMPTY): Blautia wexlerae,
% Coprococcus catus and Lactobacillus mucosae on High_Fiber.
% Repeats the steps of minReact for each model and reports the step at which growth
% is lost. The script changes to runDir (the model folder, set below); run it after
% initCobraToolbox, changeCobraSolver('gurobi') and addpath of the MinReact folder.
% Runtime: approximately 10-30 min.

runDir = 'C:\Users\Avinash Chauhan\agora_2_models';
cd(runDir);
models = {'Coprococcus_catus_GD_7', 'Lactobacillus_mucosae_LM1', 'Blautia_wexlerae_DSM_19850'};

T = readtable(fullfile(runDir, 'Diets', 'high_fiber_vmh.txt'), 'FileType', 'text', ...
    'Delimiter', '\t', 'ReadVariableNames', false);
rx = strtrim(cellstr(T{:,1}));
rx = strrep(rx, '[u]', '(e)'); rx = strrep(rx, 'EX_H2(e)', 'EX_h2(e)'); rx = strrep(rx, 'EX_glc(e)', 'EX_glc_D(e)');
dietHF.rxns = rx; dietHF.lbs = double(T{:,2});

REL_TOL = 1e-4; ABS_TOL = 1e-7; tol = 1e-8;
fid = fopen(fullfile(runDir, 'Diagnose_MinReactEmpty_log.txt'), 'w');
say = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];

for mi = 1:numel(models)
    S = load(fullfile(runDir, [models{mi} '.mat']));
    fn = fieldnames(S); model = [];
    for k = 1:numel(fn)
        if isstruct(S.(fn{k})) && isfield(S.(fn{k}), 'rxns'), model = S.(fn{k}); break; end
    end
    model.rxns = strtrim(model.rxns(:)); model.mets = strtrim(model.mets(:));
    model = applyDiet(model, dietHF, '(e)', 'High_Fiber');
    atp = intersect({'ATPM', 'DM_atp_c_', 'rxn00062', 'NGAM', 'ATPM_c', 'maintenance'}, model.rxns, 'stable');
    keepIdx = find(ismember(model.rxns, atp(1:min(1, end))));

    say('\n===== %s / High_Fiber =====\n', models{mi});
    wt = optimizeCbModel(model, 'max', 'one');
    say('1. WT growth (LP): %.6g (stat %d)\n', wt.f, wt.stat);
    bio = find(model.c ~= 0);
    target = wt.f; accept = max(target * (1 - REL_TOL) - ABS_TOL, 1e-6);

    m0 = model; m0.lb(bio) = target * (1 - 1e-6);
    if ~isfield(m0, 'rules'), m0 = generateRules(m0); end

    for loopMethod = {'LLC-NS', 1}
        lm = loopMethod{1}; lmName = 'plain FVA'; if ischar(lm), lmName = lm; end
        try
            RC = pFBALocal(m0, 'geneoption', 0, 'tol', tol, 'loopMethod', lm);
        catch ME
            say('2. [%s] pFBALocal error: %s\n', lmName, ME.message); continue;
        end
        say('2. [%s] classes: blocked %d, zero-flux %d, MLE %d, ELE %d, pFBA-opt %d, essential %d, fallback %d\n', ...
            lmName, numel(RC.Blocked_Rxns), numel(RC.ZeroFlux_Rxns), numel(RC.MLE_Rxns), ...
            numel(RC.ELE_Rxns), numel(RC.pFBAOpt_Rxns), numel(RC.Essential_Rxns), RC.LooplessFallback);

        % Close blocked / zero-flux / MLE (as minReact does) and test growth after each class
        mc = m0; mc.lb(bio) = 0;
        names = {'Blocked_Rxns', 'ZeroFlux_Rxns', 'MLE_Rxns'};
        for c = 1:3
            idx = setdiff(find(ismember(mc.rxns, RC.(names{c}))), keepIdx);
            mc.lb(idx) = 0; mc.ub(idx) = 0;
            s = optimizeCbModel(mc, 'max');
            g = NaN; if s.stat == 1, g = s.f; end
            say('3. [%s] after closing %-13s growth %.6g  (need >= %.6g)%s\n', lmName, names{c}, g, accept, ...
                local_flag(g < accept));
            if g < accept
                % Identify the reactions of this class that growth requires (reopened one at a time)
                need = {};
                for r = idx(:)'
                    t = mc; t.lb(r) = m0.lb(r); t.ub(r) = m0.ub(r);
                    st = optimizeCbModel(t, 'max');
                    if st.stat == 1 && st.f >= accept, need{end+1} = mc.rxns{r}; end %#ok<SAGROW>
                end
                say('   reopening any one of these restores growth: %s\n', strjoin(need, ', '));
                break;
            end
        end

        % Zero-norm step on the closed network (candidate 0 in minReact)
        mz = mc; mz.lb(bio) = target * (1 - 1e-6);
        z = optimizeCbModel(mz, 'max', 'zero');
        if isempty(z.x)
            say('4. [%s] zero-norm solve: stat %d, no solution\n', lmName, z.stat);
        else
            Jnz = abs(z.x) > tol; Jnz(keepIdx) = true;
            mr = mz; mr.lb(~Jnz) = 0; mr.ub(~Jnz) = 0; mr.lb(bio) = 0;
            s2 = optimizeCbModel(mr, 'max', 'one');
            g2 = NaN; if s2.stat == 1, g2 = s2.f; end
            say('4. [%s] zero-norm stat %d, %d active rxns, reduced-network growth %.6g%s\n', ...
                lmName, z.stat, sum(Jnz), g2, local_flag(g2 < accept));
        end
    end
end
fclose(fid);
fprintf('\nSaved to %s\n', fullfile(runDir, 'Diagnose_MinReactEmpty_log.txt'));

function s = local_flag(bad)
    if bad, s = '  <-- growth lost here'; else, s = ''; end
end
