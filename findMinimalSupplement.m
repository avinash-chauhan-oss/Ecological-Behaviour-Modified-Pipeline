function [addedRxns, addedLbs, errMsg, info] = findMinimalSupplement(model, minGrowth, opts)
% FINDMINIMALSUPPLEMENT  Wild-type rescue with COBRApy's minimal_medium.
% Compatible with MATLAB R2019b. (2026-12-11: replaces the MATLAB/Gurobi MILP
% find_minimal_supplement that was a local function in Minimal_Reactomes.m.)
%
% MATLAB R2019b can only load Python 2.7/3.6/3.7 in-process (pyenv), and
% COBRApy 0.32 / gurobipy 13 need Python >= 3.10, so this function runs
% cobrapy_minimal_supplement.py (same folder) as a separate Python process:
%   model (diet already applied) -> temp .mat -> Python/COBRApy -> temp .json
%
% Rescue rules (unchanged):
%   - target growth min(minGrowth, 95% of the maximum with all candidates open)
%   - candidates: every EX_ reaction except oxygen and the biomass exchange
%     (oxygen stays closed; biomass is never a nutrient, its secretion stays open)
%   - diet uptake is free; only uptake BEYOND the diet counts (fewest nutrients)
%   - drug compounds (metabolites of an AGORA2 'Drug metabolism' reaction) are
%     offered only if no supplement without them exists
%
% INPUTS
%   model     - COBRA model with the plain diet applied
%   minGrowth - target growth, 1/h (pipeline: 0.01)
%   opts      - optional struct:
%                 .python    Python executable ('' = auto, see below)
%                 .solver    'gurobi' (default) | 'glpk'
%                 .timeLimit seconds per MILP (default 300)
%                 .tol       solver tolerance (default 1e-9)
%                 .verbose   print the Python output (default true)
%                 .helper    full path of cobrapy_minimal_supplement.py ('' = same
%                            folder as this file; Minimal_Reactomes.m passes it so
%                            parallel workers use the same file)
% OUTPUTS
%   addedRxns - exchange reactions whose uptake must be increased (cell)
%   addedLbs  - their new lower bounds (negative = uptake)
%   errMsg    - '' on success, otherwise the reason
%   info      - struct decoded from the Python result (targetGrowth, maxGrowth,
%               checkGrowth, usedDrugs, cobraVersion, ...)
%
% SETUP CHECK (used by Validate_PreRun.m)
%   [~, ~, errMsg, info] = findMinimalSupplement('selftest', [], opts)
%   prints the Python / COBRApy / gurobipy versions and solves a MILP that is
%   too large for the size-limited pip Gurobi licence (so the full licence is
%   used). opts.gurobiMajor (default 13) must match the Gurobi used by MATLAB.
%
% Python executable, first one found:
%   opts.python, environment variable COBRAPY_PYTHON,
%   %USERPROFILE%\miniconda3\envs\cobrapy\python.exe, %USERPROFILE%\anaconda3\envs\cobrapy\python.exe,
%   'python' on the system PATH.

if nargin < 3 || isempty(opts), opts = struct(); end
opts = set_default(opts, 'python', '');
opts = set_default(opts, 'solver', 'gurobi');
opts = set_default(opts, 'timeLimit', 300);
opts = set_default(opts, 'tol', 1e-9);
opts = set_default(opts, 'verbose', true);
opts = set_default(opts, 'gurobiMajor', 13);
opts = set_default(opts, 'helper', '');

addedRxns = {};
addedLbs  = [];
errMsg    = '';
info      = struct();

if ischar(model) && strcmpi(model, 'selftest')
    try
        args = {'--selftest', opts.solver};
        if strcmpi(opts.solver, 'gurobi'), args{end+1} = sprintf('%d', opts.gurobiMajor); end
        [status, out] = run_python(opts.python, opts.helper, args);
        if opts.verbose, fprintf('%s\n', strtrim(out)); end
        js = regexp(out, '\{[^\n]*"selftest"[^\n]*\}', 'match', 'once');
        if status ~= 0 || isempty(js)
            errMsg = sprintf('COBRAPY_SELFTEST_FAILED (exit %d): %s', status, last_line(out));
        else
            info = jsondecode(js);
        end
    catch ME
        errMsg = ['COBRAPY_SELFTEST_FAILED: ' ME.message];
    end
    return;
end

inFile  = [tempname '_rescue_in.mat'];
outFile = [tempname '_rescue_out.json'];
cleanup = onCleanup(@() delete_if_exists({inFile, outFile})); %#ok<NASGU>

try
    rx      = model.rxns(:);
    exMask  = startsWith(rx, 'EX_');
    o2Mask  = ~cellfun(@isempty, regexpi(rx, '^EX_o2(\(|\[|_|$)'));
    bioMask = contains(lower(rx), 'biomass') | ~cellfun(@isempty, regexpi(rx, '^EX_bio[0-9]+(\(|\[|_|$)'));
    cand    = exMask & ~o2Mask & ~bioMask;

    lb = model.lb(:);
    ub = model.ub(:);
    lb(bioMask & exMask) = 0;      % biomass: never a nutrient ...
    ub(bioMask & exMask) = 1000;   % ... but secretion stays open

    drug = false(numel(rx), 1);
    cIdx = find(cand);
    drug(cIdx) = is_drug_exchange(model, cIdx);

    % Data for Python (save -v7 so scipy.io.loadmat can read it)
    S = sparse(double(model.S)); %#ok<NASGU>
    c = double(model.c(:)); %#ok<NASGU>
    rxns = rx; %#ok<NASGU>
    mets = model.mets(:); %#ok<NASGU>
    isEx = exMask; %#ok<NASGU>
    solver = opts.solver; timeLimit = opts.timeLimit; tol = opts.tol; %#ok<NASGU>
    save(inFile, 'S', 'lb', 'ub', 'c', 'rxns', 'mets', 'isEx', 'cand', 'drug', ...
        'minGrowth', 'solver', 'timeLimit', 'tol', '-v7');

    [status, out] = run_python(opts.python, opts.helper, {inFile, outFile});
    if opts.verbose && ~isempty(strtrim(out))
        fprintf('%s\n', strtrim(out));
    end
    if ~exist(outFile, 'file')
        errMsg = sprintf('COBRAPY_FAILED (exit %d): %s', status, last_line(out));
        return;
    end
    info = jsondecode(fileread(outFile));
    if ~strcmp(info.status, 'OK')
        errMsg = ['COBRAPY_' info.status];
        if isfield(info, 'message') && ~isempty(info.message)
            errMsg = [errMsg ': ' info.message];
        end
        return;
    end
    addedRxns = cellstr(info.addedRxns);
    addedRxns = addedRxns(:);
    addedLbs  = double(info.addedLbs(:));
    if numel(addedRxns) ~= numel(addedLbs) || ~all(ismember(addedRxns, rx(cand)))
        errMsg = 'COBRAPY_BAD_RESULT: supplement does not match the candidate exchanges';
        addedRxns = {}; addedLbs = [];
        return;
    end
    if isfield(info, 'usedDrugs') && info.usedDrugs
        warning('minSupp:Drug', 'No supplement without drug compounds exists; the supplement contains one.');
    end
catch ME
    errMsg    = ['MINIMAL_SUPPLEMENT_ERROR: ' ME.message];
    addedRxns = {};
    addedLbs  = [];
end
end

% ---------------------------------------------------------------------------
function [status, out] = run_python(pyExe, helper, args)
% Runs cobrapy_minimal_supplement.py with the given arguments.
    if isempty(helper)
        helper = fullfile(fileparts(mfilename('fullpath')), 'cobrapy_minimal_supplement.py');
    end
    if ~exist(helper, 'file')
        error('cobrapy_minimal_supplement.py not found (%s). Keep it next to findMinimalSupplement.m.', helper);
    end
    pyExe = cobrapy_python(pyExe);
    parts = [{pyExe, helper}, args];
    q = cellfun(@(s) ['"' s '"'], parts, 'UniformOutput', false);
    cmd = strjoin(q, ' ');
    if ispc
        % cmd.exe strips the first and last quote of a command that starts with a
        % quote; 'call' keeps every quoted path intact (paths with spaces)
        cmd = ['call ' cmd];
    end
    [status, out] = system([cmd ' 2>&1']);
end

function pyExe = cobrapy_python(pyExe)
    if ~isempty(pyExe), return; end
    pyExe = getenv('COBRAPY_PYTHON');
    if ~isempty(pyExe), return; end
    home = getenv('USERPROFILE');
    if isempty(home), home = getenv('HOME'); end
    tries = {fullfile(home, 'miniconda3', 'envs', 'cobrapy', 'python.exe'), ...
             fullfile(home, 'anaconda3', 'envs', 'cobrapy', 'python.exe'), ...
             fullfile(home, 'miniconda3', 'envs', 'cobrapy', 'bin', 'python'), ...
             fullfile(home, 'anaconda3', 'envs', 'cobrapy', 'bin', 'python')};
    for k = 1:numel(tries)
        if exist(tries{k}, 'file'), pyExe = tries{k}; return; end
    end
    pyExe = 'python';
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

function s = set_default(s, f, v)
    if ~isfield(s, f) || isempty(s.(f)), s.(f) = v; end
end

function delete_if_exists(files)
    for k = 1:numel(files)
        if exist(files{k}, 'file'), delete(files{k}); end
    end
end

function s = last_line(out)
    lines = strsplit(strtrim(out), newline);
    s = strtrim(lines{end});
end
