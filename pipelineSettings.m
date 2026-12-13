function S = pipelineSettings()
% PIPELINESETTINGS  Settings shared by more than one script, defined in one place.
% Change values here rather than in the individual scripts.
%
% Used by Minimal_Reactomes, Pairwise_Community, Validate_PreRun,
% Analysis_MRM_Repertoire, Plot1-7 and the helper functions.

persistent cache
if ~isempty(cache), S = cache; return; end

% --- Models and conditions ---
S.modelFiles = pipelineModelNames();                     % 52 AGORA2 .mat files
S.dietFiles  = {'high_fiber_vmh', 'Western_VMH', ''};    % files in Diets\ ('' = no diet); other files there are ignored
S.dietLabels = {'High_Fiber', 'Western', 'Unconstrained'};
S.dietShort  = {'HF', 'WES', 'UNC'};                     % prefixes in minReactModels_WideSummary.csv
S.dietTitles = {'High Fiber Diet', 'Western Diet', 'Unconstrained'};
S.plotDiets  = {'High_Fiber', 'Western'};                % Unconstrained is a reference, not plotted

% --- Minimal reactome arms ---
S.runCut05   = false;      % true = also build the strict arm at GrowthRateCutoff 0.5 (cut05)
S.minReactTol = 1e-8;      % flux tolerance passed to minReact

% --- Thresholds ---
S.viabilityTol    = 1e-6;   % "grows": WT on the plain diet, MRM candidates, alone/pair growth, alpha
S.rescueMinGrowth = 0.01;   % rescue target growth (1/h), capped at 95% of the maximum
S.pairFloor       = 0.001;  % imposed biomass floor for each member in a pair
S.lowGrowthFloor  = 1e-6;   % floor used to tell Low-growth rescue from No coexistence
S.fvaFraction     = 0.9999; % pair FVA keeps this fraction of the community optimum
S.alphaThreshold  = 0.1;    % |alpha| above this = positive / negative effect

% --- COBRApy rescue (findMinimalSupplement.m -> cobrapy_minimal_supplement.py) ---
% python '' = auto: env var COBRAPY_PYTHON, then %USERPROFILE%\miniconda3\envs\cobrapy\python.exe,
% then %USERPROFILE%\anaconda3\envs\cobrapy\python.exe, then 'python' on the PATH
S.rescue = struct('python', '', 'solver', 'gurobi', 'timeLimit', 300, 'tol', 1e-9, ...
    'gurobiMajor', 13, 'verbose', true, 'helper', '');

% --- Files ---
S.mrmDir   = 'minReactModels';                         % Minimal_Reactomes output folder
S.commFile = 'Community_Results_Wide_52Models.csv';    % Pairwise_Community output

cache = S;
end
