function DietTables = loadPipelineDiets(dietDir, S)
% LOADPIPELINEDIETS  Reads the diet files named in pipelineSettings (2026-12-11; this
% code was repeated in Minimal_Reactomes, Pairwise_Community and Validate_PreRun).
% Returns one entry per condition: struct with .rxns (EX_*(e) IDs) and .lbs, or []
% for Unconstrained. Lumen IDs EX_*[u] become EX_*(e); applyDiet maps them back to
% [u] for pair models.
if nargin < 2 || isempty(S), S = pipelineSettings(); end
n = numel(S.dietLabels);
DietTables = cell(n, 1);
for d = 1:n
    if isempty(S.dietFiles{d}), continue; end
    file = fullfile(dietDir, [S.dietFiles{d} '.txt']);
    T = readtable(file, 'FileType', 'text', 'Delimiter', '\t', 'ReadVariableNames', false);
    rxns = strtrim(cellstr(T{:,1}));
    rxns = strrep(rxns, '[u]', '(e)');
    rxns = strrep(rxns, 'EX_H2(e)', 'EX_h2(e)');
    rxns = strrep(rxns, 'EX_glc(e)', 'EX_glc_D(e)');
    DietTables{d} = struct('rxns', {rxns}, 'lbs', double(T{:,2}));
end
end
