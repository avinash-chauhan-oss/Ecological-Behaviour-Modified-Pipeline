% Plot1.m - Interaction types stacked bar (counts)   (fixed 2026-11-29)
% Uses <arm>_M1_Pair / _M1_Alone from the community CSV (same joined model and lumen
% diet), respects RUN_CUT05, skips pairs whose arm failed, and adds Obligate rescue.
% 2026-12-03: counts only pairs classifiable in every arm (matchedPairs), adds the
% Ambiguous (FVA) and No coexistence classes.

S_PIPE    = pipelineSettings();    % shared settings (RUN_CUT05, diets, threshold, file names)
RUN_CUT05 = S_PIPE.runCut05;
commFile  = S_PIPE.commFile;
if ~isfile(commFile), error('Community CSV not found. Run Pairwise_Community first.'); end
T = readtable(commFile, 'PreserveVariableNames', true);

[catNames, catColors, arms, armTitles] = interactionCategories(T, RUN_CUT05);
diets = S_PIPE.plotDiets;  dietShort = S_PIPE.dietShort(ismember(S_PIPE.dietLabels, diets));
th = S_PIPE.alphaThreshold;
nCat = numel(catNames);

counts  = zeros(numel(diets) * numel(arms), nCat);
skipped = zeros(numel(diets) * numel(arms), 1);
labels  = cell(numel(diets) * numel(arms), 1);
r = 0;
for d = 1:numel(diets)
    mask = matchedPairs(T, arms, diets{d}, th);
    for a = 1:numel(arms)
        r = r + 1;
        labels{r} = sprintf('%s %s (N=%d)', dietShort{d}, strrep(arms{a}, 'MRM_', ''), sum(mask));
        for p = 1:height(T)
            if ~mask(p)
                skipped(r) = skipped(r) + 1;
                continue;
            end
            type = pairInteractionType(T, p, arms{a}, diets{d}, th);
            counts(r, type) = counts(r, type) + 1;
        end
    end
end

figure('Position', [100, 100, 900, 600]);
hb = bar(counts, 'stacked');
for k = 1:nCat, hb(k).FaceColor = catColors(k, :); end
set(gca, 'XTick', 1:numel(labels), 'XTickLabel', labels, 'TickLabelInterpreter', 'none');
xtickangle(45);
ylabel('Number of pairs');
title('Interaction types across diets and arms');
legend(catNames, 'Location', 'eastoutside');
for k = 1:numel(labels)
    if skipped(k) > 0
        fprintf('%s: %d pairs left out (failed in at least one arm)\n', labels{k}, skipped(k));
    end
end
