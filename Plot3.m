% Plot3.m - Interaction composition across diets (%)   (fixed 2026-11-29)
% Same counting rule as Plot1; percentages are of the pairs that could be classified.
% 2026-12-03: counts only pairs classifiable in every arm (matchedPairs), adds the
% Ambiguous (FVA) and No coexistence classes.

S_PIPE    = pipelineSettings();    % shared settings (RUN_CUT05, diets, threshold, file names)
RUN_CUT05 = S_PIPE.runCut05;
commFile  = S_PIPE.commFile;
if ~isfile(commFile), error('Community CSV not found. Run Pairwise_Community first.'); end
T = readtable(commFile, 'PreserveVariableNames', true);

[catNames, catColors, arms] = interactionCategories(T, RUN_CUT05);
diets = S_PIPE.plotDiets;  dietShort = S_PIPE.dietShort(ismember(S_PIPE.dietLabels, diets));
th = S_PIPE.alphaThreshold;
nCat = numel(catNames);

counts = zeros(numel(diets) * numel(arms), nCat);
labels = cell(numel(diets) * numel(arms), 1);
r = 0;
for d = 1:numel(diets)
    mask = matchedPairs(T, arms, diets{d}, th);
    for a = 1:numel(arms)
        r = r + 1;
        labels{r} = sprintf('%s %s (N=%d)', dietShort{d}, strrep(arms{a}, 'MRM_', ''), sum(mask));
        for p = find(mask)'
            type = pairInteractionType(T, p, arms{a}, diets{d}, th);
            counts(r, type) = counts(r, type) + 1;
        end
    end
end

rowSums = sum(counts, 2);
percs = 100 * counts ./ max(rowSums, 1);

figure('Position', [100, 100, 900, 600]);
hb = bar(percs, 'stacked');
for k = 1:nCat, hb(k).FaceColor = catColors(k, :); end
set(gca, 'XTick', 1:numel(labels), 'XTickLabel', labels, 'TickLabelInterpreter', 'none');
xtickangle(45);
ylabel('Percentage of classified pairs (%)');
ylim([0 100]);
title('Interaction composition across diets and arms');
legend(catNames, 'Location', 'eastoutside');
