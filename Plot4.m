% Plot4.m - 52x52 interaction heatmap: WT (upper) vs one MRM arm (lower)
% (fixed 2026-11-29) Category order now matches classifyInteraction, pairs that
% could not be classified are white instead of "Neutral", clim -> caxis (R2019b).
% 2026-12-03: counts only pairs classifiable in every arm (matchedPairs), adds the
% Ambiguous (FVA) and No coexistence classes.

S_PIPE    = pipelineSettings();    % shared settings (RUN_CUT05, diets, threshold, file names)
RUN_CUT05 = S_PIPE.runCut05;
commFile  = S_PIPE.commFile;
if ~isfile(commFile), error('Community CSV not found. Run Pairwise_Community first.'); end
T = readtable(commFile, 'PreserveVariableNames', true);

[catNames, catColors, arms, armTitles] = interactionCategories(T, RUN_CUT05);
dietLabels = S_PIPE.plotDiets;
dietTitles = S_PIPE.dietTitles(ismember(S_PIPE.dietLabels, dietLabels));
th = S_PIPE.alphaThreshold;
nCat = numel(catNames);

speciesSet = {};
for i = 1:height(T)
    names = strsplit(T.Community{i}, '_AND_');
    speciesSet = [speciesSet, names(1), names(2)]; %#ok<AGROW>
end
speciesList = unique(speciesSet);
nSp = numel(speciesList);
spIdx = containers.Map(speciesList, 1:nSp);

for d = 1:numel(dietLabels)
    mask = matchedPairs(T, arms, dietLabels{d}, th);
    for a = 2:numel(arms)            % arm 1 is WT
        M = nan(nSp, nSp);
        for i = find(mask)'
            names = strsplit(T.Community{i}, '_AND_');
            i1 = spIdx(names{1}); i2 = spIdx(names{2});
            [tWT, ~, ~, okWT]   = pairInteractionType(T, i, 'WT',    dietLabels{d}, th);
            [tMR, ~, ~, okMR]   = pairInteractionType(T, i, arms{a}, dietLabels{d}, th);
            lo = min(i1, i2); hi = max(i1, i2);
            if okWT, M(lo, hi) = tWT; end   % upper triangle = WT
            if okMR, M(hi, lo) = tMR; end   % lower triangle = MRM
        end

        figure('Name', sprintf('%s - WT vs %s', dietTitles{d}, armTitles{a}), 'Position', [100, 100, 850, 800]);
        h = imagesc(M);
        set(h, 'AlphaData', ~isnan(M));           % unclassified / diagonal = white
        set(gca, 'Color', [1 1 1]);
        colormap(catColors);
        caxis([0.5, nCat + 0.5]);
        title(sprintf('%s: WT (upper) vs %s (lower)', dietTitles{d}, armTitles{a}), 'Interpreter', 'none');
        xticks(1:nSp); yticks(1:nSp);
        xticklabels(strrep(speciesList, '_', ' ')); yticklabels(strrep(speciesList, '_', ' '));
        xtickangle(90);
        set(gca, 'TickLabelInterpreter', 'none', 'FontSize', 6);
        hold on;
        hLeg = gobjects(nCat, 1);
        for k = 1:nCat
            hLeg(k) = plot(NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', catColors(k, :), 'MarkerEdgeColor', 'k');
        end
        legend(hLeg, catNames, 'Location', 'northeastoutside');
        hold off;
        axis square;
    end
end
