% Plot2.m - Growth alone vs growth in the pair   (fixed 2026-11-29)
% x = <arm>_Mk_Alone (same joined model, partner switched off), y = <arm>_Mk_Pair.
% 2026-12-03: matched pairs only; No coexistence pairs have no pair growth and are not drawn.

S_PIPE    = pipelineSettings();    % shared settings (RUN_CUT05, diets, threshold, file names)
RUN_CUT05 = S_PIPE.runCut05;
commFile  = S_PIPE.commFile;
if ~isfile(commFile), error('Community CSV not found. Run Pairwise_Community first.'); end
T = readtable(commFile, 'PreserveVariableNames', true);

[~, ~, arms, armTitles] = interactionCategories(T, RUN_CUT05);
diets = S_PIPE.plotDiets;
nA = numel(arms);

figure('Position', [100, 100, 850, 280 * nA]);
k = 0;
for a = 1:nA
    for d = 1:numel(diets)
        k = k + 1;
        mask = matchedPairs(T, arms, diets{d});
        subplot(nA, numel(diets), k);
        hold on;
        x = []; y = [];
        for p = 1:height(T)
            [type, ~, ~, ok, gc1, gc2, gm1, gm2] = pairInteractionType(T, p, arms{a}, diets{d});
            if mask(p) && ok && type ~= 9
                x = [x; gm1; gm2]; %#ok<AGROW>
                y = [y; gc1; gc2]; %#ok<AGROW>
            end
        end
        scatter(x, y, 20, 'b', 'filled', 'MarkerFaceAlpha', 0.4);
        lim = max([x; y; 1e-3]) * 1.05;
        plot([0 lim], [0 lim], 'k--');
        xlim([0 lim]); ylim([0 lim]);
        xlabel('Growth alone (1/h)');
        ylabel('Growth in pair (1/h)');
        title(sprintf('%s - %s', armTitles{a}, diets{d}), 'Interpreter', 'none');
        hold off;
    end
end
sgtitle('Growth alone vs growth in the pair');
