% Plot5.m - Sankey of interaction transitions WT -> MRM   (fixed 2026-11-29)
% Category order now matches classifyInteraction (labels were shifted before), adds
% Obligate rescue, uses M1_Pair/M1_Alone, respects RUN_CUT05, skips unclassified pairs.
% 2026-12-03: counts only pairs classifiable in every arm (matchedPairs), adds the
% Ambiguous (FVA) and No coexistence classes.

S_PIPE    = pipelineSettings();    % shared settings (RUN_CUT05, diets, threshold, file names)
RUN_CUT05 = S_PIPE.runCut05;
commFile  = S_PIPE.commFile;
if ~isfile(commFile), error('Community CSV not found. Run Pairwise_Community first.'); end
T = readtable(commFile, 'PreserveVariableNames', true);

[catNames, ~, arms, armTitles] = interactionCategories(T, RUN_CUT05);
dietLabels = S_PIPE.plotDiets;
dietTitles = S_PIPE.dietTitles(ismember(S_PIPE.dietLabels, dietLabels));
th = S_PIPE.alphaThreshold;
nCat = numel(catNames);

for d = 1:numel(dietLabels)
    mask = matchedPairs(T, arms, dietLabels{d}, th);
    for a = 2:numel(arms)
        transitionMatrix = zeros(nCat, nCat);
        for i = find(mask)'
            [tWT, ~, ~, okWT] = pairInteractionType(T, i, 'WT',    dietLabels{d}, th);
            [tMR, ~, ~, okMR] = pairInteractionType(T, i, arms{a}, dietLabels{d}, th);
            if okWT && okMR
                transitionMatrix(tWT, tMR) = transitionMatrix(tWT, tMR) + 1;
            end
        end
        figure('Name', sprintf('Transitions - %s - WT to %s', dietTitles{d}, armTitles{a}), 'Position', [100, 100, 900, 650]);
        drawSankey(transitionMatrix, catNames, catNames);
        title(sprintf('%s: WT %s %s', dietTitles{d}, char(8594), armTitles{a}), 'Interpreter', 'none');
    end
end

function drawSankey(matrix, labelsLeft, labelsRight)
    numLeft = length(labelsLeft);
    numRight = length(labelsRight);
    
    leftTotals = sum(matrix, 2);
    rightTotals = sum(matrix, 1);
    
    maxTotal = max(sum(leftTotals), sum(rightTotals));
    if maxTotal == 0, return; end
    
    nodeWidth = 0.1;
    ySpacing = maxTotal * 0.05;
    
    colors = lines(numLeft);
    
    yLeftStart = zeros(numLeft, 1);
    yRightStart = zeros(numRight, 1);
    
    currY = 0;
    for i = 1:numLeft
        yLeftStart(i) = currY;
        currY = currY + leftTotals(i) + ySpacing;
    end
    
    currY = 0;
    for i = 1:numRight
        yRightStart(i) = currY;
        currY = currY + rightTotals(i) + ySpacing;
    end
    
    hold on;
    
    for i = 1:numLeft
        if leftTotals(i) > 0
            rectangle('Position', [0, yLeftStart(i), nodeWidth, leftTotals(i)], 'FaceColor', colors(i,:), 'EdgeColor', 'k');
            text(-0.05, yLeftStart(i) + leftTotals(i)/2, sprintf('%s (%d)', labelsLeft{i}, leftTotals(i)), 'HorizontalAlignment', 'right');
        end
    end
    
    for i = 1:numRight
        if rightTotals(i) > 0
            rectangle('Position', [1-nodeWidth, yRightStart(i), nodeWidth, rightTotals(i)], 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'k');
            text(1.05, yRightStart(i) + rightTotals(i)/2, sprintf('%s (%d)', labelsRight{i}, rightTotals(i)), 'HorizontalAlignment', 'left');
        end
    end
    
    yLeftFlow = yLeftStart;
    yRightFlow = yRightStart;
    
    for i = 1:numLeft
        for j = 1:numRight
            val = matrix(i, j);
            if val > 0
                xFlow = linspace(nodeWidth, 1-nodeWidth, 100);
                curve = 1 ./ (1 + exp(-10 * (xFlow - 0.5) / (1-2*nodeWidth)));
                curve = curve - min(curve);
                curve = curve / max(curve);
                
                yFlowTop = yLeftFlow(i) + val + (yRightFlow(j) + val - (yLeftFlow(i) + val)) * curve;
                yFlowBottom = yLeftFlow(i) + (yRightFlow(j) - yLeftFlow(i)) * curve;
                
                fill([xFlow, fliplr(xFlow)], [yFlowTop, fliplr(yFlowBottom)], colors(i,:), 'FaceAlpha', 0.5, 'EdgeColor', 'none');
                
                yLeftFlow(i) = yLeftFlow(i) + val;
                yRightFlow(j) = yRightFlow(j) + val;
            end
        end
    end
    
    xlim([-0.3, 1.3]);
    ylim([-ySpacing, max(currY, max(yLeftStart(end)+leftTotals(end), yRightStart(end)+rightTotals(end))) + ySpacing]);
    axis off;
    hold off;
end
