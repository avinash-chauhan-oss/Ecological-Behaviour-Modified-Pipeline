% Plot7_fixed.m - Jaccard similarity (WT reaction sets) vs interaction type
% (fixed 2026-11-29) Neutral and Competition were swapped in classifyMeta; models
% are loaded by finding the struct with .rxns (not the first field); uses
% M1_Pair/M1_Alone, respects RUN_CUT05, skips unclassified pairs.
% Meta classes: Positive = Mutualism, Commensalism, Obligate rescue;
%               Negative = Amensalism, Parasitism, Competition; Neutral = Neutralism.
% 2026-12-03: matched pairs only; Ambiguous and No coexistence pairs are left out
% of the three meta classes (printed counts).

S_PIPE    = pipelineSettings();    % shared settings (RUN_CUT05, diets, threshold, file names)
RUN_CUT05 = S_PIPE.runCut05;
commFile  = S_PIPE.commFile;
base_dir  = pwd;     % folder with the original WT .mat models
if ~isfile(commFile), error('Community CSV not found. Run Pairwise_Community first.'); end
T = readtable(commFile, 'PreserveVariableNames', true);

[~, ~, arms, armTitles] = interactionCategories(T, RUN_CUT05);
dietLabels = S_PIPE.plotDiets;
dietTitles = S_PIPE.dietTitles(ismember(S_PIPE.dietLabels, dietLabels));
th = S_PIPE.alphaThreshold;
nA = numel(arms);
colorMap = [0.2 0.8 0.2; 0.8 0.2 0.2; 0.8 0.8 0.8];   % Positive, Negative, Neutral

%% Jaccard similarity of WT reaction sets
rxnCache = containers.Map();
jaccardSim = nan(height(T), 1);
disp('Calculating Jaccard similarities...');
for i = 1:height(T)
    names = strsplit(T.Community{i}, '_AND_');
    r1 = getRxns(names{1}, base_dir, rxnCache);
    r2 = getRxns(names{2}, base_dir, rxnCache);
    jaccardSim(i) = numel(intersect(r1, r2)) / numel(union(r1, r2));
end

p33 = prctile(jaccardSim, 100/3);
p66 = prctile(jaccardSim, 200/3);
tertIdx = ones(height(T), 1);
tertIdx(jaccardSim > p33 & jaccardSim <= p66) = 2;
tertIdx(jaccardSim > p66) = 3;

%% Process & plot
for d = 1:numel(dietLabels)
    compData = zeros(3, 3, nA);
    nOut = zeros(1, nA);
    mask = matchedPairs(T, arms, dietLabels{d}, th);
    for i = find(mask)'
        t = tertIdx(i);
        for a = 1:nA
            type = pairInteractionType(T, i, arms{a}, dietLabels{d}, th);
            m = classifyMeta(type);
            if isnan(m)
                nOut(a) = nOut(a) + 1;
                continue;
            end
            compData(t, m, a) = compData(t, m, a) + 1;
        end
    end
    fprintf('%s: Ambiguous / No coexistence pairs left out per arm:%s\n', dietLabels{d}, sprintf(' %d', nOut));

    figure('Name', sprintf('Jaccard vs Interaction - %s', dietTitles{d}), 'Position', [100, 100, 250 * nA + 300, 600]);
    yLabels = {'Low', 'Medium', 'High'};
    maxTotal = max(sum(compData, 2), [], 'all');
    if maxTotal == 0, maxTotal = 1; end
    hold on;
    for sc = 1:nA
        for t = 1:3
            counts = squeeze(compData(t, :, sc));
            total = sum(counts);
            if total > 0
                drawScaledPie(sc, 4 - t, counts, colorMap, total, maxTotal, 0.4);
            end
        end
    end
    xlim([0.5 nA + 0.5]); ylim([0.5 3.5]);
    xticks(1:nA); xticklabels(armTitles);
    yticks(1:3); yticklabels(fliplr(yLabels)); ylabel('Jaccard similarity tertile');
    set(gca, 'TickLabelInterpreter', 'none', 'FontSize', 10);
    title(sprintf('Interaction composition by similarity - %s', dietTitles{d}));
    legH = gobjects(3, 1);
    for k = 1:3
        legH(k) = fill(NaN, NaN, colorMap(k, :));
    end
    legend(legH, {'Positive', 'Negative', 'Neutral'}, 'Location', 'northeastoutside');
    axis normal; box on; hold off;
end

function metaType = classifyMeta(type)
    if ismember(type, [1, 2, 7])
        metaType = 1;        % positive
    elseif ismember(type, [4, 5, 6])
        metaType = 2;        % negative
    elseif type == 3
        metaType = 3;        % neutral (3)
    else
        metaType = NaN;      % 8 Ambiguous, 9 No coexistence, 10 Low-growth rescue: not in a meta class
    end
end

function rx = getRxns(name, base_dir, cache)
    if isKey(cache, name)
        rx = cache(name);
        return;
    end
    S = load(fullfile(base_dir, [name '.mat']));
    fn = fieldnames(S);
    m = [];
    for k = 1:numel(fn)
        tmp = S.(fn{k});
        if iscell(tmp) && ~isempty(tmp), tmp = tmp{1}; end
        if isstruct(tmp) && isfield(tmp, 'rxns'), m = tmp; break; end
    end
    if isempty(m), error('No COBRA model found in %s.mat', name); end
    rx = strtrim(cellstr(m.rxns));
    cache(name) = rx; %#ok<NASGU>  containers.Map is a handle object
end

function drawScaledPie(x, y, counts, colors, total, maxTotal, maxRadius)
    radius = maxRadius * sqrt(total / maxTotal);
    if total == 0, return; end
    
    angles = 2 * pi * (counts / total);
    startAngle = 0;
    
    for k = 1:length(counts)
        if counts(k) > 0
            endAngle = startAngle + angles(k);
            theta = linspace(startAngle, endAngle, 50);
            xf = x + radius * [0, cos(theta), 0];
            yf = y + radius * [0, sin(theta), 0];
            fill(xf, yf, colors(k,:), 'EdgeColor', 'k', 'LineWidth', 0.5);
            startAngle = endAngle;
        end
    end
end
