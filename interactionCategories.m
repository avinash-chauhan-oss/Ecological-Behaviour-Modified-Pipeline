function [names, colors, arms, armTitles] = interactionCategories(T, RUN_CUT05)
% INTERACTIONCATEGORIES Names and colours of the interaction classes, in the order
% returned by classifyInteraction / pairInteractionType, plus the arms to plot.
%
%   [names, colors, arms, armTitles] = interactionCategories(T, RUN_CUT05)
%   T          community results table (used to check which arms exist)
%   RUN_CUT05  default: pipelineSettings().runCut05

names = {'Mutualism (+/+)', 'Commensalism (+/0)', 'Neutralism (0/0)', ...
         'Amensalism (-/0)', 'Parasitism (+/-)', 'Competition (-/-)', 'Obligate rescue', ...
         'Ambiguous (FVA)', 'No coexistence (0.001 floor)', 'Low-growth rescue (<0.001)'};
colors = [0.00 0.70 0.00;   % 1 Mutualism
          0.55 0.90 0.55;   % 2 Commensalism
          0.80 0.80 0.80;   % 3 Neutralism
          1.00 0.60 0.60;   % 4 Amensalism
          1.00 0.55 0.00;   % 5 Parasitism
          0.85 0.00 0.00;   % 6 Competition
          0.20 0.40 0.90;   % 7 Obligate rescue
          0.95 0.85 0.30;   % 8 Ambiguous (class differs across the FVA range)
          0.35 0.35 0.35;   % 9 No coexistence at the imposed floor
          0.55 0.75 1.00];  % 10 Low-growth rescue: coexist only below the floor

if nargin < 2 || isempty(RUN_CUT05)
    S = pipelineSettings();
    RUN_CUT05 = S.runCut05;
end
arms      = {'WT', 'MRM_cut1', 'MRM_ext'};
armTitles = {'WT', 'MRM strict (cutoff 1.0)', 'MRM eco (cutoff 1.0, EX + transport kept)'};
if RUN_CUT05
    arms{end+1}      = 'MRM_cut05';
    armTitles{end+1} = 'MRM strict (cutoff 0.5)';
end

if nargin >= 1 && ~isempty(T)
    for a = 1:numel(arms)
        col = sprintf('%s_Status_High_Fiber', arms{a});
        if ~ismember(col, T.Properties.VariableNames)
            error('interactionCategories:MissingArm', ...
                'Column %s not found. Is RUN_CUT05 the same as in Pairwise_Community?', col);
        end
    end
end
end
