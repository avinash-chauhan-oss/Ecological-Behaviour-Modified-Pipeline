function [mask, nFailed] = matchedPairs(T, arms, diet, th)
% MATCHEDPAIRS Pairs that could be classified in EVERY arm for one diet (2026-12-03).
% WT and MRM bars are only comparable when they count the same pairs; a pair whose
% MRM arm failed (technical "Failed": MRM not PASS / missing / solver error) is left
% out of every arm. nFailed(a) = pairs that failed in arm a.
%
%   [mask, nFailed] = matchedPairs(T, arms, diet, th)

if nargin < 4 || isempty(th)
    S = pipelineSettings();
    th = S.alphaThreshold;
end
nP = height(T);
okAll = true(nP, 1);
nFailed = zeros(1, numel(arms));
for a = 1:numel(arms)
    for p = 1:nP
        [~, ~, ~, ok] = pairInteractionType(T, p, arms{a}, diet, th);
        if ~ok
            okAll(p) = false;
            nFailed(a) = nFailed(a) + 1;
        end
    end
end
mask = okAll;
fprintf('%s: %d of %d pairs classifiable in every arm (failed per arm:%s)\n', ...
    diet, sum(mask), nP, sprintf(' %d', nFailed));
end
