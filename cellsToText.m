function C = cellsToText(C)
% CELLSTOTEXT  Cell array -> text for writetable, with the pipeline's CSV convention
% (2026-12-11): NaN or empty -> blank, numbers with 15 significant digits, logical ->
% yes/no, text unchanged. readtable reads the blanks back as NaN.
for k = 1:numel(C)
    x = C{k};
    if ischar(x)
        continue;
    elseif isstring(x)
        C{k} = char(x);
    elseif isempty(x) || ((isnumeric(x) || islogical(x)) && isnan(double(x)))
        C{k} = '';
    elseif islogical(x)
        if x, C{k} = 'yes'; else, C{k} = 'no'; end
    else
        C{k} = sprintf('%.15g', double(x));
    end
end
end
