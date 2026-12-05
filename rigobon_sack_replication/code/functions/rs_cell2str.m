function s = rs_cell2str(C)
%RS_CELL2STR  Convert a cell array from readcell into a cellstr (trimmed).
%   Non-text cells (numbers, dates, missing) become ''.
s = repmat({''}, size(C));
for k = 1:numel(C)
    c = C{k};
    if ischar(c)
        s{k} = strtrim(c);
    elseif isstring(c) && isscalar(c)
        s{k} = strtrim(char(c));
    end
end
end
