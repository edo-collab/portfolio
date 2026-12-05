function x = rs_cell2num(C)
%RS_CELL2NUM  Convert a cell array returned by readcell into doubles.
%   Numbers stay numbers; text such as "     --" (Bloomberg's missing value)
%   or empty/missing cells become NaN.
x = NaN(size(C));
for k = 1:numel(C)
    c = C{k};
    if (isnumeric(c) || islogical(c)) && isscalar(c)
        x(k) = double(c);
    elseif ischar(c) || (isstring(c) && isscalar(c))
        x(k) = str2double(strtrim(char(c)));
    end
end
end
