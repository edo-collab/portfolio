function d = rs_cell2datenum(C)
%RS_CELL2DATENUM  Convert date cells from readcell into MATLAB datenums.
%   readcell returns Excel date cells as datetime objects; other readers
%   (e.g. Octave's xlsread, used only for testing) return Excel serial
%   numbers (days since 30-Dec-1899). Both are handled. Times of day are
%   kept as the fractional part (08:30 -> 0.3542). Missing -> NaN.
d = NaN(size(C));
for k = 1:numel(C)
    c = C{k};
    if isa(c, 'datetime')
        d(k) = datenum(c);
    elseif isnumeric(c) && isscalar(c)
        d(k) = double(c) + 693960;            % Excel serial -> datenum
    elseif ischar(c) && ~isempty(strtrim(c))
        try
            d(k) = datenum(strtrim(c));
        catch
            d(k) = NaN;
        end
    end
end
end
