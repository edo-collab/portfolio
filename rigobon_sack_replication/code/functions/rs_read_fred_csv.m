function S = rs_read_fred_csv(file, col)
%RS_READ_FRED_CSV  Read a FRED-style CSV: first column a date (yyyy-mm-dd),
%   then numeric columns. Empty cells (e.g. bond-market holidays) become NaN.
%     S.date  : MATLAB datenum (integer days), column vector
%     S.value : numeric column number COL after the date (col = 1 -> 2nd column)
%   The file is read as text and Windows line endings (CR LF, used by
%   SP500_1985_2026.csv) are normalised first, so the parsing does not depend
%   on the MATLAB version. textscan with '%s' fields is used instead of
%   readtable because it is exact and treats an empty field simply as ''.
txt = fileread(file);
txt = strrep(txt, char(13), '');                        % CR LF -> LF
nl  = find(txt == char(10), 1);
if isempty(nl), error('rs_read_fred_csv:format', 'No data lines in %s', file); end
header = txt(1:nl - 1);
ncol = numel(strfind(header, ',')) + 1;
C = textscan(txt(nl + 1:end), repmat('%s', 1, ncol), 'Delimiter', ',', 'ReturnOnError', false);
% dates 'yyyy-mm-dd' -> [year month day] -> datenum
ymd = sscanf(sprintf('%s ', C{1}{:}), '%d-%d-%d', [3, Inf])';
if size(ymd, 1) ~= numel(C{1})
    error('rs_read_fred_csv:date', 'Unexpected date format in %s', file);
end
S.date  = datenum(ymd(:, 1), ymd(:, 2), ymd(:, 3));
S.value = str2double(C{1 + col});                       % '' -> NaN
S.date  = S.date(:);
S.value = S.value(:);
end
