function rs_write_csv(file, header, rows)
%RS_WRITE_CSV  Write a cell array (numbers and/or text) as a CSV file.
%   header: 1 x m cellstr; rows: n x m cell. Numbers are written with 10
%   significant digits; NaN as empty; text is quoted if it contains a comma.
fid = fopen(file, 'w');
if fid < 0, error('rs_write_csv:open', 'Cannot write %s', file); end
fprintf(fid, '%s\n', strjoin(cellfun(@csvfield, header, 'UniformOutput', false), ','));
for r = 1:size(rows, 1)
    f = cell(1, size(rows, 2));
    for c = 1:size(rows, 2)
        f{c} = csvfield(rows{r, c});
    end
    fprintf(fid, '%s\n', strjoin(f, ','));
end
fclose(fid);
end

function s = csvfield(v)
if ischar(v)
    s = v;
    if any(s == ',') || any(s == '"')
        s = ['"', strrep(s, '"', '""'), '"'];
    end
elseif islogical(v) && isscalar(v)
    s = sprintf('%d', v);
elseif isnumeric(v) && isscalar(v)
    if isnan(v)
        s = '';
    elseif v == round(v) && abs(v) < 1e9
        s = sprintf('%d', v);
    else
        s = sprintf('%.10g', v);
    end
elseif isempty(v)
    s = '';
else
    s = '?';
end
end
