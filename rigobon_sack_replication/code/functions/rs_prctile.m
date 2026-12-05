function q = rs_prctile(x, p)
%RS_PRCTILE  Percentile without the Statistics Toolbox.
%   Same definition as MATLAB's prctile: the k-th sorted value sits at the
%   (k-0.5)/n*100 percentile, with linear interpolation in between.
x = sort(x(~isnan(x)));
x = x(:);
n = numel(x);
if n == 0
    q = NaN;
    return
end
pos = n * p / 100 + 0.5;
if pos <= 1
    q = x(1);
elseif pos >= n
    q = x(n);
else
    lo = floor(pos);
    q  = x(lo) + (pos - lo) * (x(lo + 1) - x(lo));
end
end
