function rv = rs_rolling_var(v, w, kind)
%RS_ROLLING_VAR  Rolling sample variance (divisor w-1) over w observations.
%   'trailing': window t-w+1 ... t (uses only past information; main choice)
%   'centred' : window t-15 ... t+14 for w = 30 (robustness)
%   Days without a full window get NaN and are left unclassified.
v  = v(:);
n  = numel(v);
rv = NaN(n, 1);
if strcmp(kind, 'trailing')
    for t = w:n
        rv(t) = var(v(t - w + 1:t));
    end
else
    h1 = floor(w / 2);
    h2 = w - h1 - 1;
    for t = h1 + 1:n - h2
        rv(t) = var(v(t - h1:t + h2));
    end
end
end
