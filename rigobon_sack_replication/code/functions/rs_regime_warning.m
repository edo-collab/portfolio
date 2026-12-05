function w = rs_regime_warning(nn, E, cfg)
%RS_REGIME_WARNING  Text warning for regimes below cfg.min_regime_obs
%   observations and for GMM estimates that could not use all four regimes.
w = '';
for j = 1:numel(nn)
    if nn(j) < cfg.min_regime_obs
        w = [w, sprintf('regime %d has %d obs; ', j, nn(j))]; %#ok<AGROW>
    end
end
if isempty(E.regimes_used)
    w = [w, 'GMM not estimable; '];
elseif ~strcmp(E.regimes_used, '1,2,3,4')
    w = [w, sprintf('GMM uses regimes %s; ', E.regimes_used)];
end
if ~isempty(w), w = w(1:end - 2); end
end
