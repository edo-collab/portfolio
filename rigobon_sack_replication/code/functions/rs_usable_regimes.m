function ok = rs_usable_regimes(Om, nn, cfg)
%RS_USABLE_REGIMES  A regime can be used if it has at least cfg.min_regime_use
%   observations and a positive-definite covariance matrix (needed by chol in
%   the bootstrap). Small regimes are still used but flagged (< 40 obs).
ok = false(size(nn));
for j = 1:numel(nn)
    if nn(j) >= cfg.min_regime_use && all(~isnan(Om(j, :)))
        ok(j) = Om(j, 1) > 0 && (Om(j, 1) * Om(j, 3) - Om(j, 2) ^ 2) > 0;
    end
end
end
