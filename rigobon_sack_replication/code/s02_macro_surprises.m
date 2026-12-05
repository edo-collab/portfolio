function SUR = s02_macro_surprises(DATA, cfg)
%S02_MACRO_SURPRISES  Macro news x_t: standardised surprises placed on the
%   release day (zero on all other days), paper p. 643.
%
%   (a) Bloomberg surprises (Nov-1996 on): surprise = Eff - Sond(Mdn) for the
%       six releases of Table I, divided by its full-sample SD per indicator.
%       Data cleaning (all reported in output/data_issues.csv):
%         - GDP: advance estimate only (Periodo ending in "A"; in 1996 the
%           first estimate in the file is labelled "P");
%         - exact duplicate rows (same ticker, day and reference period)
%           are dropped;
%         - a monthly release whose reference month equals its release month
%           is impossible (data are published with a lag): treated as
%           mis-dated and dropped;
%         - missing survey or actual -> surprise 0 (known gaps);
%         - two releases of the same indicator on one day (2025 shutdown
%           backlog) -> their standardised surprises are summed.
%   (b) Statistical payroll surprise (before Bloomberg coverage): first-
%       release change of payrolls (ALFRED vintages) minus an AR(3) forecast
%       estimated on the previous (up to) 120 first-release changes released
%       BEFORE the current release (real time, no look-ahead).
%   (c) Placement: release at 08:30 or 10:00 ET = before the 16:00 close, so
%       the surprise belongs to the same trading day; a release on a non-
%       common day moves to the next common day.
%   (d) Validation 1997-2026: first-release change vs Bloomberg actual, and
%       correlation of statistical and Bloomberg payroll surprises.
%   Output SUR.(rate).X (n x 6, order cfg.ind_names) and SUR.(rate).V
%   (true on days with a valid surprise), one set per rate calendar.

fprintf('[s02] Building macro surprises ...\n');
months = {'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'};
B = DATA.bbg;
issues = cell(0, 4);              % indicator, ticker, date, description

%% (a) Bloomberg releases -------------------------------------------------------
for k = 1:numel(cfg.ind_names)
    name = cfg.ind_names{k};
    idx = find(ismember(B.ticker, cfg.ind_tickers{k}));
    per = B.period(idx);
    rd  = floor(B.datetime(idx));
    if strcmp(name, 'GDP')
        [yy, ~] = datevec(rd);
        isA = ~cellfun(@isempty, regexp(per, 'A$', 'once'));
        isP = ~cellfun(@isempty, regexp(per, 'P$', 'once')) & yy == 1996;
        idx = idx(isA | isP);
    end
    % exact duplicates: same ticker, same calendar day, same reference period
    drop = false(size(idx));
    for r = 2:numel(idx)
        for q = 1:r - 1
            if ~drop(q) && strcmp(B.ticker{idx(r)}, B.ticker{idx(q)}) && ...
                    floor(B.datetime(idx(r))) == floor(B.datetime(idx(q))) && ...
                    strcmp(B.period{idx(r)}, B.period{idx(q)})
                drop(r) = true;
                issues(end + 1, :) = {name, B.ticker{idx(r)}, datestr(B.datetime(idx(r)), 'yyyy-mm-dd'), ...
                    ['duplicate row dropped (reference period ', B.period{idx(r)}, ')']}; %#ok<AGROW>
                break
            end
        end
    end
    idx = idx(~drop);
    % mis-dated monthly releases (reference month = release month)
    if ~strcmp(name, 'GDP')
        [~, mm] = datevec(floor(B.datetime(idx)));
        ref = zeros(size(idx));
        for r = 1:numel(idx)
            hit = find(strcmp(months, B.period{idx(r)}), 1);
            if ~isempty(hit), ref(r) = hit; end
        end
        bad = ref > 0 & mod(mm - ref, 12) == 0;
        for r = find(bad(:))'
            issues(end + 1, :) = {name, B.ticker{idx(r)}, datestr(B.datetime(idx(r)), 'yyyy-mm-dd'), ...
                ['mis-dated: reference month ', B.period{idx(r)}, ' released in the same month; dropped']}; %#ok<AGROW>
        end
        idx = idx(~bad);
    end
    [~, o] = sort(B.datetime(idx));                    % chronological (stable)
    idx = idx(o);
    BB.(name).rdate  = floor(B.datetime(idx));
    BB.(name).rtime  = 24 * (B.datetime(idx) - floor(B.datetime(idx)));   % hours ET
    BB.(name).period = B.period(idx);
    BB.(name).ticker = B.ticker(idx);
    BB.(name).actual = B.actual(idx);
    BB.(name).raw    = B.actual(idx) - B.survey(idx);  % NaN if either missing
    nmiss = sum(isnan(BB.(name).raw));
    if nmiss > 0
        for r = find(isnan(BB.(name).raw))'
            issues(end + 1, :) = {name, BB.(name).ticker{r}, datestr(BB.(name).rdate(r), 'yyyy-mm-dd'), ...
                'survey or actual missing: surprise set to 0'}; %#ok<AGROW>
        end
    end
    if any(BB.(name).rtime >= 16)
        warning('s02:time', '%s: some releases after the close; moved to next day', name);
    end
end
first_bbg_nfp = BB.NFPAY.rdate(1);

%% (b) Statistical payroll surprise -------------------------------------------------
FR = first_release_payrolls(DATA.alfred);
FR = ar3_surprise(FR, cfg);
use_stat = FR.release >= cfg.repl_start & FR.release < first_bbg_nfp;   % where it is used
ok_stat = use_stat & ~isnan(FR.u);
sd_stat = std(FR.u(ok_stat));
i0 = find(FR.release >= cfg.repl_start, 1);
i120 = find(FR.nobs_ar >= cfg.ar_window, 1);
fprintf(['      statistical payroll surprise: %d releases %s..%s (SD %.1f thousand);\n' ...
         '      AR(3) uses %d months at the first in-sample release, 120 from %s\n'], ...
    sum(use_stat), datestr(min(FR.release(use_stat)), 'yyyy-mm-dd'), ...
    datestr(max(FR.release(use_stat)), 'yyyy-mm-dd'), sd_stat, FR.nobs_ar(i0), ...
    datestr(FR.release(i120), 'yyyy-mm-dd'));

%% standardisation (full-sample SD per indicator) --------------------------------------
summ = cell(0, 7);
for k = 1:numel(cfg.ind_names)
    name = cfg.ind_names{k};
    raw = BB.(name).raw;
    ok = ~isnan(raw);
    use = ok;
    if cfg.sd_excl_covid
        use = use & ~(BB.(name).rdate >= cfg.covid(1) & BB.(name).rdate <= cfg.covid(2));
    end
    sd = std(raw(use));
    BB.(name).sd = sd;
    BB.(name).z = raw / sd;
    BB.(name).z(~ok) = 0;
    BB.(name).ok = ok;
    if strcmp(name, 'NFPAY')
        summ(end + 1, :) = {'NFPAY_statistical', sum(use_stat), sum(ok_stat), ...
            datestr(min(FR.release(use_stat)), 'yyyy-mm-dd'), ...
            datestr(max(FR.release(use_stat)), 'yyyy-mm-dd'), sd_stat, 'thousands of persons'}; %#ok<AGROW>
    end
    if strcmp(name, 'NFPAY'), units = 'persons';
    elseif strcmp(name, 'NAPM'), units = 'index points';
    else, units = 'decimal (0.003 = 0.3%)';
    end
    summ(end + 1, :) = {[name, '_Bloomberg'], numel(raw), sum(ok), ...
        datestr(BB.(name).rdate(1), 'yyyy-mm-dd'), datestr(BB.(name).rdate(end), 'yyyy-mm-dd'), ...
        sd, units}; %#ok<AGROW>
end
if ~cfg.sd_excl_covid
    nfp = BB.NFPAY;
    ex = nfp.ok & ~(nfp.rdate >= cfg.covid(1) & nfp.rdate <= cfg.covid(2));
    fprintf('      NFP survey surprise SD: %.0f (full sample), %.0f excluding Mar-Dec 2020\n', ...
        nfp.sd, std(nfp.raw(ex)));
end
rs_write_csv(fullfile(cfg.out_dir, 'surprises_summary.csv'), ...
    {'indicator', 'n_releases', 'n_valid', 'first', 'last', 'sd_raw_surprise', 'units'}, summ);

%% (c) placement on each rate calendar ------------------------------------------------
for r = 1:numel(cfg.rates)
    rate = cfg.rates{r};
    cal = DATA.(rate).date;
    X = zeros(numel(cal), 6);
    V = false(numel(cal), 6);
    for k = 1:numel(cfg.ind_names)
        name = cfg.ind_names{k};
        [X(:, k), V(:, k)] = place_on_days(cal, BB.(name).rdate, BB.(name).rtime, BB.(name).z, BB.(name).ok);
        if strcmp(name, 'NFPAY')
            zst = FR.u(use_stat) / sd_stat;
            okst = ~isnan(zst);
            zst(~okst) = 0;
            [xs, vs] = place_on_days(cal, FR.release(use_stat), 8.5 * ones(sum(use_stat), 1), zst, okst);
            X(:, k) = X(:, k) + xs;
            V(:, k) = V(:, k) | vs;
        end
    end
    SUR.(rate).X = X;
    SUR.(rate).V = V;
end

%% (d) validation of the payroll construction (1997-2026) ------------------------------------
nfp = BB.NFPAY;
match = NaN(numel(nfp.rdate), 1);
for r = 1:numel(nfp.rdate)
    t = find(FR.release == nfp.rdate(r) & strcmp(FR.month, nfp.period{r}), 1);
    if ~isempty(t), match(r) = t; end
end
m = ~isnan(match);
yb = NaN(size(match));  ub = NaN(size(match));
yb(m) = FR.y(match(m));  ub(m) = FR.u(match(m));
has_act = m & ~isnan(nfp.actual);
same = has_act & abs(yb - nfp.actual / 1000) <= 0.5;
okc = m & ~isnan(ub) & ~isnan(nfp.raw);
excl = okc & ~(nfp.rdate >= cfg.covid(1) & nfp.rdate <= cfg.covid(2));
c_all = corrcoef(ub(okc), nfp.raw(okc));
c_ex  = corrcoef(ub(excl), nfp.raw(excl));
fprintf(['      validation 1997-2026: first-release change = Bloomberg actual in %d/%d (%.1f%%);\n' ...
         '      corr(statistical, Bloomberg payroll surprise) = %.3f (N=%d), excl. Mar-Dec 2020 = %.3f (N=%d)\n'], ...
    sum(same), sum(has_act), 100 * sum(same) / sum(has_act), c_all(1, 2), sum(okc), c_ex(1, 2), sum(excl));
rs_write_csv(fullfile(cfg.out_dir, 'payroll_validation.csv'), ...
    {'n_matched_releases', 'n_with_actual', 'n_identical', 'share_identical', 'corr_all', 'n_corr', ...
     'corr_excl_covid', 'n_corr_excl_covid'}, ...
    {sum(m), sum(has_act), sum(same), sum(same) / sum(has_act), c_all(1, 2), sum(okc), c_ex(1, 2), sum(excl)});
rows = cell(numel(FR.y), 7);
for t = 1:numel(FR.y)
    rows(t, :) = {datestr(FR.period(t), 'yyyy-mm-dd'), datestr(FR.release(t), 'yyyy-mm-dd'), ...
                  FR.y(t), FR.yhat(t), FR.u(t), FR.nobs_ar(t), double(use_stat(t))};
end
rs_write_csv(fullfile(cfg.out_dir, 'payroll_first_release_ar3.csv'), ...
    {'period', 'release', 'first_release_change_k', 'ar3_forecast_k', 'surprise_k', 'ar3_nobs', 'used_in_S1'}, rows(2:end, :));
rs_write_csv(fullfile(cfg.out_dir, 'data_issues.csv'), {'indicator', 'ticker', 'date', 'issue'}, issues);
for q = 1:size(issues, 1)
    if isempty(strfind(issues{q, 4}, 'missing'))
        fprintf('      data issue: %s %s %s: %s\n', issues{q, :});
    end
end

SUR.BB = BB;
SUR.FR = FR;
SUR.first_bbg_nfp = first_bbg_nfp;
SUR.sd_stat = sd_stat;
SUR.validation = struct('n_identical', sum(same), 'n_with_actual', sum(has_act), ...
    'corr_all', c_all(1, 2), 'corr_excl_covid', c_ex(1, 2), 'n_corr', sum(okc));
SUR.issues = issues;
end

% =========================================================================
function FR = first_release_payrolls(A)
%   First-release change for month t = first-released level(t) minus the
%   level of t-1 valid on that release date (includes the revision of t-1
%   published together with t, i.e. the headline number).
P = unique(A.period);
n = numel(P);
FR.period  = P;
FR.release = NaN(n, 1);
FR.y       = NaN(n, 1);
months = {'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'};
[~, mm] = datevec(P);
FR.month = months(mm)';
for t = 1:n
    rows_t = find(A.period == P(t));
    [r, j] = min(A.rt_start(rows_t));
    FR.release(t) = r;
    if t > 1
        rows_p = find(A.period == P(t - 1) & A.rt_start <= r & A.rt_end >= r);
        if ~isempty(rows_p)
            FR.y(t) = A.value(rows_t(j)) - A.value(rows_p(1));
        end
    end
end
end

% =========================================================================
function FR = ar3_surprise(FR, cfg)
%   y_s = c + phi1*y_{s-1} + phi2*y_{s-2} + phi3*y_{s-3} + e, estimated by
%   OLS on the last cfg.ar_window months released strictly before release t
%   (fewer at the start: the ALFRED file begins in 1980 and its vintages are
%   sparse before Dec-1983, when the earliest vintage stands in for the first
%   release). Forecast uses the first-release values of the three lags.
y = FR.y;
n = numel(y);
okrow = false(n, 1);
for s = 4:n
    okrow(s) = all(~isnan(y(s - 3:s)));
end
FR.yhat = NaN(n, 1);
FR.nobs_ar = zeros(n, 1);
for t = 4:n
    if FR.release(t) < datenum(1985, 1, 1), continue; end
    rows = find(okrow & FR.release < FR.release(t));
    if numel(rows) > cfg.ar_window
        rows = rows(end - cfg.ar_window + 1:end);
    end
    FR.nobs_ar(t) = numel(rows);
    if numel(rows) < cfg.ar_min_obs || any(isnan(y(t - 3:t - 1))), continue; end
    Xm = [ones(numel(rows), 1), y(rows - 1), y(rows - 2), y(rows - 3)];
    bcoef = Xm \ y(rows);
    FR.yhat(t) = [1, y(t - 1), y(t - 2), y(t - 3)] * bcoef;
end
FR.u = FR.y - FR.yhat;
end

% =========================================================================
function [x, v] = place_on_days(cal, rdate, rtime, val, ok)
%   Put each release on the first common trading day >= its release day
%   (next day if released at/after the 16:00 close); sum within a day.
x = zeros(numel(cal), 1);
v = false(numel(cal), 1);
for r = 1:numel(rdate)
    d = rdate(r) + (rtime(r) >= 16);
    j = find(cal >= d, 1, 'first');
    if isempty(j), continue; end
    x(j) = x(j) + val(r);
    v(j) = v(j) | ok(r);
end
end
