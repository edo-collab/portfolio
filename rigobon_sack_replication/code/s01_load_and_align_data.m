function DATA = s01_load_and_align_data(cfg)
%S01_LOAD_AND_ALIGN_DATA  Read every raw file once and build the daily panels.
%
%   For each interest rate r (DTB3 = 3-month T-bill, DGS2 = 2-year Treasury):
%     common days = days on which BOTH the rate and the S&P 500 close exist
%     i_t = r_t - r_{t-1}                (percentage points)
%     s_t = 100 * (log P_t - log P_{t-1}) (percent)
%   where t-1 is the PREVIOUS COMMON DAY (spec 4.1). WHY: a change must be
%   measured between two days on which both markets traded; on a bond-market
%   holiday (DTB3 empty) the stock return of the next day therefore spans two
%   trading days, exactly as the T-bill change does.
%   DFF (daily incl. weekends) is kept on the common days only; it is used
%   only to flag zero-lower-bound days (DFF <= 0.25%) and in a figure.
%
%   Also reads (raw, unprocessed) the Bloomberg calendar and the ALFRED
%   payroll vintages; all processing of those happens in s02.
%   The other macro_free files (CPILFESL, WPSFD4131, RETAIL, RSAFS,
%   GACDFSA066MSFRBPHI, GDPC1) are current-vintage data without release
%   dates; per the spec they are optional and are NOT used (choices_log).

fprintf('[s01] Loading and aligning data ...\n');
f = @(varargin) fullfile(cfg.data_dir, varargin{:});

sp  = rs_read_fred_csv(f('rates_stocks', 'SP500_1985_2026.csv'), 1);  % SP500_Close
dff = rs_read_fred_csv(f('rates_stocks', 'DFF.csv'), 1);
for r = 1:numel(cfg.rates)
    name = cfg.rates{r};
    rr = rs_read_fred_csv(f('rates_stocks', [name, '.csv']), 1);
    D = align_daily(rr, sp, dff);
    D.name = name;
    DATA.(name) = D;
    inrep = D.date >= cfg.repl_start & D.date <= cfg.repl_end;
    fprintf('      %s & S&P500: %d common days (%s to %s); %d in 1985:3-1999:12\n', ...
        name, numel(D.date), datestr(D.date(1), 'yyyy-mm-dd'), ...
        datestr(D.date(end), 'yyyy-mm-dd'), sum(inrep));
end

DATA.bbg    = read_bloomberg(f('bloomberg', '1996-2026_ECO.xlsx'));
DATA.alfred = read_alfred(f('macro_free', 'PAYEMS_ALFRED_vintages.xlsx'));
fprintf('      Bloomberg calendar: %d rows; ALFRED payroll vintages: %d rows\n', ...
    numel(DATA.bbg.datetime), numel(DATA.alfred.period));
end

% -------------------------------------------------------------------------
function D = align_daily(rr, sp, dff)
okr = ~isnan(rr.value);
oks = ~isnan(sp.value);
dr = rr.date(okr);  vr = rr.value(okr);
ds = sp.date(oks);  vs = sp.value(oks);
[D.date, ia, ib] = intersect(dr, ds);       % sorted common days
D.level = vr(ia);
D.price = vs(ib);
D.i = [NaN; diff(D.level)];                  % pp, between consecutive common days
D.s = [NaN; 100 * diff(log(D.price))];       % percent
[tf, loc] = ismember(D.date, dff.date);
D.dff = NaN(size(D.date));
D.dff(tf) = dff.value(loc(tf));
end

% -------------------------------------------------------------------------
function B = read_bloomberg(file)
%   One row per release. Columns used: Data/Ora (release date-time, ET),
%   Periodo (reference period), Sond(Mdn) (survey median), Eff (actual as
%   first released), Ticker. "--" = missing -> NaN.
C = readcell(file, 'Sheet', 1);
expected = {'Data/Ora', 'Dato', 'Periodo', 'Sond(Mdn)', 'Eff', 'Prec', 'Rivisti', ...
            'Freq.', 'Ticker', 'Dev std', '# Stim.', 'Data'};
[H, data] = split_header(C, 'Ticker', expected);
col = @(nm) find(strcmp(H, nm), 1);
B.datetime = rs_cell2datenum(data(:, col('Data/Ora')));
B.ticker   = rs_cell2str(data(:, col('Ticker')));
B.period   = rs_cell2str(data(:, col('Periodo')));
B.survey   = rs_cell2num(data(:, col('Sond(Mdn)')));
B.actual   = rs_cell2num(data(:, col('Eff')));
keep = ~isnan(B.datetime);
B.datetime = B.datetime(keep);  B.ticker = B.ticker(keep);  B.period = B.period(keep);
B.survey = B.survey(keep);      B.actual = B.actual(keep);
end

% -------------------------------------------------------------------------
function A = read_alfred(file)
%   ALFRED "Observations by Real-Time Period": one row per (month, vintage
%   interval) with the PAYEMS level (thousands) valid in that interval.
C = readcell(file, 'Sheet', 'Obs. By Real-Time Period');
expected = {'period_start_date', 'PAYEMS', 'realtime_start_date', 'realtime_end_date'};
[H, data] = split_header(C, 'period_start_date', expected);
col = @(nm) find(strcmp(H, nm), 1);
A.period   = rs_cell2datenum(data(:, col('period_start_date')));
A.value    = rs_cell2num(data(:, col('PAYEMS')));
A.rt_start = rs_cell2datenum(data(:, col('realtime_start_date')));
A.rt_end   = rs_cell2datenum(data(:, col('realtime_end_date')));
A.rt_end(isnan(A.rt_end)) = Inf;             % empty end date = still current
keep = ~isnan(A.period) & ~isnan(A.value);
A.period = floor(A.period(keep));  A.value = A.value(keep);
A.rt_start = floor(A.rt_start(keep));  A.rt_end = A.rt_end(keep);
end

% -------------------------------------------------------------------------
function [H, data] = split_header(C, key, expected)
%   Find the header row (the one containing KEY) among the first rows; if the
%   reader already dropped it, fall back to the documented column order.
H = {};
for h = 1:min(10, size(C, 1))
    row = rs_cell2str(C(h, :));
    if any(strcmp(row, key))
        H = row;
        data = C(h + 1:end, :);
        break
    end
end
if isempty(H)
    warning('s01:header', 'Header row not found; using the documented column order.');
    H = expected;
    data = C;
end
end
