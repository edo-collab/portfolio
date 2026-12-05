%% run_all.m  -  Replication of Rigobon & Sack (2003, QJE)
%  "Measuring the Reaction of Monetary Policy to the Stock Market"
%
%  Master script: sets every choice in ONE place (struct cfg) and runs the
%  numbered steps in order. Each step is a function with explicit inputs and
%  outputs, so it can be read, run and defended on its own.
%
%     s01_load_and_align_data   raw files -> daily common-day panels
%     s02_macro_surprises       Bloomberg + statistical payroll surprises
%     s03_reduced_form_var      reduced form, residuals, Table I
%     s04_regimes               volatility regimes, Table II
%     s05_estimate_beta         beta from eq. (7) + GMM (point estimates)
%     s06_bootstrap             asymptotic bootstrap, Table III, Figs IV-V
%     s07_robustness            Section V checks (+ two extra checks)
%     s08_extension             updated data 1985-2026, subsamples, rolling
%     s09_make_tables_figures   figures, comparison with the paper, logs
%
%  Base MATLAB only (no toolboxes). Tested logic: python_check/ (same
%  algorithms) and GNU Octave 8.4 (same .m files). Expected run time with
%  cfg.nboot = cfg.nboot_rolling = 1000: roughly 10-25 minutes, most of it in
%  the 280 rolling-window bootstraps (set cfg.nboot_rolling = 200 to cut it).
%
%  All outputs go to ./output (CSV tables, PNG figures, choices_log.txt,
%  run_log.txt).

clear; clc; close all;

%% 0. Paths -------------------------------------------------------------------
cfg.root     = fileparts(mfilename('fullpath'));     % folder of this file
cfg.code_dir = fullfile(cfg.root, 'code');
cfg.data_dir = fullfile(cfg.root, 'data');
cfg.out_dir  = fullfile(cfg.root, 'output');
addpath(cfg.code_dir, fullfile(cfg.code_dir, 'functions'));
if ~exist(cfg.data_dir, 'dir')
    error('run_all:data', ['Folder "data" not found next to run_all.m (%s).\n' ...
        'Unzip the code into the RS2003_Replication folder that contains data/.'], cfg.root);
end
if ~exist(cfg.out_dir, 'dir'), mkdir(cfg.out_dir); end
logfile = fullfile(cfg.out_dir, 'run_log.txt');
if exist(logfile, 'file'), delete(logfile); end
diary(logfile);                                       % copy of everything printed

%% 1. Every methodological choice (see choices_log.txt for the reasons) -------
cfg.seed          = 12345;   % rng(12345) before EVERY bootstrap (common random numbers)
cfg.nboot         = 1000;    % bootstrap draws (paper: 1000)
cfg.nboot_rolling = 1000;    % draws per rolling window (lower it to save time)
cfg.nlags         = 5;       % lags of i and s in the VAR (paper p. 643)
cfg.roll_window   = 30;      % rolling-variance window, observations (paper: 30-day)
cfg.roll_window_weekly     = 6;   % weekly data: 6 weeks = same span as 30 trading days
cfg.roll_window_weekly_alt = 30;  % weekly sensitivity: 30 observations
cfg.thr_k         = 1;       % high variance: rolling variance > mean + k*SD (paper: 1)
cfg.min_regime_obs = 40;     % warn if a regime has fewer observations
cfg.min_regime_use = 3;      % a regime with < 3 obs cannot give a 2x2 covariance
cfg.repl_start    = datenum(1985, 3, 1);    % paper sample: March 1985 ...
cfg.repl_end      = datenum(1999, 12, 31);  % ... to December 1999
cfg.ind_names     = {'NAPM', 'NFPAY', 'CPI', 'PPI', 'RETL', 'GDP'};  % order of Table I
cfg.ind_tickers   = {{'NAPMPMI Index'}, {'NFP TCH Index'}, {'CPUPXCHG Index'}, ...
                     {'PXFECHNG Index', 'FDIDSGMO Index'}, ...
                     {'RTSDCHNG Index', 'RSTAMOM Index'}, {'GDP CQOQ Index'}};
cfg.sd_excl_covid = true;    % v2: standardise surprises with the SD excluding Mar-Dec 2020 (COVID outliers)
cfg.covid         = [datenum(2020, 3, 1), datenum(2020, 12, 31)];
cfg.ar_window     = 120;     % statistical payroll surprise: AR(3) on the last 120 months
cfg.ar_min_obs    = 24;      % ... and at least 24 months
cfg.crash_days    = [datenum(1987, 10, 19), datenum(1987, 10, 20)];  % extra robustness
cfg.zlb_level     = 0.25;    % DFF <= 0.25%: zero-lower-bound day (descriptive only)
cfg.ext_samples   = { ...
    'Full 1985-2026', datenum(1985, 3, 1), datenum(2026, 11, 30);
    '1985-1999',      datenum(1985, 3, 1), datenum(1999, 12, 31);
    '2000-2008',      datenum(2000, 1, 1), datenum(2008, 12, 31);
    '2009-2015',      datenum(2009, 1, 1), datenum(2015, 12, 31);
    '2016-2026',      datenum(2016, 1, 1), datenum(2026, 11, 30)};   % v2: one post-ZLB-exit period
% v2 robustness: alternative start dates of the replication sample (role of the 1987 crash)
cfg.alt_starts    = [datenum(1988, 1, 1), datenum(1989, 2, 1)];
% v2 robustness: subsamples by MONETARY-POLICY REGIME (ZLB day = DFF <= cfg.zlb_level).
%   mode 'all' = every day in [t0,t1]; 'zlb' = only ZLB days; 'nonzlb' = only non-ZLB days
cfg.policy_samples = { ...
    'Pre-ZLB 2000-Nov 2008',            datenum(2000, 1, 1),  datenum(2008, 11, 30), 'all';
    'ZLB days (Dec 2008-2015, 2020-22)', datenum(2008, 12, 1), datenum(2022, 12, 31), 'zlb';
    'Post-ZLB 2016-2026 excl. ZLB days', datenum(2016, 1, 1),  datenum(2026, 11, 30), 'nonzlb'};
cfg.rates         = {'DTB3', 'DGS2'};
cfg.specs         = {'S0', 'S1'};
cfg.rolling_years = 7;       % rolling-window length
cfg.rolling_step  = 6;       % months between window starts
cfg.run_rolling   = true;
cfg.make_figures  = true;
% fminsearch: tight tolerances because beta is ~0.02 and the GMM objective ~1e-6
cfg.fmin = optimset('TolX', 1e-10, 'TolFun', 1e-15, 'MaxIter', 20000, ...
                    'MaxFunEvals', 40000, 'Display', 'off');

fprintf('Rigobon & Sack (2003) replication  -  %s\n', datestr(now));
fprintf('nboot = %d, nboot_rolling = %d, sd_excl_covid = %d\n\n', ...
        cfg.nboot, cfg.nboot_rolling, cfg.sd_excl_covid);
t_start = tic;

%% 2. Steps ----------------------------------------------------------------------
DATA = s01_load_and_align_data(cfg);
SUR  = s02_macro_surprises(DATA, cfg);
REP  = s03_reduced_form_var(DATA, SUR, cfg);
REP  = s04_regimes(REP, cfg);
REP  = s05_estimate_beta(REP, cfg);
REP  = s06_bootstrap(REP, cfg);
ROB  = s07_robustness(DATA, SUR, REP, cfg);
EXT  = s08_extension(DATA, SUR, cfg);
s09_make_tables_figures(DATA, SUR, REP, ROB, EXT, cfg);

fprintf('\nDone in %.1f minutes. Outputs in %s\n', toc(t_start) / 60, cfg.out_dir);
save(fullfile(cfg.out_dir, 'results.mat'), 'cfg', 'SUR', 'REP', 'ROB', 'EXT', '-v7');
diary off;
