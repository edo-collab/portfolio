function s09_make_tables_figures(DATA, SUR, REP, ROB, EXT, cfg)
%S09_MAKE_TABLES_FIGURES  Figures, the replica-vs-paper summary table, the
%   paper benchmark table and choices_log.txt.
%   Figures (output/*.png):
%     fig_III_rolling_correlation   6-month rolling corr(di, s) + rolling SD of s (paper Fig. III)
%     fig_regime_timeline_S0/S1     rolling variances, thresholds and regimes
%     fig_IV_beta_distributions_*   bootstrap distributions, regimes 1,2,3 and 1,2,4 (paper Fig. IV)
%     fig_V_overid_test_*           beta(1,2,3) - beta(1,2,4) (paper Fig. V)
%     fig_rolling_beta_S0/S1        rolling 7-year beta with 5-95% bands
%     fig_extension_beta            beta by subsample, DTB3 vs DGS2
%     fig_rates_zlb                 rate levels and zero-lower-bound periods

fprintf('[s09] Tables, figures and logs ...\n');
PB = rs_paper_benchmark();
write_paper_benchmark(PB, cfg);
write_summary(REP, ROB, PB, cfg);
if cfg.make_figures
    fig_rolling_correlation(DATA, cfg);
    for q = 1:numel(cfg.specs)
        spec = cfg.specs{q};
        fig_regime_timeline(REP.(spec), spec, cfg);
        fig_beta_distributions(REP.(spec), spec, cfg);
        fig_overid(REP.(spec), spec, cfg);
        if cfg.run_rolling
            fig_rolling_beta(EXT.rolling, spec, cfg);
        end
    end
    fig_extension(EXT, cfg);
    fig_rates(DATA, cfg);
end
write_choices_log(DATA, SUR, REP, ROB, EXT, cfg);
end

% =====================================================================
function write_paper_benchmark(PB, cfg)
rows = cell(0, 4);
for j = 1:numel(PB.table1_vars)
    rows(end + 1, :) = {'Table I', PB.table1_vars{j}, 'impact_1sd_bp', PB.table1_impact(j)}; %#ok<AGROW>
    rows(end + 1, :) = {'Table I', PB.table1_vars{j}, 't_stat', PB.table1_t(j)}; %#ok<AGROW>
end
fn = fieldnames(PB.table1_stats);
for j = 1:numel(fn)
    rows(end + 1, :) = {'Table I', 'header', fn{j}, PB.table1_stats.(fn{j})}; %#ok<AGROW>
end
lab = {'var_rate', 'var_stock', 'covariance', 'freq_pct'};
for r = 1:4
    for c = 1:4
        rows(end + 1, :) = {'Table II', sprintf('regime %d', r), lab{c}, PB.table2(r, c)}; %#ok<AGROW>
    end
end
sub = {'1,2,3', '1,2,4', '1,3,4', '2,3,4', 'All'};
st = {'mean', 'sd', 'median', 'mass_below_zero'};
for r = 1:4
    for c = 1:5
        rows(end + 1, :) = {'Table III', sub{c}, st{r}, PB.table3(r, c)}; %#ok<AGROW>
    end
end
rows(end + 1, :) = {'Figure V', '123 minus 124', 'share_below_zero', PB.fig5_share_negative};
rows(end + 1, :) = {'Section IV', 'interpretation', 'bp_tbill', PB.interp.bp_tbill};
rows(end + 1, :) = {'Section IV', 'interpretation', 'bp_fedfunds', PB.interp.bp_fedfunds};
rows(end + 1, :) = {'Section IV', 'interpretation', 'prob_25bp', PB.interp.prob_25bp};
tabs = {'Table IV', 'random 3-month', PB.table4_3m; 'Table IV', 'random 6-month', PB.table4_6m; ...
        'Table V', '0.5 SD', PB.table5_05; 'Table V', '2 SD', PB.table5_2; ...
        'Table VI', 'weekly 1 SD', PB.table6_1; 'Table VI', 'weekly 0.5 SD', PB.table6_05};
for t = 1:size(tabs, 1)
    for r = 1:4
        rows(end + 1, :) = {tabs{t, 1}, tabs{t, 2}, st{r}, tabs{t, 3}(r)}; %#ok<AGROW>
    end
end
rows(end + 1, :) = {'Table VI', 'weekly 0.5 SD', 'prob_25bp', PB.weekly_prob_25bp};
rs_write_csv(fullfile(cfg.out_dir, 'paper_benchmark.csv'), {'table', 'row', 'statistic', 'paper_value'}, rows);
end

% =====================================================================
function write_summary(REP, ROB, PB, cfg)
%   One table with the headline numbers of the replication next to the paper.
rows = cell(0, 5);
add = @(r, item, s0, s1, p) [r; {item, s0, s1, p, ''}];
for q = 1:2
    T = REP.(cfg.specs{q}).T1;
    sp(q) = T.t_ols(end); spc(q) = T.impact_bp(end); %#ok<AGROW>
    jn = find(strcmp(T.names, 'NFPAY'), 1);
    if isempty(jn), nfp(q) = NaN; else, nfp(q) = T.impact_bp(jn); end %#ok<AGROW>
end
rows = add(rows, 'Table I: N', REP.S0.T1.N, REP.S1.T1.N, PB.table1_stats.N);
rows = add(rows, 'Table I: S&P500 impact of 1 SD (bp)', spc(1), spc(2), PB.table1_impact(end));
rows = add(rows, 'Table I: S&P500 t-stat', sp(1), sp(2), PB.table1_t(end));
rows = add(rows, 'Table I: NFPAY impact of 1 SD (bp)', nfp(1), nfp(2), PB.table1_impact(2));
for j = 1:4
    ncl = [sum(REP.S0.nn), sum(REP.S1.nn)];
    rows = add(rows, sprintf('Table II: regime %d frequency (%%)', j), 100 * REP.S0.nn(j) / ncl(1), ...
               100 * REP.S1.nn(j) / ncl(2), PB.table2(j, 4));
end
for j = 1:4
    rows = add(rows, sprintf('Table II: regime %d cov(v_i, v_s)', j), REP.S0.Om(j, 2), REP.S1.Om(j, 2), PB.table2(j, 3));
end
nm = {'1,2,3', '1,2,4', '1,3,4', '2,3,4', 'All'};
for s = 1:5
    rows = add(rows, sprintf('Table III {%s}: point estimate', nm{s}), REP.S0.E.beta(s), REP.S1.E.beta(s), NaN);
    rows = add(rows, sprintf('Table III {%s}: bootstrap mean', nm{s}), REP.S0.stats(s).mean, REP.S1.stats(s).mean, PB.table3(1, s));
    rows = add(rows, sprintf('Table III {%s}: bootstrap SD', nm{s}), REP.S0.stats(s).sd, REP.S1.stats(s).sd, PB.table3(2, s));
    rows = add(rows, sprintf('Table III {%s}: mass below zero', nm{s}), REP.S0.stats(s).mass_below_zero, ...
               REP.S1.stats(s).mass_below_zero, PB.table3(4, s));
    rows = add(rows, sprintf('CHECK paper Table II -> our estimator {%s}', nm{s}), REP.paper_input.E.beta(s), ...
               REP.paper_input.E.beta(s), PB.table3(1, s));
end
rows = add(rows, 'Figure V: share beta123 - beta124 < 0', REP.S0.overid_share, REP.S1.overid_share, PB.fig5_share_negative);
I0 = rs_interpret(REP.S0.E.beta(1));  I1 = rs_interpret(REP.S1.E.beta(1));
rows = add(rows, '5% S&P rise -> T-bill (bp), {1,2,3}', I0.bp_tbill, I1.bp_tbill, PB.interp.bp_tbill);
rows = add(rows, '5% S&P rise -> exp. fed funds (bp), {1,2,3}', I0.bp_fedfunds, I1.bp_fedfunds, PB.interp.bp_fedfunds);
rows = add(rows, '5% S&P rise -> prob. of 25bp move, {1,2,3}', I0.prob_25bp, I1.prob_25bp, PB.interp.prob_25bp);
% robustness rows (GMM "All", bootstrap mean) straight from s07
R = ROB.summary;
for r = 1:size(R, 1)
    if strcmp(R{r, 2}, 'S0')
        r1 = find(strcmp(R(:, 1), R{r, 1}) & strcmp(R(:, 2), 'S1'), 1);
        rows = add(rows, ['Robustness, boot mean (All): ', R{r, 1}], R{r, 16}, R{r1, 16}, R{r, 21});
    end
end
rows(:, 5) = {''};
rs_write_csv(fullfile(cfg.out_dir, 'summary_vs_paper.csv'), {'item', 'replica_S0', 'replica_S1', 'paper', 'note'}, rows);
end

% =====================================================================
function fig_rolling_correlation(DATA, cfg)
C = rs_palette();
win = 126;                                     % six months of trading days
fig = rs_new_figure(900, 620);
ax1 = subplot(2, 1, 1); hold on;
cols = {C.blue, C.orange};
h = zeros(1, 2);
for r = 1:2
    D = DATA.(cfg.rates{r});
    n = numel(D.date);
    rc = NaN(n, 1);
    for t = win + 1:n
        c = corrcoef(D.i(t - win + 1:t), D.s(t - win + 1:t));
        rc(t) = c(1, 2);
    end
    if r == 1
        yl = [-1, 1];
        patch([cfg.repl_start cfg.repl_end cfg.repl_end cfg.repl_start], [yl(1) yl(1) yl(2) yl(2)], ...
              C.shade, 'EdgeColor', 'none');
        plot([D.date(1), D.date(end)], [0 0], '-', 'Color', C.ink2, 'LineWidth', 0.75);
    end
    h(r) = plot(D.date, rc, '-', 'Color', cols{r}, 'LineWidth', 1.1);
end
ylim([-1 1]); xlim([DATA.DTB3.date(1), DATA.DTB3.date(end)]);
datetick('x', 'yyyy', 'keeplimits');
rs_style_axes(ax1);
legend(h, {'3-month T-bill change vs S&P 500 return', '2-year yield change vs S&P 500 return'}, ...
       'Location', 'southwest');
legend('boxoff');
title('Six-month rolling correlation of daily rate changes and S&P 500 returns (shaded: paper sample)', ...
      'Color', C.ink, 'FontWeight', 'normal');
ax2 = subplot(2, 1, 2); hold on;
D = DATA.DTB3;
n = numel(D.date);
rsd = NaN(n, 1);
for t = win + 1:n
    rsd(t) = std(D.s(t - win + 1:t));
end
yl = [0, max(rsd) * 1.05];
patch([cfg.repl_start cfg.repl_end cfg.repl_end cfg.repl_start], [yl(1) yl(1) yl(2) yl(2)], ...
      C.shade, 'EdgeColor', 'none');
plot(D.date, rsd, '-', 'Color', C.ink, 'LineWidth', 1.1);
ylim(yl); xlim([D.date(1), D.date(end)]);
datetick('x', 'yyyy', 'keeplimits');
rs_style_axes(ax2);
ylabel('percent', 'Color', C.ink2);
title('Six-month rolling standard deviation of daily S&P 500 returns', 'Color', C.ink, 'FontWeight', 'normal');
rs_save_figure(fig, fullfile(cfg.out_dir, 'fig_III_rolling_correlation.png'));
end

% =====================================================================
function fig_regime_timeline(M, spec, cfg)
C = rs_palette();
d = M.P.date;
fig = rs_new_figure(900, 720);
ax1 = subplot(3, 1, 1); hold on;
plot(d, M.rvi, '-', 'Color', C.blue, 'LineWidth', 1);
plot([d(1) d(end)], [M.thr_i M.thr_i], '--', 'Color', C.ink2, 'LineWidth', 1);
set(ax1, 'YScale', 'log'); xlim([d(1) d(end)]); datetick('x', 'yyyy', 'keeplimits'); rs_style_axes(ax1);
title(sprintf('30-day rolling variance of interest-rate residuals (dashed: mean + %g SD) - %s', cfg.thr_k, spec), ...
      'Color', C.ink, 'FontWeight', 'normal');
ax2 = subplot(3, 1, 2); hold on;
plot(d, M.rvs, '-', 'Color', C.orange, 'LineWidth', 1);
plot([d(1) d(end)], [M.thr_s M.thr_s], '--', 'Color', C.ink2, 'LineWidth', 1);
set(ax2, 'YScale', 'log'); xlim([d(1) d(end)]); datetick('x', 'yyyy', 'keeplimits'); rs_style_axes(ax2);
title('30-day rolling variance of stock-market residuals (dashed: threshold)', 'Color', C.ink, 'FontWeight', 'normal');
ax3 = subplot(3, 1, 3); hold on;
% one row per regime, labelled directly on the axis (no legend needed)
lab = {'1 both low', '2 stock high', '3 both high', '4 rate high'};
for r = 1:4
    on = M.reg == r;
    starts = find(on & [true; ~on(1:end - 1)]);
    stops = find(on & [~on(2:end); true]);
    for k = 1:numel(starts)
        x0 = d(starts(k));
        x1 = d(stops(k)) + 1;
        patch([x0 x1 x1 x0], [r - 0.35, r - 0.35, r + 0.35, r + 0.35], C.regime(r, :), 'EdgeColor', 'none');
    end
end
xlim([d(1) d(end)]); ylim([0.5 4.5]); datetick('x', 'yyyy', 'keeplimits'); rs_style_axes(ax3);
set(ax3, 'YTick', 1:4, 'YTickLabel', lab, 'YDir', 'reverse');
title(sprintf('Regime of each day (n = %d / %d / %d / %d)', M.nn), 'Color', C.ink, 'FontWeight', 'normal');
rs_save_figure(fig, fullfile(cfg.out_dir, ['fig_regime_timeline_', spec, '.png']));
end

% =====================================================================
function fig_beta_distributions(M, spec, cfg)
C = rs_palette();
fig = rs_new_figure(800, 650);
titles = {'Using regimes 1, 2 and 3', 'Using regimes 1, 2 and 4'};
x_all = M.BT.draws(:, 1:2);
lo = min(-0.01, rs_prctile(x_all(:), 0.5));
hi = max(0.05, rs_prctile(x_all(:), 99.5));
edges = linspace(lo, hi, 61);
for s = 1:2
    ax = subplot(2, 1, s); hold on;
    x = M.BT.draws(:, s);
    counts = rs_hist_bars(x, edges, C.blue);
    ytop = max([counts; 0.01]) * 1.12;          % fixed limits: bars never clipped
    plot([0 0], [0 ytop], '-', 'Color', C.ink2, 'LineWidth', 1);
    plot([M.E.beta(s) M.E.beta(s)], [0 ytop], '-', 'Color', C.orange, 'LineWidth', 1.5);
    xlim([lo hi]); ylim([0 ytop]); rs_style_axes(ax);
    nout = sum(x < lo | x > hi);
    title(sprintf('%s (%s): point %.4f, mean %.4f, SD %.4f, mass below 0 %.1f%%%s', titles{s}, spec, ...
        M.E.beta(s), M.stats(s).mean, M.stats(s).sd, 100 * M.stats(s).mass_below_zero, ...
        outside_note(nout)), 'Color', C.ink, 'FontWeight', 'normal');
    ylabel('share of draws', 'Color', C.ink2);
end
xlabel('\beta (pp change in the T-bill rate per 1% rise in the S&P 500); orange line = point estimate', 'Color', C.ink2);
rs_save_figure(fig, fullfile(cfg.out_dir, ['fig_IV_beta_distributions_', spec, '.png']));
end

function s = outside_note(nout)
if nout > 0, s = sprintf(' (draws outside the axis: %d)', nout); else, s = ''; end
end

% =====================================================================
function fig_overid(M, spec, cfg)
C = rs_palette();
d = M.BT.draws(:, 1) - M.BT.draws(:, 2);
d = d(~isnan(d));
lo = rs_prctile(d, 0.5);  hi = rs_prctile(d, 99.5);
m = max(abs([lo hi]));
edges = linspace(-m, m, 61);
fig = rs_new_figure(800, 400);
ax = axes(); hold on;
counts = rs_hist_bars(d, edges, C.blue);
ytop = max([counts; 0.01]) * 1.12;
plot([0 0], [0 ytop], '-', 'Color', C.ink2, 'LineWidth', 1);
xlim([-m m]); ylim([0 ytop]); rs_style_axes(ax);
title(sprintf(['Test of overidentifying restrictions (%s): \\beta(1,2,3) - \\beta(1,2,4); ' ...
    '%.1f%% of draws below zero (paper 61.8%%)'], spec, 100 * mean(d < 0)), 'Color', C.ink, 'FontWeight', 'normal');
xlabel('difference between the two estimates', 'Color', C.ink2);
ylabel('share of draws', 'Color', C.ink2);
rs_save_figure(fig, fullfile(cfg.out_dir, ['fig_V_overid_test_', spec, '.png']));
end

% =====================================================================
function fig_rolling_beta(roll, spec, cfg)
C = rs_palette();
fig = rs_new_figure(900, 650);
for r = 1:2
    rate = cfg.rates{r};
    sel = strcmp(roll(:, 1), rate) & strcmp(roll(:, 2), spec);
    x = cell2mat(roll(sel, 20));
    b = cell2mat(roll(sel, 13));
    lo = cell2mat(roll(sel, 14));
    hi = cell2mat(roll(sel, 15));
    warn = ~cellfun(@isempty, roll(sel, 19));
    ax = subplot(2, 1, r); hold on;
    ok = ~isnan(lo) & ~isnan(hi);
    xx = x(ok);
    patch([xx; flipud(xx)], [lo(ok); flipud(hi(ok))], C.tint(C.blue, 0.25), 'EdgeColor', 'none');
    plot([x(1) - 400, x(end) + 400], [0 0], '-', 'Color', C.ink2, 'LineWidth', 0.75);
    plot(x, b, '-', 'Color', C.blue, 'LineWidth', 1.5);
    plot(x(warn), b(warn), 'o', 'MarkerSize', 4, 'MarkerEdgeColor', C.ink2, 'MarkerFaceColor', 'w');
    xlim([x(1) - 400, x(end) + 400]); datetick('x', 'yyyy', 'keeplimits'); rs_style_axes(ax);
    if strcmp(rate, 'DTB3'), nmr = '3-month T-bill'; else, nmr = '2-year Treasury yield'; end
    title(sprintf('Rolling 7-year \\beta (all regimes, GMM), %s, %s: 5-95%% bootstrap band; circles = a regime < %d obs', ...
        nmr, spec, cfg.min_regime_obs), 'Color', C.ink, 'FontWeight', 'normal');
    ylabel('\beta', 'Color', C.ink2);
end
xlabel('window midpoint', 'Color', C.ink2);
rs_save_figure(fig, fullfile(cfg.out_dir, ['fig_rolling_beta_', spec, '.png']));
end

% =====================================================================
function fig_extension(EXT, cfg)
C = rs_palette();
T = EXT.table;
labs = cfg.ext_samples(:, 1);
fig = rs_new_figure(900, 650);
for q = 1:2
    spec = cfg.specs{q};
    ax = subplot(2, 1, q); hold on;
    cols = {C.blue, C.orange};
    h = zeros(1, 2);
    for r = 1:2
        rate = cfg.rates{r};
        off = (r - 1.5) * 0.18;
        for smp = 1:numel(labs)
            row = find(strcmp(T(:, 1), labs{smp}) & strcmp(T(:, 2), rate) & strcmp(T(:, 3), spec), 1);
            b = T{row, 19};  lo = T{row, 23};  hi = T{row, 24};
            if ~isnan(lo)
                plot([smp + off, smp + off], [lo, hi], '-', 'Color', cols{r}, 'LineWidth', 1.5);
            end
            hh = plot(smp + off, b, 'o', 'MarkerSize', 6, 'MarkerFaceColor', cols{r}, 'MarkerEdgeColor', 'w');
            if smp == 1, h(r) = hh; end
        end
    end
    plot([0.5, numel(labs) + 0.5], [0 0], '-', 'Color', C.ink2, 'LineWidth', 0.75);
    set(ax, 'XTick', 1:numel(labs), 'XTickLabel', labs);
    xlim([0.5, numel(labs) + 0.5]); rs_style_axes(ax);
    ylabel('\beta (all regimes, GMM)', 'Color', C.ink2);
    title(sprintf('Reaction of rates to the S&P 500 by sample, %s: point estimate and 5-95%% bootstrap interval', spec), ...
          'Color', C.ink, 'FontWeight', 'normal');
    legend(h, {'3-month T-bill (DTB3)', '2-year yield (DGS2)'}, 'Location', 'northeast');
    legend('boxoff');
end
rs_save_figure(fig, fullfile(cfg.out_dir, 'fig_extension_beta.png'));
end

% =====================================================================
function fig_rates(DATA, cfg)
C = rs_palette();
D3 = DATA.DTB3;  D2 = DATA.DGS2;
% the daily effective fed funds rate has settlement-day spikes before 2008:
% plot its 21-day trailing average; ZLB days are still defined on daily DFF
ff = NaN(size(D3.dff));
for t = 21:numel(ff)
    ff(t) = mean(D3.dff(t - 20:t));
end
fig = rs_new_figure(900, 420);
ax = axes(); hold on;
z = D3.dff <= cfg.zlb_level;
starts = find(z & [true; ~z(1:end - 1)]);
stops = find(z & [~z(2:end); true]);
yl = [min([D3.level; D2.level; 0]) - 0.5, max([D3.level; D2.level; ff]) + 0.5];
for k = 1:numel(starts)
    patch([D3.date(starts(k)) D3.date(stops(k)) D3.date(stops(k)) D3.date(starts(k))], ...
          [yl(1) yl(1) yl(2) yl(2)], C.shade, 'EdgeColor', 'none');
end
h1 = plot(D3.date, ff, '-', 'Color', C.aqua, 'LineWidth', 1);
h2 = plot(D3.date, D3.level, '-', 'Color', C.blue, 'LineWidth', 1.2);
h3 = plot(D2.date, D2.level, '-', 'Color', C.orange, 'LineWidth', 1.2);
ylim(yl); xlim([D3.date(1), D3.date(end)]); datetick('x', 'yyyy', 'keeplimits'); rs_style_axes(ax);
ylabel('percent', 'Color', C.ink2);
legend([h2 h3 h1], {'3-month T-bill', '2-year Treasury', 'effective fed funds (21-day average)'}, ...
       'Location', 'northeast');
legend('boxoff');
title(sprintf('Interest-rate levels; shaded: zero lower bound (daily fed funds <= %.2f%%)', cfg.zlb_level), ...
      'Color', C.ink, 'FontWeight', 'normal');
rs_save_figure(fig, fullfile(cfg.out_dir, 'fig_rates_zlb.png'));
end

% =====================================================================
function write_choices_log(DATA, SUR, REP, ROB, EXT, cfg)
f = fopen(fullfile(cfg.out_dir, 'choices_log.txt'), 'w');
p = @(varargin) fprintf(f, varargin{:});
p('CHOICES LOG - replication of Rigobon & Sack (2003, QJE)\n');
p('Generated %s by run_all.m. Every choice where the paper or the specification is\n', datestr(now));
p('ambiguous, or where the data forced a decision. Numbers refer to this run.\n\n');

p('A. DATA AND SAMPLE\n');
p('A1. Common days = days with both the rate (DTB3 or DGS2) and the S&P 500 close; i_t and s_t\n');
p('    are changes between consecutive COMMON days (spec 4.1). DTB3: %d common days.\n', numel(DATA.DTB3.date));
p('A2. Replication sample = common days from 1-Mar-1985 to 31-Dec-1999: N = %d (paper Table I\n', REP.S0.T1.N);
p('    reports N = 2733, which we cannot reproduce with any start date in 1985; see D3).\n');
p('A3. The 5 lags use observations before the sample start as initial conditions, so the sample\n');
p('    starts on the first trading day of March 1985 (paper: "sample runs from March 1985").\n');
p('A4. S&P 500 = price index close (SP500_Close), as the paper uses the daily return on the index.\n');
p('A5. DFF is used only to flag zero-lower-bound days (DFF <= %.2f%%) and in fig_rates_zlb.\n', cfg.zlb_level);
p('A6. Units: i in percentage points, s in percent, so beta is pp per 1%% S&P move (paper Table II).\n');
p('A7. The optional macro_free files (CPILFESL, WPSFD4131, RETAIL, RSAFS, GACDFSA066MSFRBPHI, GDPC1)\n');
p('    are current-vintage data without release dates and are not used (spec 4.2).\n\n');

p('B. MACRO SURPRISES (S1)\n');
p('B1. Bloomberg surprise = Eff - Sond(Mdn), divided by its full-sample SD per indicator (all valid\n');
p('    releases in the file). sd_excl_covid = %d. With the literal rule the payroll SD is %.0f;\n', ...
  cfg.sd_excl_covid, SUR.BB.NFPAY.sd);
nfp = SUR.BB.NFPAY;
ex = nfp.ok & ~(nfp.rdate >= cfg.covid(1) & nfp.rdate <= cfg.covid(2));
p('    excluding Mar-Dec 2020 it would be %.0f. Because S1 splices statistical (pre-1997) and\n', std(nfp.raw(ex)));
p('    Bloomberg payroll surprises into ONE regressor, the literal rule shrinks 1997-99 surprises\n');
p('    relative to 1985-96 ones; set cfg.sd_excl_covid = true to change it.\n');
p('B2. PPI (PXFECHNG until Jan-2014, FDIDSGMO after) and retail sales (RTSDCHNG until May-2001,\n');
p('    RSTAMOM after) are spliced; one SD per indicator over the spliced series.\n');
p('B3. GDP = advance estimate only (Periodo ending in "A"; the single 1996 row is labelled "P" and has\n');
p('    no survey, so it is zero).\n');
p('B4. Data issues (output/data_issues.csv): duplicate rows dropped; a monthly release whose\n');
p('    reference month equals its release month is treated as mis-dated and dropped; missing\n');
p('    survey or actual -> 0. Two releases of the same indicator on one day are summed. List:\n');
for q = 1:size(SUR.issues, 1)
    p('      %s | %s | %s | %s\n', SUR.issues{q, :});
end
p('B5. Timing: all six releases are at 08:30 or 10:00 ET, before the close -> same trading day; a\n');
p('    release on a non-common day moves to the next common day (rule for releases after 16:00:\n');
p('    next day; never triggered).\n');
p('B6. Bloomberg payrolls and core CPI start in Jan-1997, not Nov-1996: the statistical payroll\n');
p('    surprise is used for every payroll release before %s; core CPI Nov/Dec-1996 are zero.\n', ...
  datestr(SUR.first_bbg_nfp, 'dd-mmm-yyyy'));
p('B7. Statistical payroll surprise: first-release change from ALFRED minus an AR(3) forecast\n');
p('    (constant + 3 lags) estimated by OLS on the last %d first-release changes released strictly\n', cfg.ar_window);
p('    before the current release (at least %d). ALFRED starts in 1980 and its vintages are sparse\n', cfg.ar_min_obs);
p('    before Dec-1983 (the earliest vintage stands in for the first release), so the window\n');
i0 = find(SUR.FR.release >= cfg.repl_start, 1);
i120 = find(SUR.FR.nobs_ar >= cfg.ar_window, 1);
p('    expands from %d months (Mar-1985) to 120 (from %s). The forecast uses first-release\n', ...
  SUR.FR.nobs_ar(i0), datestr(SUR.FR.release(i120), 'mmm-yyyy'));
p('    values of the lags. Standardised by its SD over the releases where it is used (%.1f thousand).\n', SUR.sd_stat);
p('    Validation 1997-2026: first-release change = Bloomberg actual in %d of %d releases;\n', ...
  SUR.validation.n_identical, SUR.validation.n_with_actual);
p('    corr(statistical, Bloomberg surprise) = %.3f (%.3f excluding Mar-Dec 2020).\n', ...
  SUR.validation.corr_all, SUR.validation.corr_excl_covid);
p('B8. Before Nov-1996 the other five releases are zero (no reliable release dates; spec 4.2).\n');
p('B9. Table I "impact of a 1-SD change" = 100 x coefficient x in-sample SD of the regressor\n');
p('    (release days with a valid surprise), so it does not depend on the scaling in B1.\n');
p('B10. In S1 an indicator with no release in a sample (all zeros) is dropped from that sample.\n\n');

p('C. ESTIMATION\n');
p('C1. Reduced form and Table I by OLS (backslash). Table I t-stats: OLS as in the paper; White\n');
p('    (HC0) t-stats also reported because the errors are heteroskedastic by construction.\n');
p('C2. Rolling variance: %d observations, TRAILING window (main; uses past data only), sample\n', cfg.roll_window);
p('    variance with divisor n-1. Centred window (t-15..t+14) as robustness. The first %d days of a\n', cfg.roll_window - 1);
p('    sample have no full window and are not classified.\n');
p('C3. High variance = rolling variance > mean + %g SD of the rolling variance, both computed over\n', cfg.thr_k);
p('    the classified days of the estimation sample (re-computed in every sample and window).\n');
p('C4. Regime covariance = sample covariance (demeaned, divisor n-1) of the residuals.\n');
p('C5. Quadratic (7): both roots reported; beta = root with the SMALLER absolute value, the other\n');
p('    root is 1/theta (Appendix 1, footnote 23). theta from eq. (9). If a = 0 the equation is\n');
p('    linear. Complex roots: flagged, beta = NaN, excluded from the bootstrap statistics (the\n');
p('    number of such draws is reported in Table III).\n');
p('C6. "All" regimes: GMM with identity weight, moments g_j = dOm12 - b*dOm22 - t*(dOm11 - b*dOm12)\n');
p('    for j = 2,3,4 relative to regime 1, minimised by fminsearch (TolX 1e-10, TolFun 1e-15) from\n');
p('    the {1,2,3} estimate (if complex: first subset with real roots). A regime with fewer than\n');
p('    %d observations (or a non-positive-definite covariance) cannot be used; the GMM then uses\n', cfg.min_regime_use);
p('    the remaining regimes if at least three, including regime 1, are left (flagged).\n');
p('C7. Bootstrap (paper p. 654): for each regime, n_j draws from N(0, Omega_hat_j) via randn*chol,\n');
p('    sample covariance, re-estimation; %d draws; the SAME draws feed every subset and the GMM.\n', cfg.nboot);
p('    rng(%d,''twister'') is reset at the start of every bootstrap, so each bootstrap is\n', cfg.seed);
p('    reproducible on its own and S0/S1 share the same random numbers. GMM start in each draw =\n');
p('    that draw''s {1,2,3} estimate.\n');
p('C8. Overidentification test: share of draws with beta(1,2,3) - beta(1,2,4) < 0 (paper Fig. V);\n');
p('    two-sided p = 2 x min(share, 1 - share). All 10 pairs in overid_tests_*.csv.\n');
p('C9. Interpretation (paper p. 656): 5 x beta x 100 bp on the bill, x 4/3 for the expected fed funds\n');
p('    rate, / 25 for the probability of a 25 bp move; computed for the T-bill only.\n\n');

p('D. ROBUSTNESS AND DISCREPANCIES WITH THE PAPER\n');
p('D1. No common shock: with z = 0 the structural shocks are uncorrelated in every regime; for\n');
p('    regimes 1 and j this gives a quadratic with roots beta and 1/alpha (exactly identified with\n');
p('    two regimes, Rigobon 2003). Root = the one implying alpha < 0 (stocks fall when rates rise);\n');
p('    if both or neither do, the smaller |root| (flagged). The smaller-|root| rule is not used\n');
p('    here because 1/alpha is itself small (alpha is about -5 to -20): with the paper''s Table II\n');
p('    it would select 1/alpha for regimes {1,3}. Also reported: dCov/dVar(s), the estimator that\n');
p('    additionally imposes homoskedastic policy shocks.\n');
p('D2. Random 3-/6-month regimes (Table IV) are ambiguous in the paper; reported two ways:\n');
p('    A. each block is a regime (GMM on all blocks, moments relative to the cross-block mean);\n');
p('    B. blocks assigned at random to four regimes with rng(%d,''twister'') and rand.\n', cfg.seed);
p('D3. Weekly data: weeks Saturday-Friday, last common day of the week, surprises summed within the\n');
p('    week; rolling window %d weeks (same calendar span as 30 trading days; main) and %d weeks.\n', ...
  cfg.roll_window_weekly, cfg.roll_window_weekly_alt);
p('D4. EXTRA (not in the spec): T-bill in levels, as implied by the paper''s Table I (R2 = 0.99);\n');
p('    our levels version gives R2 = %.4f and SD(dep. var) = %.3f (paper 0.99, 1.43), beta_all %.4f.\n', ...
  ROB.S0.levels.T1.R2, ROB.S0.levels.T1.sd_dep, ROB.S0.levels.E.beta(5));
p('D5. EXTRA: excluding 19-20 Oct 1987 flips the Table I S&P coefficient to %.5f (t = %.2f;\n', ...
  ROB.S0.nocrash.T1.coef(end), ROB.S0.nocrash.T1.t_ols(end));
p('    paper t = -1.90) and brings the regime frequencies to %.1f/%.1f/%.1f/%.1f%% (paper 90.2/3.1/2.6/4.1).\n', ...
  100 * ROB.S0.nocrash.nn / sum(ROB.S0.nocrash.nn));
p('D6. The paper''s own Table II plugged into eq. (7) gives beta = %.4f (1,2,3), %.4f (1,2,4),\n', ...
  REP.paper_input.E.beta(1), REP.paper_input.E.beta(2));
p('    %.4f (1,3,4), %.4f (2,3,4), %.4f (GMM), versus reported bootstrap means 0.0214, 0.0211,\n', ...
  REP.paper_input.E.beta(3), REP.paper_input.E.beta(4), REP.paper_input.E.beta(5));
p('    0.0273, 0.1402, 0.0210: the published Table II is not exactly the input of Table III, so\n');
p('    third-decimal agreement is not attainable even in principle.\n\n');

p('E. EXTENSION\n');
p('E1. Samples: full 1985:3 to the last common day (%s) and the five subsamples of the spec;\n', ...
  datestr(DATA.DTB3.date(end), 'dd-mmm-yyyy'));
p('    each with DTB3 and DGS2, S0 and S1; reduced form, regimes and bootstrap re-done in-sample.\n');
p('E2. Rolling windows: 7 years, start moved every 6 months from Mar-1985; only complete windows\n');
p('    (end <= last data day); %d draws per window; plotted at the window midpoint with the 5th and\n', cfg.nboot_rolling);
p('    95th percentiles of the bootstrap distribution of the GMM beta.\n');
p('E3. A warning is printed and stored whenever a regime has fewer than %d observations.\n', cfg.min_regime_obs);
p('E4. v2: the post-2015 period is ONE subsample (2016-2026). The earlier split 2016-2019 /\n');
p('    2020-2026 left too few high-variance days (T-bill regime 3: 10 obs in 2016-19; DGS2 regime 3:\n');
p('    0 obs in 2020-26). Robustness (extension_policy_split.csv): subsamples by monetary-policy\n');
p('    regime, ZLB day = DFF <= %.2f%%: pre-ZLB 2000-Nov 2008; all ZLB days Dec 2008-2022; non-ZLB days\n', cfg.zlb_level);
p('    2016-2026. Pieces are non-contiguous: lags are previous common days and the 30-day rolling\n');
p('    windows run across the few junctions (negligible).\n');
p('E5. v2: standardisation of the Bloomberg surprises with the SD excluding Mar-Dec 2020\n');
p('    (cfg.sd_excl_covid = %d), so that the COVID payroll outliers do not shrink all other surprises.\n', cfg.sd_excl_covid);
p('E6. v2 robustness (robustness_summary.csv, "EXTRA: start ..."): replication sample started in\n');
p('    Jan-1988 and Feb-1989 (~2,731 days, close to the paper''s N = 2,733) to show the weight of the\n');
p('    October 1987 crash period in beta.\n\n');

p('F. SOFTWARE\n');
p('F1. Base MATLAB only: backslash (OLS), randn + chol (draws), fminsearch (GMM), own percentile\n');
p('    function (rs_prctile, same definition as prctile), readcell/textscan for input.\n');
p('F2. python_check/rs_replication_check.py repeats every step (same algorithms, a line-by-line port\n');
p('    of fminsearch); deterministic results agree to rounding, bootstrap results up to Monte Carlo\n');
p('    noise (different random-number streams).\n');
fclose(f);
end
