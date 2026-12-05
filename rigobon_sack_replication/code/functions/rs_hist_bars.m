function [counts, centers] = rs_hist_bars(x, edges, color)
%RS_HIST_BARS  Histogram without toolboxes: counts of x in [edges(k), edges(k+1))
%   drawn as touching bars (the paper draws frequency polygons; bars carry
%   the same information). Returns relative frequencies.
x = x(~isnan(x));
nb = numel(edges) - 1;
counts = zeros(nb, 1);
k = floor((x - edges(1)) / (edges(2) - edges(1))) + 1;
k = k(k >= 1 & k <= nb);
for j = 1:numel(k)
    counts(k(j)) = counts(k(j)) + 1;
end
counts = counts / max(numel(x), 1);
centers = (edges(1:end - 1) + edges(2:end)) / 2;
bar(centers, counts, 1, 'FaceColor', color, 'EdgeColor', 'w', 'LineWidth', 0.25);
end
