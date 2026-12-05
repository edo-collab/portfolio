function [W, Xw, Vw] = rs_weekly_data(D, X, V)
%RS_WEEKLY_DATA  Weekly panel from the daily common days (paper Table VI).
%   Week = Saturday..Friday; the weekly observation is the LAST common
%   trading day of the week (usually Friday). Weekly i = change of the rate
%   between consecutive week-ends; weekly s = 100*log change of the S&P 500.
%   Weekly surprises = sum of the daily surprises released during the week.
wk   = floor((D.date - datenum(1985, 1, 5)) / 7);    % 5-Jan-1985 is a Saturday
last = [wk(2:end) ~= wk(1:end - 1); true];
W.date  = D.date(last);
W.level = D.level(last);
W.price = D.price(last);
W.i = [NaN; diff(W.level)];
W.s = [NaN; 100 * diff(log(W.price))];
W.dff = D.dff(last);
[~, pos] = ismember(wk, wk(last));                   % week index of every day
Xw = zeros(numel(W.date), size(X, 2));
Vw = false(numel(W.date), size(X, 2));
for c = 1:size(X, 2)
    Xw(:, c) = accumarray(pos, X(:, c), [numel(W.date), 1]);
    Vw(:, c) = accumarray(pos, double(V(:, c)), [numel(W.date), 1]) > 0;
end
end
