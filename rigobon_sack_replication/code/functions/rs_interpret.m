function I = rs_interpret(beta)
%RS_INTERPRET  Paper Section IV translation of beta into policy terms:
%   a 5% rise in the S&P 500 moves the 3-month bill by 5*beta pp (x100 = bp);
%   only 3/4 of an expected fed-funds change shows up in the bill on impact
%   (next FOMC meeting ~3 weeks away), so the expected fed funds rate moves
%   by 4/3 of that; dividing by 25 bp gives the change in the probability of
%   a 25 bp move. Paper: 0.0214 -> 10.7 bp -> 14.3 bp -> 57%.
I.bp_tbill    = 5 * beta * 100;
I.bp_fedfunds = I.bp_tbill * 4 / 3;
I.prob_25bp   = I.bp_fedfunds / 25;
end
