function blk = rs_random_blocks(dates, t0, months)
%RS_RANDOM_BLOCKS  Consecutive blocks of MONTHS calendar months starting at
%   the first month of the sample (paper Table IV: "we split the sample every
%   three and six months"). blk = 1, 2, ... for every observation.
[y, m] = datevec(dates);
[y0, m0] = datevec(t0);
blk = floor(((y - y0) * 12 + (m - m0)) / months) + 1;
end
