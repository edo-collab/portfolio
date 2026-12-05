function C = rs_palette()
%RS_PALETTE  Colours used in every figure (colour-blind-safe categorical
%   order, recessive grid and axes). Light tints are used instead of
%   transparency so the figures look the same in every renderer.
C.blue   = [37 125 224] / 255;     % series 1 / regime 1
C.orange = [244 114 48] / 255;     % series 2 / regime 2
C.aqua   = [0 184 148] / 255;      % series 3 / regime 3
C.yellow = [242 166 0] / 255;      % series 4 / regime 4
C.ink    = [25 25 25] / 255;       % titles
C.ink2   = [102 102 102] / 255;    % axes, labels, reference lines
C.grid   = [231 231 231] / 255;
C.shade  = [242 242 242] / 255;    % background shading (replication window, ZLB)
C.tint   = @(c, a) 1 - a * (1 - c);  % light tint of colour c (a = 0..1)
C.regime = [C.blue; C.orange; C.aqua; C.yellow];
end
