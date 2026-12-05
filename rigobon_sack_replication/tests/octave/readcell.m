function C = readcell(file, varargin)
% TEST-ONLY shim: emulates MATLAB's readcell with Octave's xlsread (io package).
% Dates come back as Excel serial numbers (handled by rs_cell2datenum).
pkg load io
sheet = 1;
for k = 1:2:numel(varargin)
  if strcmpi(varargin{k}, 'Sheet'), sheet = varargin{k+1}; end
end
[~, ~, C] = xlsread(file, sheet);
end
