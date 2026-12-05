function fig = rs_new_figure(w, h)
%RS_NEW_FIGURE  Invisible white figure of w x h pixels (printed to PNG).
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 w h], ...
             'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');
try
    theme(fig, 'light');   % v2: MATLAB R2025a+ follows the (dark) desktop theme otherwise
catch
end
end
