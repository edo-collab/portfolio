function rs_style_axes(ax)
%RS_STYLE_AXES  Thin grey axes, light grid, no box.
C = rs_palette();
set(ax, 'Color', 'w', 'Box', 'off', 'XColor', C.ink2, 'YColor', C.ink2, 'FontSize', 9, ...
        'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on', 'Layer', 'bottom');
try
    set(ax, 'GridColor', C.grid, 'GridAlpha', 1);   % MATLAB R2014b+
catch
end
end
