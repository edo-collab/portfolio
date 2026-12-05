function rs_save_figure(fig, file)
%RS_SAVE_FIGURE  Write a figure to PNG (150 dpi) and close it.
set(fig, 'Color', 'w');
print(fig, file, '-dpng', '-r150');
close(fig);
end
