function panelTitle(ax, letter, str)
%PANELTITLE  Bold panel letter and left-aligned title above an axes.
%
%   plots.panelTitle(ax, letter, str)      str may be empty

ax.TitleHorizontalAlignment = 'left';
title(ax, sprintf('\\textbf{%s}\\quad %s', letter, str), 'FontWeight','normal');
end
