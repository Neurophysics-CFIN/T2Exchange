function h = refLine(ax, y, style)
%REFLINE  Thin horizontal reference line, e.g. at the true value.
%
%   h = plots.refLine(ax, y, style)      style : line style (default '-')
%
%   The line is left out of the legend and drawn behind the data.

if nargin < 3, style = '-'; end
c = plots.colors();
h = yline(ax, y, style, 'Color',c.gray, 'LineWidth',0.6, 'Alpha',1, 'HandleVisibility','off');
if isprop(h, 'Layer'), h.Layer = 'bottom'; end
end
