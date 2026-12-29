function h = boxWhisker(ax, x, data, width, color)
%BOXWHISKER  Box (median, quartiles) with whiskers at the 5th and 95th percentile.
%
%   h = plots.boxWhisker(ax, x, data, width, color)
%
%   x : horizontal position, data : vector of samples, h : patch (for legends)
%   (BOXCHART cannot place its whiskers at percentiles.)

q  = prctile(data(:), [5 25 50 75 95]);
xl = x - width/2;   xr = x + width/2;   cap = width/4;
thin = {'Color','k', 'LineWidth',0.6, 'HandleVisibility','off'};

plot(ax, [x x], q(1:2), thin{:});                         % whiskers
plot(ax, [x x], q(4:5), thin{:});
plot(ax, x + cap*[-1 1], q([1 1]), thin{:});              % caps
plot(ax, x + cap*[-1 1], q([5 5]), thin{:});
h = patch(ax, [xl xr xr xl], q([2 2 4 4]), color, 'EdgeColor','k', 'LineWidth',0.6);
plot(ax, [xl xr], q([3 3]), 'Color','k', 'LineWidth',1.3, 'HandleVisibility','off');
end
