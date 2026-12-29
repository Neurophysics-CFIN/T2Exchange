%% Pulse-sequence schematic (fig:pulse)
% Timing definitions for narrow pulses, and the two survival factors at mid-echo.
% No computation.
%
% Output: figs/Figure-1.pdf

clear
teal = [24 90 115]/255;   rust = [165 76 24]/255;   gray = [0.5 0.5 0.5];

% Horizontal positions (arbitrary units) of the events
x0 = 0;   xTau = 0.327;   xMid = 0.5;   xEnd = 0.673;   xTe = 1;

[fig, t] = plots.paperFig("Pulse sequence", [16 4.8], [1 1]);
ax = nexttile(t);
axis(ax, [-0.08 1.06 -1.45 1.25]);   axis(ax, 'off')
txt = @(x, y, s, varargin) text(ax, x, y, s, 'HorizontalAlignment','center', varargin{:});

%% q^2(t): constant between the two narrow pulses
patch(ax, [xTau xEnd xEnd xTau], [0 0 0.75 0.75], teal, 'FaceAlpha',0.08, 'EdgeColor','none')
plot(ax, [xMid xMid], [0 0.75], '--', 'Color',gray, 'LineWidth',0.6)
drawArrow(ax, [-0.01 1.04], 0, gray, 0.7)                                       % time axis
plot(ax, [x0 xTau xTau xEnd xEnd xTe], [0 0 0.75 0.75 0 0], 'Color',teal, 'LineWidth',2)
txt(xMid, 0.4, 'diffusion encoding', 'BackgroundColor',[0.932 0.949 0.956], 'Margin',1)
txt(-0.045, 0.42, '$q^2(t)$', 'Color',teal, 'FontSize',11)
txt(1.052, 0, '$t$')

%% Durations and time points
intervals = [x0 xTau; xTau xEnd; xEnd xTe];
names     = {'$\tau$', '$\Delta$', '$\tau$'};
for i = 1:3
    drawArrow(ax, intervals(i,:), 1.02, 'k', 0.6)
    drawArrow(ax, flip(intervals(i,:)), 1.02, 'k', 0.6)
    txt(mean(intervals(i,:)), 1.02, names{i}, 'BackgroundColor','w', 'Margin',2)
end
ticks  = [x0 xTau xMid xEnd xTe];
labels = {'0', '$\tau$', '$t_m$', '$\tau+\Delta$', '$t_e$'};
for i = 1:5
    plot(ax, ticks([i i]), [-0.04 0.04], 'k', 'LineWidth',0.75)
    txt(ticks(i), -0.22, labels{i})
end

%% Survival before and after mid-echo
txt(x0,   -0.55, 'Excitation', 'HorizontalAlignment','left')
txt(xMid, -0.55, 'Compartment $n$', 'Color',teal)
txt(xTe,  -0.55, 'Echo', 'HorizontalAlignment','right')
drawArrow(ax, [x0 xMid-0.008], -0.85, teal, 1.5)
drawArrow(ax, [xMid+0.008 xTe], -0.85, rust, 1.5)
plot(ax, xMid, -0.85, 'o', 'Color',teal, 'MarkerFaceColor',teal)
txt((x0+xMid)/2,  -1.2, '$[e^{t_m\mathbf{M}}\mathbf{f}]_n=f_n a_n(t_m)$', 'Color',teal, 'FontSize',10)
txt((xMid+xTe)/2, -1.2, '$[\mathbf{1}^T e^{t_m\mathbf{M}}]_n=a_n(t_m)$',  'Color',rust, 'FontSize',10)

plots.saveFig(fig, 'Figure-1')

%% Local function
function drawArrow(ax, x, y, color, width)
% Horizontal arrow from x(1) to x(2) at height y, with a filled head
headLength = 0.013;   headHalfHeight = 0.045;
direction  = sign(x(2) - x(1));
plot(ax, [x(1) x(2)-direction*headLength], [y y], 'Color',color, 'LineWidth',width)
patch(ax, x(2) - direction*headLength*[0 1 1], y + headHalfHeight*[0 1 -1], color, 'EdgeColor','none')
end
