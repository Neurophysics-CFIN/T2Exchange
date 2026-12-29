%% Regime diagram of the two-compartment closed forms (fig:regimes)
% Shows, in the plane of R_KM*te and dG*te, where the limiting expressions for
% the ratio rho = a1/a2 of the mid-echo survival weights (eq:rhomain) hold, and
% where the simulated cases of experiments 1, 5 and 6 lie.
%
%   slow exchange  : ln(rho)  = -dG*te/2     (eq:slow)
%   long echo time : rho      = rho*         (rho no longer depends on te)
%   fast exchange  : ln(rho*) = -dG/R_KM     (eq:fast), a part of the long-echo area
%
% An area is shaded where its expression gives ln(rho) to within the relative
% tolerance tol. For a fixed tissue, |ln(rho)| first grows as dG*te/2 and then
% saturates at |ln(rho*)|; the dashed line is where the two are equal.
% Compartment 1 is the faster-relaxing one, so dG = 1/T2_1 - 1/T2_2 > 0.
% Closed forms only (km.twoComp), no simulation.
%
% Output: figs/fig7_regimes.pdf (fig:regimes)

clear
col = plots.colors();

%% Parameters of the map
f1  = 1/2;                              % fraction of the faster-relaxing compartment
tol = 0.1;                              % relative tolerance on ln(rho)
x   = logspace(-2, 2, 600);             % R_KM*te
y   = logspace(-1, log10(15), 500);     % dG*te

%% Simulated cases: x = R_KM*te, y = dG*te, and their own fraction f1
% Experiment 1: three exchange rates times three T2 of compartment 1, te = 100 ms
[R1, T21] = ndgrid([2 5 10]*1e-3, [60 40 30]);
exp1.x  = R1(:)'*100;
exp1.y  = (1./T21(:)' - 1/80)*100;
exp1.f1 = 1/2;

% Experiment 5: cortex at te = 54 ms. The extracellular space (T2 = 74 ms) relaxes
% faster than the neurites (116 ms); neurite fraction 0.35
prot    = protocol.cortex();
te5     = max(prot.te);
exp5.x  = te5./[30 10];                 % exchange times 30 and 10 ms
exp5.y  = (1/74 - 1/116)*te5*[1 1];
exp5.f1 = 1 - 0.35;

% Experiment 6: white matter. The extra-axonal space (T2 = 60 ms) relaxes faster
% than the axons (90 ms); intra-axonal fraction 0.45. Each exchange rate is shown
% from the shortest to the longest echo time of the diffusion-weighted shells
prot    = protocol.whiteMatter();
te6     = [min(prot.te) max(prot.te)];
R6      = [1 4 10]'*1e-3;
exp6.x  = R6*te6;                       % rows: exchange rates, columns: echo times
exp6.y  = repmat((1/60 - 1/90)*te6, numel(R6), 1);
exp6.f1 = 1 - 0.45;

%% Regimes on the grid, and crossover line
[X, Y] = meshgrid(x, y);
r = regimeMasks(X, Y, f1, tol);

% Crossover dG*te/2 = -ln(rho*). rho* depends on R_KM/dG only, so the line is
% traced by varying this ratio
ratio  = logspace(-4, 3, 500);                      % R_KM/dG
cInf   = km.twoComp(ratio, f1, 1, Inf);             % te = Inf gives rho*
yCross = -2*log(cInf.rho);
xCross = ratio.*yCross;

%% Printed summary
fprintf('Extent of the areas for small dG*te (f1 = %.2f, tolerance %.0f %%)\n', f1, 100*tol)
slowEnd  = fzero(@(x) (x/2)/(1 - exp(-x/2)) - (1 + tol), 4*tol);
fprintf('  slow exchange up to    R_KM*te = %.2f   (grid: %.2f)\n', slowEnd, max(x(r.slow(1,:))))
fprintf('  long echo time from    R_KM*te = %.2f   (grid: %.2f)\n', 2*log(1 + 1/tol), min(x(r.longEcho(1,:))))

fprintf('Regime of each simulated case, with its own fractions\n')
printRegimes('Experiment 1', exp1, tol)
printRegimes('Experiment 5', exp5, tol)
printRegimes('Experiment 6', exp6, tol)

%% Figure
[fig, t] = plots.paperFig("Regime diagram", [12 9.5], [1 1]);
ax = nexttile(t);
set(ax, 'XScale','log', 'YScale','log', 'Box','on', 'Layer','top')

tint = @(color, a) a*color + (1 - a);               % lighter version of a colour
fillRegion(ax, x, y, r.slow,     tint(col.blue,   0.22))
fillRegion(ax, x, y, r.longEcho, tint(col.orange, 0.16))
fillRegion(ax, x, y, r.fast,     tint(col.orange, 0.42))   % on top: part of the long-echo area

plot(ax, xCross, yCross, '--', 'Color',0.3*[1 1 1], 'LineWidth',0.9, ...
    'DisplayName','crossover, $\Delta\Gamma\,t_e/2=-\ln\rho^*$')
plot(ax, exp1.x, exp1.y, 'o', 'Color','k', 'MarkerFaceColor','w', 'LineWidth',0.9, ...
    'DisplayName','cases 1--9')
plot(ax, exp5.x, exp5.y, 's', 'Color',col.blue, 'MarkerFaceColor',col.blue, 'MarkerSize',5.5, ...
    'DisplayName','cortex, $t_{\mathrm{ex}}=30$, 10 ms')
h = plot(ax, exp6.x', exp6.y', '-', 'Color',col.green, 'LineWidth',2);
h(1).DisplayName = 'white matter, $R_{\mathrm{KM}}=1$, 4, 10 s$^{-1}$';
set(h(2:end), 'HandleVisibility','off')

label = @(x, y, lines, varargin) text(ax, x, y, lines, 'HorizontalAlignment','center', ...
    'FontSize',10, varargin{:});
label(0.04, 3.6,  {'slow exchange', '$\ln\rho\approx-\Delta\Gamma\,t_e/2$'})
label(11,   8.2,  {'long echo time', '$\rho\approx\rho^*$'})
label(25,   0.55, {'fast exchange', '$\ln\rho^*\approx-\Delta\Gamma/R_{\mathrm{KM}}$'})
label(0.87, 0.15, {'inter-', 'mediate'}, 'Color',col.gray, 'FontSize',9)

xlim(ax, [0.01 100]);   xticks(ax, 10.^(-2:2));        xticklabels(ax, {'0.01','0.1','1','10','100'})
ylim(ax, [0.1 15]);     yticks(ax, [0.1 0.3 1 3 10]);  yticklabels(ax, {'0.1','0.3','1','3','10'})
xlabel(ax, '$R_{\mathrm{KM}}\,t_e$')
ylabel(ax, '$\Delta\Gamma\,t_e$')
lg = legend(ax, 'NumColumns',2);
lg.Layout.Tile = 'south';

plots.saveFig(fig, 'fig7_regimes')

%% Local functions
function r = regimeMasks(x, y, f1, tol)
% Where each limiting expression gives ln(rho) to within the relative tolerance tol.
%   x = R_KM*te, y = dG*te (arrays of the same size), f1 : fraction of compartment 1
%   r.slow, r.longEcho, r.fast : logical arrays of the size of x
c     = km.twoComp(x, f1, y, 1);        % only the products with te matter, so te = 1
cInf  = km.twoComp(x, f1, y, Inf);      % te = Inf gives rho*
lnRho = log(c.rho);
within = @(approximation) abs(lnRho - approximation) < tol*abs(lnRho);

r.slow     = within(-y/2);
r.longEcho = within(log(cInf.rho));
r.fast     = within(-y./x);
end

function printRegimes(name, cases, tol)
% Print the regime of every case of one experiment
r = regimeMasks(cases.x, cases.y, cases.f1, tol);
regime = repmat("intermediate", size(cases.x));
regime(r.slow) = "slow";   regime(r.longEcho) = "long echo time";   regime(r.fast) = "fast";
for i = 1:numel(cases.x)
    fprintf('  %s   R_KM*te = %5.2f   dG*te = %4.2f   %s\n', name, cases.x(i), cases.y(i), regime(i))
end
end

function fillRegion(ax, x, y, mask, color)
% Fill the area of the log-log axes where mask is true.
%   x, y : grid vectors, mask(iy,ix) : logical
% The mask is framed with zeros so that its contour at 0.5 consists of closed
% loops, each of which is drawn as a patch. Contours are found in log10 coordinates.
lx = log10(x(:))';   dx = lx(2) - lx(1);
ly = log10(y(:));    dy = ly(2) - ly(1);
framed = zeros(numel(ly) + 2, numel(lx) + 2);
framed(2:end-1, 2:end-1) = mask;
C = contourc([lx(1)-dx, lx, lx(end)+dx], [ly(1)-dy; ly; ly(end)+dy], framed, [0.5 0.5]);

k = 1;
while k < size(C, 2)
    n = C(2, k);                                    % number of points of this loop
    patch(ax, 10.^C(1, k+(1:n)), 10.^C(2, k+(1:n)), color, 'EdgeColor','none', ...
        'HandleVisibility','off')
    k = k + n + 1;
end
end
