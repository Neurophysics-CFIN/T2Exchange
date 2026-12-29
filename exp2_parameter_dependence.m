%% Experiment 2: two compartments, parameter dependence
% Evaluates the closed forms (km.twoComp) for the ratio of apparent to true
% exchange rate and for the effective fraction p1.
%
% Output: figs/fig1_bias.pdf (fig:bias)

clear
col = plots.colors();

%% Parameters
% Only the dimensionless products RKM*te and dG*te matter, so te is set to 1 below
RKMte  = logspace(-2, 2, 400);
dGte   = 100*(1./[60 40 30] - 1/80);        % T21 = 60, 40, 30 ms; T22 = 80 ms; te = 100 ms
f1List = [0.2 0.35 0.5 0.65 0.8];           % fraction of the faster-relaxing compartment (B)
kList  = [0 0.3 1 3 10];                    % R_KM/dG (D)

% Numerical values from Table 1 of Jensen (2026); rows: T21 = 60, 40, 30 ms
jensenR    = [2 5 10];                      % true rate (1/s)
jensenRapp = [2.04 5.09 10.14; 2.36 5.78 11.22; 3.04 7.02 13.41];

[fig, t] = plots.paperFig("Parameter dependence", [16 11], [2 2]);

%% A: rate ratio for equal fractions, three relaxation contrasts
axA = nexttile(t);
colors3 = [col.blue; col.orange; col.green];
for i = 1:3
    c = km.twoComp(RKMte, 0.5, dGte(i), 1);
    semilogx(axA, RKMte, c.ratio, 'Color',colors3(i,:))
    semilogx(axA, jensenR*0.1, jensenRapp(i,:)./jensenR, 'o', ...    % R*te = R (1/s) * 0.1 s
        'Color',colors3(i,:), 'MarkerFaceColor','w', 'LineWidth',0.9)
    text(axA, 0.011, c.ratio(1)+0.015, sprintf('$\\Delta\\Gamma\\,t_e=%.2f$', dGte(i)), ...
        'Color',colors3(i,:), 'VerticalAlignment','bottom')
end
plots.refLine(axA, 1);
text(axA, 90, 1.42, {'circles:','Jensen (2026)'}, 'Color',col.gray, 'HorizontalAlignment','right')
ylabel(axA, 'apparent / true rate');   ylim(axA, [0.97 1.72])
plots.panelTitle(axA, 'A', 'Equal fractions')

%% B: rate ratio for unequal fractions, dG*te = 1.25
axB = nexttile(t);
oranges = plots.shades(col.orange, numel(f1List));
for i = 1:numel(f1List)
    c = km.twoComp(RKMte, f1List(i), dGte(2), 1);
    semilogx(axB, RKMte, c.ratio, 'Color',oranges(i,:))
    text(axB, 0.011, c.ratio(1)+0.012, sprintf('$f_1=%g$', f1List(i)), ...
        'Color',oranges(i,:), 'VerticalAlignment','bottom')
    if f1List(i) == 0.65
        fprintf('Values quoted in the text for f1 = 0.65\n')
        util.checkValue('ratio in the slow-exchange limit', c.ratio(1), 1.00, 2);
        util.checkValue('minimum of the ratio', min(c.ratio), 0.95, 2);
    end
end
plots.refLine(axB, 1);
ylabel(axB, 'apparent / true rate');   ylim(axB, [0.72 1.72])
plots.panelTitle(axB, 'B', 'Unequal fractions, $\Delta\Gamma\,t_e=1.25$')

%% C: effective fraction for the parameters of panel A
axC = nexttile(t);
for i = 1:3
    c = km.twoComp(RKMte, 0.5, dGte(i), 1);
    semilogx(axC, RKMte, c.p1, 'Color',colors3(i,:))
    semilogx(axC, [0.007 0.1], c.ftilde1*[1 1], 'k:', 'LineWidth',1.3)
end
plots.refLine(axC, 0.5);
text(axC, 0.012, 0.508, 'true $f_1$', 'Color',col.gray, 'VerticalAlignment','bottom')
text(axC, 0.012, c.ftilde1-0.012, 'dotted: $\tilde f_1$ (no exchange)', 'Color',col.gray, 'VerticalAlignment','top')
ylabel(axC, 'effective fraction $p_1$');   ylim(axC, [0.04 0.55])
plots.panelTitle(axC, 'C', 'Effective fraction')

set([axA axB axC], 'XScale','log', 'XLim',[0.007 140], 'XTick',10.^(-2:2))
xlabel([axA axB axC], '$R_{\mathrm{KM}}\,t_e$')

%% D: effective fraction versus echo time at fixed R_KM/dG
axD = nexttile(t);
blues  = plots.shades(col.blue, numel(kList));
dGteAxis = linspace(1e-6, 5, 300);
labelShift = [-0.012 0.012 0 0 0];                    % keep the two lowest labels apart
for i = 1:numel(kList)
    c = km.twoComp(kList(i), 0.5, 1, dGteAxis);       % time in units of 1/dG
    plot(axD, dGteAxis, c.p1, 'Color',blues(i,:))
    text(axD, 5.08, c.p1(end)+labelShift(i), sprintf('%g', kList(i)), 'Color',blues(i,:))
end
text(axD, 5.75, 0.25, '$R_{\mathrm{KM}}/\Delta\Gamma$', 'Rotation',90, ...
    'Color',blues(end,:), 'HorizontalAlignment','center')
xlabel(axD, '$\Delta\Gamma\,t_e$');   xlim(axD, [0 5])
ylabel(axD, 'effective fraction $p_1$');   ylim(axD, [-0.02 0.52])
plots.panelTitle(axD, 'D', 'Echo-time dependence')

plots.saveFig(fig, 'fig1_bias')
