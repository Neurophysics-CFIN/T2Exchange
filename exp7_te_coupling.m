%% Experiment 7: echo time coupled to diffusion time
% An exchange rate is inferred from the kurtosis at five diffusion times, with
% the echo time either fixed or increasing with the diffusion time.
%
% Output: figs/fig6_te_coupling.pdf (fig:tecoupling)

clear

%% Parameters
f = [1/2; 1/2];
G = 1./[60; 80];                                 % relaxation rates (1/ms)
D = [1 + 1/sqrt(3); 1 - 1/sqrt(3)];              % 1.577 and 0.423 um^2/ms
RKM = [0 4]*1e-3;                                % without and with exchange (1/ms)
DeltaSampled = [20 30 40 50 60];                 % diffusion times used for the slope
DeltaAxis    = linspace(20, 60, 81);             % for the curves

col = plots.colors();
%            legend text                      echo time            style
protocols = {'$t_e$ fixed at 100 ms',         @(Delta) 100,        col.blue,   '-',  'o'
             '$t_e=40$ ms $+\,\Delta$',       @(Delta) 40+Delta,   col.orange, '--', 's'};
titles = {'No exchange', 'True exchange rate 4 s$^{-1}$'};
quoted = [0 -5.7; 4.1 -0.9];                     % rates in the text (1/s), exchange x protocol

%% Kurtosis, inferred rate and figure
fprintf('Rate inferred from the kurtosis slope\n')
[fig, t] = plots.paperFig("Echo time coupled to diffusion time", [16 6.5], [1 2]);
for i = 1:2
    ax = nexttile(t);
    R  = km.rateMatrix(RKM(i), f(1));
    for j = 1:2
        [name, teOf, color, lineStyle, marker] = protocols{j,:};
        kurt = @(Delta) kurtosis(R, f, G, D, Delta, teOf(Delta));

        % Straight-line fit of ln(K) versus Delta; the rate is -3 times the slope
        Ksampled = arrayfun(kurt, DeltaSampled);
        coeff    = polyfit(DeltaSampled, log(Ksampled), 1);
        rate     = -3e3*coeff(1);                            % 1/s
        util.checkValue(sprintf('R_KM = %d /s, te = %s (1/s)', 1e3*RKM(i), extractAfter(func2str(teOf),')')), ...
            rate, quoted(i,j), 1);

        plot(ax, DeltaAxis, arrayfun(kurt, DeltaAxis), lineStyle, 'Color',color, 'HandleVisibility','off')
        plot(ax, DeltaSampled, Ksampled, marker, 'Color',color, 'MarkerFaceColor','w', 'LineWidth',1, ...
            'DisplayName',sprintf('%s: $%+.2f$ s$^{-1}$', name, round(rate,2) + 0))
    end
    xlabel(ax, 'diffusion time $\Delta$ (ms)');   xlim(ax, [17 63])
    ylabel(ax, 'apparent kurtosis');              ylim(ax, [1.08 1.34])
    plots.panelTitle(ax, char('A'+i-1), titles{i})
    lg = legend(ax, 'Location','northwest');   lg.ItemTokenSize = [10 9];
    title(lg, 'rate inferred from kurtosis slope', 'FontWeight','normal')
end
plots.saveFig(fig, 'fig6_te_coupling')

%% Prediction for the spurious rate without exchange
spurious = arrayfun(@(te) 1e3*km.spuriousRate(f, G, D, te, 1), [60 100]);
util.checkValue('closed form, te = 60 and 100 ms (1/s)', spurious, [-6.1 -5.3], 1);

%% Local function
function K = kurtosis(R, f, G, D, Delta, te)
[~, K] = km.cumulants(R, f, G, D, Delta, te);
end
