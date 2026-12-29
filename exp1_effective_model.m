%% Experiment 1: two compartments, white matter at 3 T
% Tests the closed form for the apparent exchange rate and the accuracy of the
% effective Karger model (KM), for the nine parameter sets of Jensen (2026).
%
% Output: Table tab:jensen (printed), figs/fig2_accuracy.pdf (fig:accuracy)
%
% Units everywhere: ms, um^2/ms, ms/um^2; rates in 1/ms (multiply by 1000 for 1/s).

clear

%% Parameters
f   = [1/2; 1/2];                       % true fractions
D   = [1 + 1/sqrt(3); 1 - 1/sqrt(3)];   % diffusivities, giving <D> = 1 and K0 = 1
te  = 100;                              % echo time
Delta = 50;                             % diffusion time of the signal comparison
b   = 0:0.2:5;

T21  = [60 60 60 40 40 40 30 30 30];    % T2 of compartment 1, cases 1-9
T22  = 80;                              % T2 of compartment 2
RKM  = [2 5 10 2 5 10 2 5 10]*1e-3;     % true exchange rate
jensen = [2.04 5.09 10.14 2.36 5.78 11.22 3.04 7.02 13.41];   % Table 1 of Jensen (2026), 1/s

%% Table: apparent rate, effective fractions and signal deviations
% Three ordinary (relaxation-free) KMs are compared with the exact signal:
%   effective KM of the paper   : fractions p,       rate R~_KM
%   effective KM of Jensen 2026 : fractions f-tilde, rate R~_KM
%   ideal KM                    : true fractions f,  true rate R_KM
nCases = numel(RKM);
[Rapp, ftilde1, p1, devP, devFt, devIdeal] = deal(zeros(1,nCases));
noT2 = [0; 0];                          % relaxation rates of an ordinary KM

for i = 1:nCases
    G = 1./[T21(i); T22];
    c = km.twoComp(RKM(i), f(1), G(1)-G(2), te);
    Rapp(i) = c.Rapp;   p1(i) = c.p1;   ftilde1(i) = c.ftilde1;

    normalise = @(S) S/S(1);            % b(1) = 0
    signalKM  = @(R,f1) km.signalExact(km.rateMatrix(R,f1), [f1; 1-f1], noT2, D, b, Delta, te);
    exact     = normalise(km.signalExact(km.rateMatrix(RKM(i),f(1)), f, G, D, b, Delta, te));
    maxDev    = @(S) 100*max(abs(S./exact - 1));

    devP(i)     = maxDev(signalKM(c.Rapp, c.p1));
    devFt(i)    = maxDev(signalKM(c.Rapp, c.ftilde1));
    devIdeal(i) = maxDev(signalKM(RKM(i), f(1)));
end

disp(table((1:9)', T21', 1e3*RKM', jensen', 1e3*Rapp', ftilde1', p1', devFt', devP', devIdeal', ...
    'VariableNames', {'Case','T21','RKM','Rapp_Jensen','Rapp','ftilde1','p1','dev_ftilde','dev_p','dev_ideal'}))

fprintf('Comparison with Table tab:jensen\n')
util.checkValue('apparent rate, cases 1-3 (1/s)', 1e3*Rapp(1:3), [2.039 5.085 10.135], 3);
util.checkValue('apparent rate, cases 4-6 (1/s)', 1e3*Rapp(4:6), [2.363 5.779 11.221], 3);
util.checkValue('apparent rate, cases 7-9 (1/s)', 1e3*Rapp(7:9), [3.056 7.234 13.444], 3);
util.checkValue('T2-weighted fraction, T21 = 60, 40, 30', ftilde1([1 4 7]), [0.397 0.223 0.111], 3);
util.checkValue('p1, cases 1-3', p1(1:3), [0.402 0.409 0.419], 3);
util.checkValue('p1, cases 4-6', p1(4:6), [0.234 0.249 0.273], 3);
util.checkValue('p1, cases 7-9', p1(7:9), [0.122 0.139 0.166], 3);
util.checkValue('deviation with f-tilde, cases 1-3 (%)', devFt(1:3), [0.9 2.4 4.8], 1);
util.checkValue('deviation with f-tilde, cases 4-6 (%)', devFt(4:6), [1.7 4.6 9.8], 1);
util.checkValue('deviation with f-tilde, cases 7-9 (%)', devFt(7:9), [1.7 4.6 10.2], 1);
util.checkValue('deviation with p, cases 1-3 (%)', devP(1:3), [0.1 0.2 0.4], 1);
util.checkValue('deviation with p, cases 4-6 (%)', devP(4:6), [0.2 0.5 0.9], 1);
util.checkValue('deviation with p, cases 7-9 (%)', devP(7:9), [0.3 0.6 1.1], 1);
util.checkValue('largest deviation of the ideal KM (%)', max(devIdeal), 44, 0);

%% Diffusivity and kurtosis versus diffusion time, Case 9
G  = 1./[30; 80];
R0 = 10e-3;
R  = km.rateMatrix(R0, f(1));
c  = km.twoComp(R0, f(1), G(1)-G(2), te);

DeltaAxis = linspace(0.5, 100, 120);
[Dexact, Kexact] = deal(zeros(size(DeltaAxis)));
for i = 1:numel(DeltaAxis)
    [Dexact(i), Kexact(i)] = km.cumulants(R, f, G, D, DeltaAxis(i), te);
end

% The three ordinary KMs: first fraction, exchange rate, and plot style
col = plots.colors();
models = {'effective KM with $p_n$ (this work)',  c.p1,      c.Rapp, col.orange, '--'
          'effective KM with $\tilde f_n$',       c.ftilde1, c.Rapp, col.blue,   '-.'
          'ideal KM',                             f(1),      R0,     col.gray,   ':'};

%% Figure
[fig, t] = plots.paperFig("Accuracy of the effective KM", [16 6.5], [1 2]);
axD = nexttile(t);   plot(axD, DeltaAxis, Dexact, 'k', 'LineWidth',2, 'DisplayName','exact')
axK = nexttile(t);   plot(axK, DeltaAxis, Kexact, 'k', 'LineWidth',2)

for i = 1:size(models,1)
    [name, q1, rate, color, style] = models{i,:};
    q  = [q1; 1-q1];                                    % fractions of this model
    look = {'Color',color, 'LineStyle',style};
    plot(axD, DeltaAxis, q'*D*ones(size(DeltaAxis)), look{:}, 'DisplayName',name)
    plot(axK, DeltaAxis, km.kurtosisKM(km.initialKurtosis(q,D), rate, DeltaAxis), look{:})
end

xlabel([axD axK], 'diffusion time $\Delta$ (ms)')
ylabel(axD, 'diffusivity ($\mu$m$^2$/ms)');   ylim(axD, [0.5 1.05])
ylabel(axK, 'kurtosis');                      ylim(axK, [0.6 1.6])
plots.panelTitle(axD, 'A', 'Apparent diffusivity')
plots.panelTitle(axK, 'B', 'Apparent kurtosis')
lg = legend(axD);   lg.Position(1:2) = axD.Position(1:2) + [0.05 0.38];
plots.saveFig(fig, 'fig2_accuracy')
