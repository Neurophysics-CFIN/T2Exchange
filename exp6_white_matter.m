%% Experiment 6: no-exchange multi-echo model fitted to signals with exchange
% How does exchange bias the compartmental T2 values of a multi-echo model that
% ignores it (Veraart et al. 2018), and do the closed-form apparent relaxation
% rates predict the result? Noise-free, finite pulses.
%
% Output: figs/fig5_teddi.pdf (fig:teddi)

clear

%% Parameters
[prot, te0] = protocol.whiteMatter();
[xi, w] = km.gaussLegendre(40);             % orientation quadrature
nSub    = 30;                               % sub-intervals per gradient lobe

truth = [0.45 2.2 2.0 0.5];                 % [f0, Da, DePar, DePerp]
p2    = 0.6;                                % orientation dispersion invariant
T2    = [90 60];                            % [T2a T2e] (ms)
RKM   = (0:10)*1e-3;                        % true exchange rates (1/ms)

% Free parameters: [A, f0, Da, DePar, DePerp, p2, T2a, T2e]
xTrue = [1 truth p2 T2];
lb    = [0 0 0 0 0 0  20  20];
ub    = [3 1 3 3 3 1 150 150];
scale = [1 0.5 2 2 1 0.5 80 80];

%% Data vector and model
% Both consist of S_0 and S_2 of the 19 shells followed by the 11 b = 0 signals
data  = @(R) signalVector(km.whiteMatter(truth, R, T2, prot, xi, nSub), p2, xi, w, ...
                          km.unweighted2(R, truth(1), 1./T2, te0));
model = @(x) x(1)*signalVector(km.teddi(x(2:5), x(7:8), prot, xi), x(6), xi, w, ...
                          x(2)*exp(-te0/x(7)) + (1-x(2))*exp(-te0/x(8)));

%% Fits as a function of the exchange rate
% Each fit starts from the solution at the previous exchange rate
nR = numel(RKM);
fitted = zeros(nR, numel(xTrue));
maxRes = zeros(nR, 1);                      % largest residual relative to S(b = 0, te = 100 ms)
start  = xTrue;
for i = 1:nR
    [fitted(i,:), ~, res] = fitting.leastSquares(model, data(RKM(i)), start, lb, ub, scale);
    start     = fitted(i,:);
    maxRes(i) = max(abs(res))/km.unweighted2(RKM(i), truth(1), 1./T2, 100);
end

% Closed-form apparent T2 near the centre of the sampled echo times
teMid = 105;
[Ga, Ge] = km.apparentR2(RKM, truth(1), 1/T2(1), 1/T2(2), teMid);

%% Global optimum? Twelve random starting points at five exchange rates
% A few starts may end in a poorer local minimum with T2a at its lower bound.
% What matters is that no start gives a better fit than the continued solution
rng(1, 'twister')
nStarts  = 12;
nSame    = 0;   nBetter = 0;   nTotal = 0;
for i = find(ismember(round(1e3*RKM), [0 2 4 7 10]))
    y = data(RKM(i));
    for n = 1:nStarts
        x0 = lb + rand(size(lb)).*(ub-lb);
        [x, cost] = fitting.leastSquares(model, y, x0, lb, ub, scale);
        nTotal  = nTotal + 1;
        nSame   = nSame + all(abs(x./fitted(i,:) - 1) < 2e-3);
        nBetter = nBetter + (cost < (1-1e-6)*sum((model(fitted(i,:)) - y).^2) - 1e-16);
    end
end
fprintf('Random starting points: %d of %d reach the continued solution, %d find a better one\n', nSame, nTotal, nBetter)

%% Restricted echo-time ranges
% Repeat the fits without the longest and without the shortest echo times
ranges = {'te <= 125 ms', @(te) te <= 125;  'te >= 85 ms', @(te) te >= 85};
shift  = zeros(2,1);                        % largest change of a fitted T2 at 2 and 4 /s
for r = 1:2
    inRange = ranges{r,2};
    keep = [inRange(prot.te); inRange(prot.te); inRange(te0)];
    pick = @(v) v(keep);
    for i = find(ismember(round(1e3*RKM), [2 4]))
        x = fitting.leastSquares(@(x) pick(model(x)), pick(data(RKM(i))), fitted(i,:), lb, ub, scale);
        shift(r) = max(shift(r), max(abs(x(7:8) - fitted(i,7:8))));
    end
end

%% Values quoted in the text
at  = @(rate) find(round(1e3*RKM) == rate);
rel = 100*(fitted(:,2:5)./truth - 1);       % deviations of f0, Da, DePar, DePerp (%)
fprintf('White matter, no-exchange fit\n')
for q = [1 88.9 60.8 88.9 60.5;  2 87.9 61.6 87.9 61.1;  4 86.0 63.1 86.1 62.0]'
    i = at(q(1));
    util.checkValue(sprintf('fitted T2a, T2e at %d /s (ms)', q(1)), fitted(i,7:8), q(2:3), 1);
    util.checkValue(sprintf('closed form at %d /s (ms)', q(1)), 1./[Ga(i) Ge(i)], q(4:5), 1);
end
util.checkValue('fitted T2 difference at 1, 2, 4, 10 /s (ms)', ...
    fitted([at(1) at(2) at(4) at(10)],7) - fitted([at(1) at(2) at(4) at(10)],8), [28 26 23 14], 0);
util.checkValue('Da, DePar, DePerp at 4 /s, deviation (%)', rel(at(4),2:4), [-2 3 -6], 0);
util.checkValue('largest T2 change for te <= 125 ms (ms)', shift(1), 0.1, 1);
util.checkValue('largest T2 change for te >= 85 ms (ms)',  shift(2), 1.1, 1);
util.checkBound('change of f0 up to 4 /s', max(abs(fitted(1:at(4),2) - truth(1))), 0.01);
util.checkBound('largest residual up to 4 /s (% of S(b=0, te=100))', 100*max(maxRes(1:at(4))), 0.1);

%% Figure
col = plots.colors();
[fig, t] = plots.paperFig("White matter, no-exchange fit", [16 6.5], [1 2]);

ax1 = nexttile(t);
plot(ax1, 1e3*RKM, 1./Ga, 'Color',col.blue)
plot(ax1, 1e3*RKM, fitted(:,7), 'o', 'Color',col.blue,   'MarkerFaceColor',col.blue)
plot(ax1, 1e3*RKM, 1./Ge, 'Color',col.orange)
plot(ax1, 1e3*RKM, fitted(:,8), 's', 'Color',col.orange, 'MarkerFaceColor',col.orange)
text(ax1, 0.3, 93.5, 'intra-axonal', 'Color',col.blue)
text(ax1, 0.3, 56.5, 'extra-axonal', 'Color',col.orange)
text(ax1, 9.8, 74, {'markers: TEdDI fit','lines: closed form'}, 'Color',col.gray, 'HorizontalAlignment','right')
ylabel(ax1, 'apparent $T_2$ (ms)');   ylim(ax1, [52 97])
plots.panelTitle(ax1, 'A', 'Fitted $T_2$ values converge')

ax2 = nexttile(t);
names = {'$f_0$', '$D_a$', '$D_e^{\parallel}$', '$D_e^{\perp}$'};
style = {col.blue 'o'; col.orange 's'; col.green '^'; col.pink 'v'};
for i = 1:4
    plot(ax2, 1e3*RKM, fitted(:,i+1)/truth(i), ['-' style{i,2}], 'Color',style{i,1}, ...
        'MarkerFaceColor',style{i,1}, 'LineWidth',1, 'DisplayName',names{i})
end
plots.refLine(ax2, 1);
ylabel(ax2, 'fitted / true value');   ylim(ax2, [0.85 1.2])
plots.panelTitle(ax2, 'B', 'Fraction and diffusivities')
lg = legend(ax2, 'Location','northwest', 'NumColumns',4);   lg.ItemTokenSize = [16 9];

xlabel([ax1 ax2], 'true exchange rate $R_{\mathrm{KM}}$ (s$^{-1}$)')
xlim([ax1 ax2], [-0.4 10.4])
plots.saveFig(fig, 'fig5_teddi')

%% Local function
function v = signalVector(K, p2, xi, w, unweighted)
% Stack S_0 and S_2 of all shells and the b = 0 signals into one column
[S_0, S_2] = km.rotationalInvariants(K, p2, xi, w);
v = [S_0; S_2; unweighted];
end
