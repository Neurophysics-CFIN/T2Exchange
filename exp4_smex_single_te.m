%% Experiment 4: relaxation-free SMEX fitted at a single echo time
% Noise-free, narrow-pulse signals with compartmental T2 are fitted with the
% standard (relaxation-free) SMEX model, for a short and a long set of diffusion
% times. The fitted parameters are compared with the short-time predictions.
%
% Output: figs/smex-diffusion-times.pdf (fig:smex)

clear

%% Parameters
fe = 0.6;   De = 0.5;   Dn = 1.5;                    % extracellular fraction, diffusivities
te = 42;
T2pairs = [20 40; 25 35; 35 25; 40 20];              % [T2_e T2_n] (ms)
RKM = logspace(log10(10), log10(400), 12)*1e-3;      % true exchange rates (1/ms)
b   = [0.25 0.75 1.1 1.6 2 2.5 3 4 5 6 7 8 9 10];
DeltaSets = {[1 2 3 4 5], [8 10 12 15 20 25]};
nNodes = 40;                                         % orientation average

% Free parameters: [amplitude, fe, De, Dn, RKM]
lb    = [0   0.02 0.02 0.02 0.1e-3];
ub    = [Inf 0.98 3    3    2     ];
scale = [1   0.5  1    1    0.05  ];

%% Simulate and fit
nT2 = size(T2pairs,1);   nR = numel(RKM);   nSets = numel(DeltaSets);
fitted  = zeros(nR, 5, nT2, nSets);                  % fitted parameters
rmsFit  = zeros(nR, nT2, nSets);                     % residual of the fit
rmsPred = zeros(nR, nT2, nSets);                     % residual of the predicted effective model

for s = 1:nSets
    % Protocol: all combinations of b and Delta, narrow pulses (delta = 0)
    [B, DELTA] = ndgrid(b, DeltaSets{s});
    prot  = struct('b',B(:), 'Delta',DELTA(:), 'delta',zeros(numel(B),1), 'te',te*ones(numel(B),1));
    model = @(q) q(1)*km.smex([1-q(2), q(4), q(3), q(5)], prot, [], [], nNodes);

    for k = 1:nT2
        T2e = T2pairs(k,1);   T2n = T2pairs(k,2);
        for i = 1:nR
            truth  = [1 fe De Dn RKM(i)];
            signal = km.smex([1-fe, Dn, De, RKM(i)], prot, [T2n T2e], [], nNodes);
            [fitted(i,:,k,s), ~, res] = fitting.leastSquares(model, signal, truth, lb, ub, scale);
            rmsFit(i,k,s) = rms(res);

            % Effective model with predicted fraction and rate, true diffusivities
            c = km.twoComp(RKM(i), fe, 1/T2e-1/T2n, te);
            rmsPred(i,k,s) = rms(model([1 c.p1 De Dn c.Rapp]) - signal);
        end
    end
end

%% Values quoted in the text
% Short-time predictions on the same grid (rows: RKM, columns: T2 pairs)
dG   = (1./T2pairs(:,1) - 1./T2pairs(:,2))';
pred = km.twoComp(RKM', fe, dG, te);

feFit = squeeze(fitted(:,2,:,:));                    % RKM x T2 pair x Delta set
RFit  = squeeze(fitted(:,5,:,:));
Ddev  = 100*max(abs(fitted(:,3:4,:,:)./[De Dn] - 1), [], 'all');
rateDev = squeeze(100*max(abs(RFit./pred.Rapp - 1), [], [1 2]));

fprintf('SMEX, narrow pulses, single echo time\n')
util.checkValue('max deviation of rate from prediction, short (%)', rateDev(1), 2.8, 1);
util.checkValue('max deviation of rate from prediction, long (%)',  rateDev(2), 18.2, 1);
util.checkValue('max rms residual of the fits (1e-4)', 1e4*max(rmsFit,[],'all'), 1.4, 1);
util.checkBound('max rms deviation of the predicted model', max(rmsPred,[],'all'), 6.6e-4);
util.checkBound('max |fitted fe - p_e|', max(abs(feFit - pred.p1),[],'all'), 0.005);
util.checkBound('max deviation of the diffusivities (%)', Ddev, 2);

%% Figure
colors  = [0 111 130; 81 143 201; 172 81 138; 186 75 23]/255;
markers = 'os^d';
Raxis   = logspace(log10(10), log10(400), 200)*1e-3;

[fig, t] = plots.paperFig("SMEX, single echo time", [16 6.5], [1 3]);
%           panel, Delta set, plotted quantity, title
panels = {'A', 2, 'fraction', '$\Delta=8$--$25$ ms'
          'B', 1, 'rate',     '$\Delta=1$--$5$ ms'
          'C', 2, 'rate',     '$\Delta=8$--$25$ ms'};

for j = 1:3
    [letter, s, quantity, str] = panels{j,:};
    ax = nexttile(t);
    for k = 1:nT2
        c = km.twoComp(Raxis, fe, dG(k), te);
        if strcmp(quantity, 'fraction'), curve = c.p1;     points = feFit(:,k,s);
        else,                            curve = c.ratio;  points = RFit(:,k,s)./RKM';
        end
        semilogx(ax, 1e3*Raxis, curve, '--', 'Color',colors(k,:), 'LineWidth',1.1, 'HandleVisibility','off')
        semilogx(ax, 1e3*RKM, points, markers(k), 'Color',colors(k,:), 'MarkerFaceColor',colors(k,:), ...
            'MarkerSize',4, 'LineWidth',0.5, 'DisplayName',sprintf('(%d, %d)', T2pairs(k,:)))
    end
    set(ax, 'XScale','log', 'XLim',[8.5 470], 'XTick',[10 20 50 100 200 400], 'XMinorTick','off')
    xlabel(ax, 'true $R_{\mathrm{KM}}$ (s$^{-1}$)')
    if strcmp(quantity, 'fraction')
        ylabel(ax, 'extracellular fraction');     ylim(ax, [0.33 0.83]);   plots.refLine(ax, fe);
    else
        ylabel(ax, 'exchange rate / true rate');  ylim(ax, [0.95 1.24]);   plots.refLine(ax, 1);
    end
    plots.panelTitle(ax, letter, str)
end
plot(ax, NaN, NaN, 'k--', 'LineWidth',1.1, 'DisplayName','$\Delta\to0$ prediction')    % legend entry only
lg = legend(ax, 'NumColumns',5);   lg.Layout.Tile = 'north';   lg.ItemTokenSize = [14 9];
title(lg, '$(T_{2,e},T_{2,n})$ (ms)')
plots.saveFig(fig, 'smex-diffusion-times')
