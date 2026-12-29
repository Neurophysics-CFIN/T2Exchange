%% Experiment 5: relaxation-free SMEX on a cortical multi-echo protocol
% What does a standard SMEX analysis return when the compartments differ in T2,
% at a fixed echo time (sets A and B) and when echo times are pooled (A, B, C)?
% Finite pulses; noise-free fits here, noisy fits from exp5a_cortex_noise_simulation.m.
%
% Output: figs/fig4_tenexi.pdf (fig:tenexi)

clear

%% Parameters
[prot, shellSet] = protocol.cortex();
rowsAB  = shellSet ~= 'C';                       % the two sets at te = 54 ms
rowsAll = true(size(shellSet));
fitRows = {rowsAB, rowsAll};

f = 0.35;   Dn = 2.5;   De = 0.9;           % ground truth
T2  = [116 74];                             % [neurite, extracellular] (ms)
tex = [10 30];                              % true exchange times (ms)

%% Noise-free fits
clean = zeros(4, 2, 2);                     % [f Dn De tex] x fit (AB, ABC) x true tex
pn    = zeros(1, 2);                        % predicted effective fraction at te = 54 ms
for j = 1:2
    truth  = [f Dn De tex(j)];
    starts = [truth; 0.5 2.0 1.0 20; 0.25 2.8 0.7 5];
    signal = km.smex([f Dn De 1/tex(j)], prot, T2);
    for v = 1:2
        rows = fitRows{v};
        clean(:,v,j) = fitting.smexCortex(signal(rows), protocol.select(prot,rows), starts, 'tex', []);
    end
    c = km.twoComp(1/tex(j), f, 1/T2(1)-1/T2(2), 54);
    pn(j) = c.p1;
end
texBias = 100*(squeeze(clean(4,:,:))./tex - 1);         % (%) fit x true tex
Ddev    = 100*max(abs(clean(2:3,1,:)./[Dn; De] - 1), [], 'all');

fprintf('Cortical protocol, noise-free fits (columns: tex = 10, 30 ms)\n')
util.checkValue('fitted fraction, te = 54 ms', clean(1,1,:), [0.372 0.391], 3);
util.checkValue('predicted fraction p_n', pn, [0.371 0.391], 3);
util.checkValue('bias of tex, te = 54 ms (%)', texBias(1,:), [0.5 -0.1], 1);
util.checkValue('bias of tex, all sets (%)', texBias(2,:), [2 9], 0);
util.checkBound('max deviation of the diffusivities, te = 54 ms (%)', Ddev, 2);

%% Slow-exchange variant, noise-free
% White-matter-like values in the same model and protocol; the exchange RATE is fitted
RKM  = [10 10/3 1]*1e-3;
fitR = zeros(2, 3);                         % fit (AB, ABC) x true rate
for j = 1:3
    starts = [0.5 2.2 1.0 RKM(j); 0.4 2.0 1.2 1/50; 0.6 2.5 0.8 1/2000];
    signal = km.smex([0.5 2.2 1.0 RKM(j)], prot, [80 60]);
    for v = 1:2
        rows = fitRows{v};
        x = fitting.smexCortex(signal(rows), protocol.select(prot,rows), starts, 'RKM', []);
        fitR(v,j) = 1e3*x(4);
    end
end
fprintf('Slow exchange, fitted rate (1/s) for true rates 10, 3.33, 1\n')
util.checkValue('te = 54 ms, first two rates', fitR(1,1:2), [10.4 3.5], 1);
util.checkValue('te = 54 ms, last rate', fitR(1,3), 1.04, 2);
util.checkValue('all sets', fitR(2,:), [7.3 0.1 0], 1);

%% Noisy fits
noiseFile = fullfile(util.projectFolder('data'), 'cortex_noise.mat');
if ~isfile(noiseFile)
    error('Run exp5a_cortex_noise_simulation first; it creates %s.', noiseFile)
end
load(noiseFile, 'estimates')                % parameter x realisation x fit x condition x tex

% Paired difference: same noise, different T2 minus equal T2
paired = squeeze(estimates(:,:,:,1,:) - estimates(:,:,:,2,:));    % parameter x realisation x fit x tex
quotedF    = [0.022 0.042];                                       % fraction, te = 54 ms
quotedTex  = [0.02 0.0; 0.2 2.9];                                 % exchange time (ms), fit x tex
fprintf('Median paired differences, different minus equal T2 (+/- Monte Carlo standard error)\n')
rng(1, 'twister')                                                 % for the bootstrap
for j = 1:2
    str = sprintf(', tex = %d ms', tex(j));
    util.checkMedian(['fraction, te = 54 ms' str], paired(1,:,1,j), quotedF(j), 3);
    util.checkMedian(['tex (ms), te = 54 ms' str], paired(4,:,1,j), quotedTex(1,j), 2);
    util.checkMedian(['tex (ms), all sets' str],   paired(4,:,2,j), quotedTex(2,j), 2);
end

%% Figure
col = plots.colors();
[fig, t] = plots.paperFig("SMEX, cortical protocol", [16 8], [1 2]);
%         panel, parameter, divide by true tex?, truth, y limits, y label, title
panels = {'A', 1, false, f, [0.27 0.47], 'fitted neurite fraction',     'Neurite fraction'
          'B', 4, true,  1, [0.4 1.8],   'fitted / true exchange time', 'Exchange time: one echo time or pooled'};
xPos = [0 1; 2.4 3.4];                      % true tex x fit
for i = 1:2
    [letter, par, relative, trueValue, yLimits, yText, str] = panels{i,:};
    ax = nexttile(t);   ylim(ax, yLimits)
    for j = 1:2
        unit = 1;   if relative, unit = tex(j); end
        for v = 1:2
            x = xPos(j,v);
            hEqual = plots.boxWhisker(ax, x-0.2, estimates(par,:,v,2,j)/unit, 0.32, col.lightGray);
            hDiff  = plots.boxWhisker(ax, x+0.2, estimates(par,:,v,1,j)/unit, 0.32, 0.75*col.blue+0.25);
            hClean = plot(ax, x+0.2, clean(par,v,j)/unit, 'kd', 'MarkerFaceColor','w', 'LineWidth',1);
        end
        text(ax, mean(xPos(j,:)), yLimits(2), sprintf('$t_{\\mathrm{ex}}=%d$ ms', tex(j)), ...
            'HorizontalAlignment','center', 'VerticalAlignment','top')
    end
    hTrue = plots.refLine(ax, trueValue, ':');
    xticks(ax, reshape(xPos', 1, []))
    xticklabels(ax, repmat({'$t_e=54$ ms','all sets'}, 1, 2));   xlim(ax, [-0.6 4])
    ylabel(ax, yText)
    plots.panelTitle(ax, letter, str)
end
hTrue.HandleVisibility = 'on';
lg = legend(ax, [hEqual hDiff hClean hTrue], {'equal $T_2$', '$T_2=116/74$ ms', ...
    'noise-free fit, $T_2=116/74$ ms', 'truth'}, 'NumColumns',4);
lg.Layout.Tile = 'south';   lg.ItemTokenSize = [14 9];
plots.saveFig(fig, 'fig4_tenexi')
