%% Experiment 5, noise simulation (slow part)
% Noise propagation for relaxation-free SMEX on the cortical multi-echo protocol.
% The results are saved, so that exp5b_cortex.m can draw the figure without
% repeating the fits. Uses parfor (runs serially without the Parallel
% Computing Toolbox).
%
% Output: data/cortex_noise.mat

clear

%% Parameters
[prot, shellSet] = protocol.cortex();
f = 0.35;   Dn = 2.5;   De = 0.9;           % ground truth
T2  = [116 74];                             % [neurite, extracellular] (ms)
tex = [10 30];                              % true exchange times (ms)
SNR   = 50;                                 % of the b = 0 signal at te = 54 ms
nDir  = 32;                                 % directions per shell
nB0   = 3;                                  % b = 0 images per shell, pooled per echo time
nReal = 300;                                % noise realisations

rowsAll = true(size(shellSet));
rowsAB  = shellSet ~= 'C';                       % only te = 54 ms
fitRows = {rowsAB, rowsAll};                % the two fits to each data set
starts2 = [0.5 2.0 1.2 20];                 % second starting point; the first is the truth

%% Noise
% Complex standard normal noise, drawn once: the SAME realisations are added to
% the signals with different T2 and with equal T2, so that differences between
% the two conditions can be paired
rng(20261225, 'twister')
nShells = numel(shellSet);
nB0long = nB0*nnz(rowsAB);   nB0short = nB0*nnz(~rowsAB);
complexNoise = @(varargin) complex(randn(varargin{:}), randn(varargin{:}));
noiseDW    = complexNoise(nShells, nDir, nReal);
noiseLong  = complexNoise(nB0long, nReal);     % b = 0 at te = 54 ms
noiseShort = complexNoise(nB0short, nReal);    % b = 0 at te = 37 ms

%% Simulate and fit
% estimates: parameter [f Dn De tex] x realisation x fit (AB, ABC) x T2 condition x tex
conditions = {T2, []};                      % different T2, equal T2
estimates  = zeros(4, nReal, 2, 2, numel(tex));

tic
for j = 1:numel(tex)
    truth = [f Dn De tex(j)];

    % Noise level relative to the b = 0 signal of each echo time. The absolute
    % level is the same at both echo times, and the signal is larger at 37 ms
    S0 = km.unweighted2(1/tex(j), f, 1./T2, prot.te);
    sigma      = (1/SNR) * km.unweighted2(1/tex(j), f, 1./T2, 54) ./ S0;
    sigmaLong  = sigma(1);   sigmaShort = sigma(end);

    for k = 1:2
        clean = km.smex([f Dn De 1/tex(j)], prot, conditions{k});
        parfor n = 1:nReal
            % Magnitude signals averaged over directions, divided by the mean b = 0
            % magnitude at the same echo time
            dw = mean(abs(clean + sigma.*noiseDW(:,:,n)), 2);
            b0 = zeros(nShells,1);
            b0(rowsAB)  = mean(abs(1 + sigmaLong *noiseLong(:,n)));
            b0(~rowsAB) = mean(abs(1 + sigmaShort*noiseShort(:,n)));
            data = dw./b0;

            x = zeros(4,2);
            for v = 1:2
                rows   = fitRows{v};
                x(:,v) = fitting.smexCortex(data(rows), protocol.select(prot,rows), ...
                                            [truth; starts2], 'tex', sigma(rows));
            end
            estimates(:,n,:,k,j) = x;
        end
        fprintf('tex = %d ms, condition %d of 2 done, %.0f s\n', tex(j), k, toc)
    end
end

file = fullfile(util.projectFolder('data'), 'cortex_noise.mat');
save(file, 'estimates', 'tex', 'T2', 'f', 'Dn', 'De', 'SNR', 'nDir', 'nB0', 'nReal')
fprintf('Saved %s\n', file)
