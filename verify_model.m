%% Numerical verification of the analytical results and of the integrator
% Every closed form used in the paper is compared with an independent, direct
% evaluation. Printed: the largest relative deviation over all random models.

clear
rng(1, 'twister')
relDev = @(x, ref) max(abs(x(:)./ref(:) - 1));
report = @(label, value) fprintf('  %-66s %.1e\n', label, value);

%% 1. Effective KM for N compartments (eq:S0, eq:D0, eq:K0, eq:Rapp, eq:Gapp)
nModels = 50;
dev = zeros(nModels, 5);
for i = 1:nModels
    N  = 1 + randi(5);                              % 2 to 6 compartments
    te = 40 + 80*rand;
    [R, f, G, D] = km.randomModel(N);
    [p, Rh, S0]  = km.effective(R, f, G, te);
    while km.initialKurtosis(p, D) < 0.01           % redraw nearly equal diffusivities: with
        D = 0.1 + 2.4*rand(N,1);                    % almost no kurtosis, round-off dominates its slope
    end
    [D0, K0, S0exact] = km.cumulants(R, f, G, D, 0, te);

    dev(i,1) = relDev(S0, S0exact);
    dev(i,2) = relDev(p'*D, D0);
    dev(i,3) = relDev(km.initialKurtosis(p, D), K0);
    dev(i,4) = relDev(km.meanRate(Rh, p, D), km.initialRate(R, f, G, D, te));

    % Apparent relaxation rates: weighted average of G versus numerical derivative
    a = km.survival(R, G, te/2);
    Gapp   = (expm(te/2*(R-diag(G))')*G) ./ a;
    lnSurv = @(te) 2*log(km.survival(R, G, te/2));
    h = 1e-3;
    dev(i,5) = relDev(Gapp, -(lnSurv(te+h) - lnSurv(te-h))/(2*h));
end
dev = max(dev);
fprintf('Effective KM, %d random models with 2-6 compartments\n', nModels)
report('signal without diffusion weighting', dev(1))
report('diffusivity at Delta = 0', dev(2))
report('kurtosis at Delta = 0', dev(3))
report('apparent exchange rate vs numerical kurtosis slope', dev(4))
report('apparent relaxation rates vs numerical derivative', dev(5))

%% 2. Cumulants versus the signal itself
% At small b, ln(S/S0) must equal -b*D + b^2*D^2*K/6 up to order b^3
[R, f, G, D] = km.randomModel(4);
[Dapp, Kapp, S0] = km.cumulants(R, f, G, D, 30, 80);
b    = 1e-2*[-2 -1 1 2]/Dapp;                       % symmetric points, b < 0 is fine here
lnS  = log(km.signalExact(R, f, G, D, b, 30, 80)/S0);
Dnum = -( 8*(lnS(3)-lnS(2)) - (lnS(4)-lnS(1)) )/(12*b(3));
Knum = 6*( 16*(lnS(3)+lnS(2)) - (lnS(4)+lnS(1)) )/(24*b(3)^2)/Dapp^2;
fprintf('Cumulants from the block-matrix exponential vs finite differences in b\n')
report('apparent diffusivity', relDev(Dapp, Dnum))
report('apparent kurtosis', relDev(Kapp, Knum))

%% 3. Exact mapping onto a relaxation-free KM with time-dependent rates (eq:map)
[R, f, G, D] = km.randomModel(3);
te = 90;   Delta = 50;   b = 3;   tau = (te-Delta)/2;
S0   = sum(expm(te*(R-diag(G)))*f);
p    = @(t) f.*km.survival(R,G,t).*km.survival(R,G,te-t)/S0;              % eq:p
opts = odeset('RelTol',1e-11, 'AbsTol',1e-13);
[~, psi] = ode45(@(t,psi) conditionedRates(R,G,te-t)*psi - b/Delta*D.*psi, [tau tau+Delta], p(tau), opts);
fprintf('Exact mapping, 3 compartments, finite b and Delta\n')
report('signal of the mapped model vs exact signal', ...
    relDev(sum(psi(end,:)), km.signalExact(R,f,G,D,b,Delta,te)/S0))

%% 4. Two compartments: closed forms versus the general expressions
nModels = 200;
dev = zeros(nModels, 6);
for i = 1:nModels
    RKM = 10^(-3 + 3*rand);   f1 = 0.05 + 0.9*rand;   f = [f1; 1-f1];
    G   = 1./(20 + 80*rand(2,1));   D = 0.1 + 2.4*rand(2,1);
    te  = 40 + 80*rand;   Delta = te*rand;   b = 5*rand;
    R   = km.rateMatrix(RKM, f1);

    c = km.twoComp(RKM, f1, G(1)-G(2), te);
    [p, Rh] = km.effective(R, f, G, te);
    dev(i,1) = relDev(c.p1, p(1));                               % eq:two
    dev(i,2) = relDev(c.Rapp, km.meanRate(Rh, p, D));            % eq:Rtwo

    S = km.signalExact(R, f, G, D, b, Delta, te);
    dev(i,3) = relDev(km.signalClosedForm(RKM, f1, G, D, b, Delta, te), S);     % eq:explicit
    prot = struct('b',b, 'Delta',Delta, 'delta',0, 'te',te);
    dev(i,4) = relDev(km.pgse2(RKM, f1, G, D(1), D(2), prot, 1), S);            % simulator

    % Apparent diffusivity at finite Delta (eq:Dtwo)
    L    = c.Lambda;
    lam  = (RKM + sum(G))/2;
    Dtwo = p'*D + 2*f1*(1-f1)*RKM*(G(1)-G(2))*(D(1)-D(2))*exp(-lam*te) ...
         /(L^2*km.unweighted2(RKM,f1,G,te)) * (sinh(L*Delta/2)/(L*Delta/2) - 1);
    dev(i,5) = relDev(Dtwo, km.cumulants(R, f, G, D, Delta, te));

    % Contraction of the apparent relaxation rate difference (eq:contract)
    h = 1e-3;
    dev(i,6) = abs(rateDifference(RKM,f1,G,te+h) - rateDifference(RKM,f1,G,te-h) ...
             + 2*h*c.Rapp/2*rateDifference(RKM,f1,G,te)) / (2*h*c.Rapp/2*abs(G(1)-G(2)));
end
dev = max(dev);
fprintf('Two compartments, %d random models\n', nModels)
report('effective fraction', dev(1))
report('apparent exchange rate', dev(2))
report('explicit signal vs matrix exponentials', dev(3))
report('pulsed-gradient simulator with delta = 0 vs matrix exponentials', dev(4))
report('apparent diffusivity at finite Delta', dev(5))
report('contraction of the apparent relaxation rates (relative to dG)', dev(6))

%% 5. Finite-pulse simulator
[prot, shellSet] = protocol.cortex();
prot = protocol.select(prot, shellSet == 'A');
T2 = [116 74];   f = 0.35;   Dn = 2.5;   De = 0.9;

% Without exchange the powder average is known analytically
S0 = @(x) x(1)*exp(-54/T2(1)) + (1-x(1))*exp(-54/T2(2));
analytical = ( f*exp(-54/T2(1))*sqrt(pi./(4*prot.b*Dn)).*erf(sqrt(prot.b*Dn)) ...
             + (1-f)*exp(-54/T2(2))*exp(-prot.b*De) ) / S0(f);
% Deviations below are absolute, in units of the b = 0 signal
maxDiff = @(S, ref) max(abs(S - ref));
fprintf('Finite-pulse simulator, cortical protocol, set A (absolute, b = 0 signal = 1)\n')
report('no exchange vs analytical powder average', maxDiff(km.smex([f Dn De 0], prot, T2), analytical))

par    = [f Dn De 1/10];
narrow = prot;   narrow.delta(:) = 0;
almost = prot;   almost.delta(:) = 1e-3;
report('delta = 1 us vs narrow pulses', maxDiff(km.smex(par,almost,T2), km.smex(par,narrow,T2)))
report('12 vs 120 sub-intervals per lobe (experiment 5)', ...
    maxDiff(km.smex(par,prot,T2,12), km.smex(par,prot,T2,120)))

[protWM, ~] = protocol.whiteMatter();
[xi, w]  = km.gaussLegendre(40);
wmSignal = @(nSub) km.whiteMatter([0.45 2.2 2.0 0.5], 10e-3, [90 60], protWM, xi, nSub)*w';
report('30 vs 300 sub-intervals per lobe (experiment 6)', maxDiff(wmSignal(30), wmSignal(300)))

%% Local functions
function Rh = conditionedRates(R, G, timeLeft)
% Doob-transformed rates with h = a(te - t), columns summing to zero (eq:Rt)
h  = km.survival(R, G, timeLeft);
Rh = R.*(h./h');
Rh = Rh - diag(diag(Rh));
Rh = Rh - diag(sum(Rh,1));
end

function d = rateDifference(RKM, f1, G, te)
% Difference of the two apparent relaxation rates
[G1, G2] = km.apparentR2(RKM, f1, G(1), G(2), te);
d = G1 - G2;
end
