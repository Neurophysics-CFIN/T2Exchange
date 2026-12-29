function S = signalClosedForm(RKM, f1, G, D, b, Delta, te)
%SIGNALCLOSEDFORM  Explicit two-compartment signal, narrow pulses (eq:explicit).
%
%   S = km.signalClosedForm(RKM, f1, G, D, b, Delta, te)
%
%   Same quantity as km.signalExact for two compartments, written as a
%   Karger biexponential. G and D are 2-vectors; b may be an array.

f2  = 1 - f1;
dG  = G(1) - G(2);
tau = (te - Delta)/2;

% State at the start of the encoding: fraction p_tau and unweighted signal at
% echo time te - Delta, i.e. after the two periods of free relaxation
c0    = km.twoComp(RKM, f1, dG, 2*tau);   % twoComp evaluates a1/a2 at half of its last input
pTau  = c0.p1;
S0tau = km.unweighted2(RKM, f1, G, 2*tau);

% Encoding period: relaxation rates replaced by total decay rates G + b*D/Delta
db   = dG + b*(D(1)-D(2))/Delta;
lamb = (RKM + sum(G) + b*sum(D)/Delta)/2;
Lb   = sqrt(RKM^2 + 2*RKM*db*(f2-f1) + db.^2);
kb   = (2*pTau-1)*(RKM*(f1-f2) - db) + 4*RKM*sqrt(f1*f2*pTau*(1-pTau));

S = S0tau * exp(-lamb*Delta) .* (cosh(Lb*Delta/2) + kb./Lb.*sinh(Lb*Delta/2));
end
