function [G1app, G2app] = apparentR2(RKM, f1, G1, G2, te)
%APPARENTR2  Apparent compartmental relaxation rates with exchange (eq:two).
%
%   [G1app, G2app] = km.apparentR2(RKM, f1, G1, G2, te)
%
%   The rates that a multi-echo model WITHOUT exchange assigns locally, at
%   echo time te, to two compartments with true rates G1 and G2 (1/ms).

c     = km.twoComp(RKM, f1, G1-G2, te);
G1app = G1 + (1-f1).*RKM.*(1 - 1./c.rho);
G2app = G2 +    f1 .*RKM.*(1 - c.rho);
end
