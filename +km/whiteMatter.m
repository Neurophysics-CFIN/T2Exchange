function K = whiteMatter(par, RKM, T2, prot, xi, nSub)
%WHITEMATTER  Single-fibre signal with exchange and compartmental T2.
%
%   K = km.whiteMatter(par, RKM, T2, prot, xi, nSub)
%
%   par  : [f0, Da, DePar, DePerp] = intra-axonal fraction at te = 0, axonal
%          (stick) diffusivity, extra-axonal axial and radial diffusivity
%   RKM  : exchange rate (1/ms),  T2 : [T2a T2e] (ms)
%   prot : protocol, see km.pgse2
%   xi   : cosines of the angle between fibre and gradient (row vector)
%   K    : signal, rows = shells, columns = xi; K = 1 at te = b = 0

Dintra = par(2)*xi.^2;
Dextra = par(4) + (par(3)-par(4))*xi.^2;
K = km.pgse2(RKM, par(1), 1./T2, Dintra, Dextra, prot, nSub);
end
