function S = smex(par, prot, T2, nSub, nNodes)
%SMEX  Powder-averaged SMEX/NEXI signal, normalised to b = 0 at each echo time.
%
%   S = km.smex(par, prot, T2, nSub, nNodes)
%
%   par    : [f_n, D_n, D_e, RKM] = neurite fraction, neurite (stick) and
%            extracellular diffusivity (um^2/ms), exchange rate (1/ms)
%   prot   : protocol with column vectors .b .Delta .delta .te, see km.pgse2
%   T2     : [T2_n, T2_e] in ms, or [] for the standard relaxation-free model
%   nSub   : sub-intervals per gradient lobe (default 12)
%   nNodes : Gauss-Legendre nodes for the orientation average (default 30)
%
%   Each neurite orientation, at angle theta to the gradient, is a
%   two-compartment Karger model with diffusivities D_n*cos^2(theta) and D_e.
%   The powder average is the integral over xi = cos(theta) from 0 to 1.

if nargin < 3 || isempty(T2),     T2 = [Inf Inf]; end
if nargin < 4 || isempty(nSub),   nSub = 12;      end
if nargin < 5 || isempty(nNodes), nNodes = 30;    end

fn = par(1);  Dn = par(2);  De = par(3);  RKM = par(4);
G  = 1./T2;
[xi, w] = km.gaussLegendre(nNodes);

S  = km.pgse2(RKM, fn, G, Dn*xi.^2, De, prot, nSub) * w';   % orientation average
S0 = km.unweighted2(RKM, fn, G, prot.te);                   % b = 0, same te
S  = S./S0;
end
