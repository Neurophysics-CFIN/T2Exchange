function [S_0, S_2] = rotationalInvariants(K, p2, xi, w)
%ROTATIONALINVARIANTS  l = 0 and l = 2 invariants of a fibre-population signal.
%
%   [S_0, S_2] = km.rotationalInvariants(K, p2, xi, w)
%
%       S_l = p_l * integral_0^1 K(xi) P_l(xi) dxi,     p_0 = 1
%
%   K     : single-fibre signal, rows = shells, columns = nodes xi
%   p2    : l = 2 invariant of the fibre orientation distribution
%   xi, w : nodes and weights from km.gaussLegendre
%   P_l is the Legendre polynomial, P_2 = (3 xi^2 - 1)/2.

S_0 =      K * w';
S_2 = p2 * K * (w .* (3*xi.^2 - 1)/2)';
end
