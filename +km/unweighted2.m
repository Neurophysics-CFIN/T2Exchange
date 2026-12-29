function S0 = unweighted2(RKM, f1, G, te)
%UNWEIGHTED2  Two-compartment signal without diffusion weighting (eq:S0two).
%
%   S0 = km.unweighted2(RKM, f1, G, te)
%
%   G = [G1 G2] relaxation rates (1/ms); te may be an array. S0 = 1 at te = 0.

[m1, m2] = km.step2(f1, 1-f1, te, RKM, f1, G(1), G(2));
S0 = m1 + m2;
end
