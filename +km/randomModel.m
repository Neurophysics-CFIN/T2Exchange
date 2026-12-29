function [R, f, G, D] = randomModel(N)
%RANDOMMODEL  Random N-compartment Karger model obeying detailed balance.
%
%   [R, f, G, D] = km.randomModel(N)
%
%   R : N x N transition rate matrix (1/ms), rates up to a few tens per second
%   f : water fractions,  G : relaxation rates 1/T2 (1/ms),  D : diffusivities (um^2/ms)
%
%   Detailed balance, R(m,n) f(n) = R(n,m) f(m), is built in by drawing a
%   symmetric flux matrix J and setting R(m,n) = J(m,n)/f(n).

f = 0.2 + rand(N,1);   f = f/sum(f);           % fractions, none too small
J = 0.02*rand(N);      J = (J + J')/2 * min(f); % symmetric fluxes
R = J ./ f';                                    % divide column n by f(n)
R = R - diag(diag(R));                          % clear the diagonal ...
R = R - diag(sum(R,1));                         % ... and make columns sum to zero
G = 1./(20 + 80*rand(N,1));                     % T2 between 20 and 100 ms
D = 0.1 + 2.4*rand(N,1);
end
