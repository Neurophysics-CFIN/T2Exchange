function [Dapp, Kapp, S0] = cumulants(R, f, G, D, Delta, te)
%CUMULANTS  Exact apparent diffusivity and kurtosis for narrow pulses.
%
%   [Dapp, Kapp, S0] = km.cumulants(R, f, G, D, Delta, te)
%
%   Defined by  ln[S/S0] = -b Dapp + b^2 Dapp^2 Kapp/6 + O(b^3), with S the
%   exact signal (eq:exact). Inputs as in km.signalExact; scalar Delta and te.
%
%   The coefficients of b and b^2 are found without numerical differentiation
%   (Van Loan 1978). With X = Delta*M and Y = -diag(D), the exponential of
%
%       [ X  Y  0 ]
%       [ 0  X  Y ]     has first block row [E0  E1  E2],
%       [ 0  0  X ]
%
%   where expm(X + b*Y) = E0 + b*E1 + b^2*E2 + ...

N = numel(f);
M = R - diag(G);
X = Delta*M;
Y = -diag(D);
Z = zeros(N);
E = expm([X Y Z; Z X Y; Z Z X]);
P = expm((te-Delta)/2 * M);                    % free relaxation on either side

c = zeros(1,3);                                % S = c(1) + c(2) b + c(3) b^2 + ...
for k = 1:3
    Ek   = E(1:N, (k-1)*N + (1:N));
    c(k) = sum(P*Ek*P*f(:));
end

S0   = c(1);
Dapp = -c(2)/S0;
Kapp = 6*(c(3)/S0)/Dapp^2 - 3;
end
