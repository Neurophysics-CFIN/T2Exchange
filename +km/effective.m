function [p, Rh, S0] = effective(R, f, G, te)
%EFFECTIVE  Short-time effective fractions and transition rates (eq:eff).
%
%   [p, Rh, S0] = km.effective(R, f, G, te)
%
%   Any number of compartments. Conditioning on survival to the echo gives,
%   at mid-echo, with a = a(te/2):
%
%       p(n)    = f(n) a(n)^2 / S0          effective fractions
%       Rh(m,n) = R(m,n) a(m)/a(n), m ~= n  effective transition rates
%
%   S0 = sum f(n) a(n)^2 is the signal without diffusion weighting (eq:S0).

a  = km.survival(R, G, te/2);
S0 = f(:)' * a.^2;
p  = f(:) .* a.^2 / S0;
Rh = R .* (a ./ a');            % element (m,n) multiplied by a(m)/a(n)
Rh = Rh - diag(diag(Rh));       % diagonal: columns must sum to zero
Rh = Rh - diag(sum(Rh,1));
end
