function r = initialRate(R, f, G, D, te, h)
%INITIALRATE  Exchange rate from the initial slope of the exact kurtosis.
%
%   r = km.initialRate(R, f, G, D, te, h)
%
%       r = -3 d ln(Kapp)/d Delta   at Delta = 0
%
%   by one-sided finite differences with step h (ms, default 0.05), extrapolated
%   once (Richardson) so that the error is of order h^3.

if nargin < 6, h = 0.05; end
lnK = zeros(1,4);
steps = [0 1 2 4]*h;
for i = 1:4
    [~, K] = km.cumulants(R, f, G, D, steps(i), te);
    lnK(i) = log(K);
end
slopeH  = (-3*lnK(1) + 4*lnK(2) - lnK(3))/(2*h);   % second-order, step h
slope2H = (-3*lnK(1) + 4*lnK(3) - lnK(4))/(4*h);   % second-order, step 2h
r = -3*(4*slopeH - slope2H)/3;
end
