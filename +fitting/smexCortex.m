function [x, residual] = smexCortex(data, prot, starts, rateParam, sigma)
%SMEXCORTEX  Relaxation-free SMEX fit for the cortical protocol (experiment 5).
%
%   [x, residual] = fitting.smexCortex(data, prot, starts, rateParam, sigma)
%
%   data      : signals normalised by the b = 0 signal at the same echo time
%   prot      : protocol (rows matching data), see km.pgse2
%   starts    : starting points, one per row, [f, Dn, De, y]
%   rateParam : 'tex'  y = exchange time, 1 to 300 ms
%               'RKM'  y = exchange rate, 0 to 1 per ms, so that "no exchange"
%                      lies within the bounds
%   sigma     : [] for noise-free data. Otherwise the noise standard deviation
%               of each shell relative to b = 0; the mean of the Rician
%               distribution is then fitted
%
%   x         : fitted [f, Dn, De, y], best of the starting points

lb    = [0.01 0.1 0.1];
ub    = [0.99 3   3  ];
scale = [0.3  2   1  ];
switch rateParam
    case 'tex',  toRate = @(y) 1/y;   lb(4) = 1;   ub(4) = 300;   scale(4) = 10;
    case 'RKM',  toRate = @(y) y;     lb(4) = 0;   ub(4) = 1;     scale(4) = 0.01;
end

signal = @(x) km.smex([x(1:3), toRate(x(4))], prot);
if isempty(sigma)
    model = signal;   tol = 1e-13;
else
    model = @(x) fitting.ricianMean(signal(x), sigma);   tol = 1e-8;
end
[x, ~, residual] = fitting.leastSquares(model, data, starts, lb, ub, scale, tol);
end
