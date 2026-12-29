function K = kurtosisKM(K0, RKM, Delta)
%KURTOSISKM  Kurtosis versus diffusion time in the ordinary Karger model.
%
%   K = km.kurtosisKM(K0, RKM, Delta)
%
%       K = (2 K0/x) [1 - (1 - exp(-x))/x],   x = RKM*Delta
%
%   K0 : kurtosis at Delta = 0,  RKM : exchange rate (1/ms),  Delta : ms

x = RKM*Delta;
K = 2*K0./x .* (1 + expm1(-x)./x);
end
