function K0 = initialKurtosis(f, D)
%INITIALKURTOSIS  Kurtosis of Gaussian compartments at zero diffusion time (eq:K0).
%
%   K0 = km.initialKurtosis(f, D) = 3 Var_f(D) / <D>_f^2
%
%   f : fractions (true, T2-weighted or effective), D : diffusivities

f = f(:);  D = D(:);
Dmean = f'*D;
K0 = 3*(f'*D.^2 - Dmean^2)/Dmean^2;
end
