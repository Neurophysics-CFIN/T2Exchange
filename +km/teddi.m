function K = teddi(par, T2, prot, xi)
%TEDDI  Single-fibre signal of the no-exchange multi-echo model (Veraart 2018).
%
%   K = km.teddi(par, T2, prot, xi)      inputs as in km.whiteMatter
%
%   Each compartment decays mono-exponentially with its own T2.

Dintra = par(2)*xi.^2;
Dextra = par(4) + (par(3)-par(4))*xi.^2;
K =    par(1) *exp(-prot.te/T2(1)) .* exp(-prot.b.*Dintra) ...
  + (1-par(1))*exp(-prot.te/T2(2)) .* exp(-prot.b.*Dextra);
end
