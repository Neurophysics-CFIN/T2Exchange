function c = twoComp(RKM, f1, dG, te)
%TWOCOMP  Closed forms for two compartments (eq:two, eq:Rtwo, eq:rho).
%
%   c = km.twoComp(RKM, f1, dG, te)
%
%   RKM : true exchange rate (1/ms)
%   f1  : true fraction of compartment 1
%   dG  : relaxation rate difference 1/T2_1 - 1/T2_2 (1/ms)
%   te  : echo time (ms)
%   Inputs may be arrays of compatible size. Only the products RKM*te and
%   dG*te matter, so dimensionless input works too.
%
%   c.Lambda : sqrt(RKM^2 + 2 RKM dG (f2-f1) + dG^2)
%   c.rho    : ratio of survival weights a1(te/2)/a2(te/2)
%   c.p1     : effective fraction of compartment 1
%   c.ratio  : apparent / true exchange rate, R~_KM/R_KM
%   c.Rapp   : apparent exchange rate R~_KM
%   c.ftilde1: T2-weighted fraction without exchange (eq:ftilde)

f2 = 1 - f1;
c.Lambda = sqrt(RKM.^2 + 2*RKM.*dG.*(f2-f1) + dG.^2);
T        = tanh(c.Lambda.*te/4);
c.rho    = (c.Lambda + (RKM-dG).*T) ./ (c.Lambda + (RKM+dG).*T);
c.p1     = f1.*c.rho.^2 ./ (f1.*c.rho.^2 + f2);
c.ratio  = f1.*c.rho + f2./c.rho;
c.Rapp   = RKM.*c.ratio;
c.ftilde1 = f1 ./ (f1 + f2.*exp(dG.*te));
end
