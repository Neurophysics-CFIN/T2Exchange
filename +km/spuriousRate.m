function r = spuriousRate(f, G, D, te, dte_dDelta)
%SPURIOUSRATE  Apparent exchange rate caused by an echo time that follows Delta.
%
%   r = km.spuriousRate(f, G, D, te, dte_dDelta)      (eq:spur)
%
%   Two compartments WITHOUT exchange. f, G, D are 2-vectors (fractions,
%   relaxation rates in 1/ms, diffusivities); r in 1/ms.

ft = f(:).*exp(-te*G(:));  ft = ft/sum(ft);        % T2-weighted fractions
D  = D(:);
dlnK0_dte = (G(1)-G(2)) * (ft(1)*D(1) - ft(2)*D(2)) / (ft'*D);
r = -3 * dlnK0_dte * dte_dDelta;
end
