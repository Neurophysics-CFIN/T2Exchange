function a = survival(R, G, t)
%SURVIVAL  Survival weights a(t) = exp(t*M')*1, with M = R - diag(G)  (eq:a).
%
%   a = km.survival(R, G, t)
%
%   a(n) is the fraction of the magnetisation that starts in compartment n
%   and survives relaxation for a time t, wherever it ends up.
%
%   R : transition rate matrix (1/ms), G : relaxation rates 1/T2 (1/ms), t : time (ms)

M = R - diag(G);
a = expm(t*M') * ones(numel(G),1);
end
