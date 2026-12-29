function S = signalExact(R, f, G, D, b, Delta, te)
%SIGNALEXACT  Karger signal with compartmental T2, narrow pulses (eq:exact).
%
%   S = km.signalExact(R, f, G, D, b, Delta, te)
%
%       S = 1' * expm(tau*M) * expm(Delta*M - b*diag(D)) * expm(tau*M) * f
%
%   with M = R - diag(G) and tau = (te - Delta)/2: free relaxation, diffusion
%   encoding, free relaxation. Any number of compartments; S = 1 at te = 0.
%
%   R : rates (1/ms), f : fractions, G : 1/T2 (1/ms), D : diffusivities (um^2/ms)
%   b : one or more b-values (ms/um^2), Delta : diffusion time (ms), te : echo time (ms)

M = R - diag(G);
P = expm((te-Delta)/2 * M);          % free relaxation before and after encoding
S = zeros(size(b));
for i = 1:numel(b)
    S(i) = sum(P * expm(Delta*M - b(i)*diag(D)) * P * f(:));
end
end
