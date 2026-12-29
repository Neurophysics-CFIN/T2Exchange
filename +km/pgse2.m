function S = pgse2(RKM, f1, G, D1, D2, prot, nSub)
%PGSE2  Two-compartment Karger signal for a pulsed-gradient sequence (eq:km).
%
%   S = km.pgse2(RKM, f1, G, D1, D2, prot, nSub)
%
%   RKM   : exchange rate (1/ms),  f1 : fraction of compartment 1
%   G     : [G1 G2] relaxation rates (1/ms); [0 0] for a relaxation-free model
%   D1,D2 : diffusivities along the gradient. Row = shell or a single row used
%           for all shells; columns = e.g. neurite orientations
%   prot  : protocol, column vectors with one row per shell:
%           .b (ms/um^2), .Delta, .delta, .te (ms)
%   nSub  : sub-intervals per gradient lobe (only used when delta > 0)
%   S     : signal, one row per shell, not normalised (S = 1 at te = b = 0)
%
%   Rectangular lobes of duration delta, leading edges separated by Delta,
%   placed symmetrically about te/2. The wave vector q(t) ramps up during the
%   first lobe, is constant, and ramps down during the second:
%
%       |-- t1 --|- delta -|- Delta-delta -|- delta -|-- t1 --|
%
%   During the ramps q^2(t) is replaced by its mean over each sub-interval.
%   delta = 0 gives narrow pulses, i.e. exactly eq:exact.

t1 = (prot.te - prot.Delta - prot.delta)/2;       % free relaxation, each side
if any(t1 < 0), error('km:pgse2', 'The gradient pulses do not fit within te.'); end

q2 = prot.b ./ (prot.Delta - prot.delta/3);       % plateau value of q^2
evolve = @(m1,m2,dt,q2) km.step2(m1, m2, dt, RKM, f1, G(1)+q2.*D1, G(2)+q2.*D2);

% Mean of (q/q_plateau)^2 over sub-interval j of the ramp: integral of x^2
j = 1:nSub;
rampWeight = (j.^3 - (j-1).^3)/(3*nSub^2);
dt = prot.delta/nSub;
finitePulses = any(prot.delta > 0);

[m1, m2] = km.step2(f1, 1-f1, t1, RKM, f1, G(1), G(2));      % before encoding
if finitePulses
    for w = rampWeight,         [m1, m2] = evolve(m1, m2, dt, w*q2); end   % ramp up
end
[m1, m2] = evolve(m1, m2, prot.Delta - prot.delta, q2);                    % plateau
if finitePulses
    for w = flip(rampWeight),   [m1, m2] = evolve(m1, m2, dt, w*q2); end   % ramp down
end
[m1, m2] = km.step2(m1, m2, t1, RKM, f1, G(1), G(2));        % after encoding

S = m1 + m2;
end
