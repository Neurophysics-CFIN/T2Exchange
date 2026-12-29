function [m1, m2] = step2(m1, m2, dt, RKM, f1, g1, g2)
%STEP2  Propagate two exchanging compartments over a time dt with constant rates.
%
%   [m1, m2] = km.step2(m1, m2, dt, RKM, f1, g1, g2)
%
%   Solves d[m1;m2]/dt = A [m1;m2] exactly, with
%
%       A = [ -k21-g1    k12    ]     k21 = (1-f1)*RKM   (rate 1 -> 2)
%           [   k21    -k12-g2  ]     k12 =    f1 *RKM   (rate 2 -> 1)
%
%   g1, g2 are the total decay rates, relaxation plus diffusion: G + q^2*D.
%   All inputs may be arrays of compatible size, so that many b-values and
%   orientations are propagated at once, much faster than calling EXPM.
%
%   Method (Cayley-Hamilton, Appendix C of the paper): write A = h*I + B with
%   B traceless, so that B^2 = s^2*I and
%       expm(A*dt) = exp(h*dt) * [cosh(s*dt)*I + sinh(s*dt)/s * B].

k21 = (1-f1)*RKM;
k12 = f1*RKM;

h = -(k21 + k12 + g1 + g2)/2;             % half the trace of A
d =  (k12 - k21 + g2 - g1)/2;             % B(1,1) = -B(2,2)
s = sqrt(d.^2 + k12*k21);

E  = exp(h.*dt);
C  = cosh(s.*dt);
Sh = sinh(s.*dt)./s;                      % sinh(s*dt)/s ...
if any(s(:) == 0)                         % ... which tends to dt when s -> 0
    isZero = (s == 0) & true(size(Sh));
    dtAll  = dt.*ones(size(Sh));
    Sh(isZero) = dtAll(isZero);
end

m1new = E.*((C + d.*Sh).*m1 + k12*Sh.*m2);
m2    = E.*((C - d.*Sh).*m2 + k21*Sh.*m1);
m1    = m1new;
end
