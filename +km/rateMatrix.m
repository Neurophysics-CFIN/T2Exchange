function R = rateMatrix(RKM, f1)
%RATEMATRIX  Two-compartment transition rate matrix from the mean exchange rate.
%
%   R = km.rateMatrix(RKM, f1)
%
%   RKM : mean exchange rate = sum of the two transition rates (1/ms)
%   f1  : water fraction of compartment 1 (f2 = 1 - f1)
%   R   : 2x2 matrix, R(m,n) = rate of transfer FROM compartment n TO m.
%
%   Columns sum to zero (exchange conserves magnetisation), and R*f = 0
%   (equilibrium), which for two compartments implies detailed balance.

f2 = 1 - f1;
R  = RKM * [-f2,  f1
             f2, -f1];
end
