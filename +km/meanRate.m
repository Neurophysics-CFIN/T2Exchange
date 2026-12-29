function r = meanRate(R, f, D)
%MEANRATE  Mean exchange rate that sets the initial kurtosis decay (eq:Rapp).
%
%   r = km.meanRate(R, f, D)
%
%       r = sum_{m~=n} (D_m - D_n)^2 R(m,n) f(n) / (2 Var_f(D))
%
%   With the true (R, f) this is the ordinary rate R_KM. With the effective
%   (Rh, p) from km.effective it is the apparent rate R~_KM.

f = f(:);  D = D(:);
varD = f'*D.^2 - (f'*D)^2;
r = sum((D - D').^2 .* R .* f', 'all') / (2*varD);   % the diagonal has weight 0
end
