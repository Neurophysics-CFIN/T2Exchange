function [x, w] = gaussLegendre(n)
%GAUSSLEGENDRE  Gauss-Legendre nodes and weights on [0, 1] (row vectors).
%
%   [x, w] = km.gaussLegendre(n)      integral_0^1 g(x) dx ~ sum(w.*g(x))
%
%   Golub-Welsch: the nodes are the eigenvalues of the Jacobi matrix of the
%   Legendre polynomials. The last result is kept, since fits call this
%   function many times with the same n.

persistent nLast xLast wLast
if isempty(nLast) || nLast ~= n
    k = 1:n-1;
    offDiag = k./sqrt(4*k.^2 - 1);
    [V, L]  = eig(diag(offDiag,1) + diag(offDiag,-1), 'vector');
    [L, order] = sort(L);
    xLast = (L' + 1)/2;                 % map [-1, 1] to [0, 1]
    wLast = V(1,order).^2;              % weights, sum = 1
    nLast = n;
end
x = xLast;  w = wLast;
end
