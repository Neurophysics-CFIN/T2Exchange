function [x, resnorm, residual, exitflag] = leastSquares(model, data, starts, lb, ub, scale, tol)
%LEASTSQUARES  Bounded nonlinear least squares, best of several starting points.
%
%   [x, resnorm, residual, exitflag] = fitting.leastSquares(model, data, starts, lb, ub, scale, tol)
%
%   model  : function handle, model(x) returns a vector like data
%   data   : column vector to fit
%   starts : one starting point per row
%   lb, ub : bounds (row vectors)
%   scale  : typical size of each parameter. The optimiser works on x./scale,
%            so that all parameters are of order one
%   tol    : tolerance (default 1e-13; use a larger value for noisy data)
%
%   x, resnorm, residual, exitflag : solution with the smallest sum of squares.
%   Requires the Optimization Toolbox (lsqnonlin).

if nargin < 7, tol = 1e-13; end
opts = optimoptions('lsqnonlin', 'Display','off', ...
    'FunctionTolerance',tol, 'StepTolerance',tol, 'OptimalityTolerance',tol, ...
    'MaxIterations',1000, 'MaxFunctionEvaluations',1e4);

cost    = @(u) reshape(model(u.*scale) - data, [], 1);
resnorm = Inf;
for i = 1:size(starts,1)
    [u, rn, res, flag] = lsqnonlin(cost, starts(i,:)./scale, lb./scale, ub./scale, opts);
    if rn < resnorm
        x = u.*scale;  resnorm = rn;  residual = res;  exitflag = flag;
    end
end
end
