function m = ricianMean(A, sigma)
%RICIANMEAN  Mean of the magnitude of a signal A with complex Gaussian noise.
%
%   m = fitting.ricianMean(A, sigma)
%
%   sigma is the noise standard deviation in each of the real and imaginary
%   channels. Exponentially scaled Bessel functions avoid overflow.

x = A.^2./(4*sigma.^2);
m = sigma*sqrt(pi/2) .* ((1 + 2*x).*besseli(0,x,1) + 2*x.*besseli(1,x,1));
end
