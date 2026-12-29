function c = shades(baseColor, n)
%SHADES  n colours from a light to a dark version of baseColor (n x 3).
%
%   c = plots.shades(baseColor, n)      for curves ordered by a parameter

anchors = [0.45*baseColor + 0.55;  baseColor;  0.4*baseColor];
c = interp1([0 0.55 1], anchors, linspace(0, 1, n));
end
