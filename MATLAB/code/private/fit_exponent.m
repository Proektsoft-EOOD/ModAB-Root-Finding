function h = fit_exponent(lnp, lnq)
%FIT_EXPONENT Solves p^h - q^h = 2 for h = 1/m.
%   This places the root of the power function in the bracket. It takes the
%   logarithms of p and q. The product h*ln(p) depends only on
%   r = ln(q)/ln(p), so a rational function of r replaces the iterations. Its
%   error is below 0.12 % for r <= 0.98. For larger r, the root is within
%   3.5 % of the half width from the midpoint. The error grows there, but the
%   result remains positive and finite.
if ~(lnq > -Inf) || lnp == 0 % A ratio has underflowed, or is 1
    h = NaN;
    return;
end
r = lnq / lnp;
h = (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) / ...
    (lnp * (1 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
end
