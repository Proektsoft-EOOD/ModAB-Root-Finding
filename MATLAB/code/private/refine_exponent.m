function h = refine_exponent(lnp, lnq, h)
%REFINE_EXPONENT Makes the exponent from fit_exponent more exact.
%   It takes one step of Halley's method for ln(2 + q^h) - h*ln(p) = 0,
%   limited to 10 times that of Newton's method.
qh = exp(lnq * h);
t = 2 + qh;
g = log(t) - lnp * h;
d = lnp * t - lnq * qh; % The first derivative times -t
d2 = d * d;
k = g * lnq * lnq * qh; % From the second derivative
h = h + g * t * d / (d2 - min(k, 0.9 * d2));
end
