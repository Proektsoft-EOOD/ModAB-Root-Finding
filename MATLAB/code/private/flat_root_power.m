function [power, h1, h2, unsettled] = flat_root_power(ya, yb, yb0, y, margin, steps, ...
    first_ya, first_yb, first_y, h1, h2, unsettled)
%FLAT_ROOT_POWER Checks if the root is flat, f(x) ~ c*(x - r)^m.
%   It fits this model to the bisection steps: to both ends of the bracket and
%   its midpoint. This needs no other evaluations of f. It is called for the
%   third step in a row that looks flat (STEPS = 3) and the next ones, from the
%   ends a and b to Y. The end dropped by the previous step is b0.
%   POWER is the exponent 1/m that makes the function linear at the root, or 1
%   if it is not certain: the last three exponents must settle within 5 % (less
%   after each return to bisection). Those of a function like x^3 - c, which
%   looks flat only from far away, drift. It finds a steep root too (POWER > 1),
%   if the bisection steps get to it first.
%   FIRST_YA, FIRST_YB and FIRST_Y are the ordinates of the first step in the
%   row: both ends and the midpoint. H1 and H2 are the exponents fitted to the
%   last two steps. UNSETTLED counts the steps with exponents that did not settle.
power = 1;
[p, q] = ratios(ya, yb, y);
if ~(p > q && q > 0 && p > 1 && isfinite(p)) % Out of range
    return;
end
if steps == 3
    h1 = 0; % Fitted only if the next two agree
    h2 = fit_exponent(log(yb0 / yb), log(-ya / yb));
end
lnp = log(p);
lnq = log(q);
h = fit_exponent(lnp, lnq);
limit = 0.05 * margin * h;
d2 = abs(h - h2);
if h1 == 0 && d2 <= limit
    [p1, q1] = ratios(first_ya, first_yb, first_y);
    h1 = fit_exponent(log(p1), log(q1));
end
d1 = abs(h2 - h1);
h1 = h2;
h2 = h;
% For a pure power, both differences are just errors of the fit
if ~(d2 <= limit && d2 <= d1 + 3e-3 * h) % Not settled. Also for NaN, if the ratios overflow.
    unsettled = unsettled + 1;
    return;
end
if ~(h > 0 && h <= 12) % Larger exponents belong to jumps, or to functions like a logarithm
    return;
end
% After each return to bisection, m must be closer to an odd number. If it is neither odd, nor a
% multiple of 1/2, as for x*|x|, it needs a more exact fit.
if h > 1 % A steep root
    estimate = h;
else
    estimate = 1 / h;
end
m = snap_exponent(estimate, d2 / h, margin);
if m == 0
    refined = refine_exponent(lnp, lnq, h);
    if refined > 0 && refined <= 12
        power = refined;
    end
    return;
end
if h > 1
    power = m;
else
    power = 1 / m;
end
% Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
% sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with different constants on its
% two sides.
if max(d1, d2) < 0.003 * h && abs(m - estimate) > 0.01 * m
    refined = refine_exponent(lnp, lnq, h);
    if refined > 0 && refined <= 12 && abs(refined - power) > 0.01 * power
        power = refined;
    end
end
end

function [p, q] = ratios(ya, yb, y)
% The ordinates at the ends of a bracket relative to that of its midpoint: p for the end on the
% same side of the root as the midpoint and q for the opposite one
if (ya < 0) == (y < 0)
    p = ya / y;
    q = -yb / y;
else
    p = yb / y;
    q = -ya / y;
end
end
