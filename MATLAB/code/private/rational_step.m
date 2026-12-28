function x = rational_step(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight)
%RATIONAL_STEP Root of f(x) = (x - r)/(p*x^2 + q*x + s) through four points.
%   The points are the ends of the bracket a (with its WEIGHT) and b, and the
%   points a0, b0 dropped last beyond them. A point at infinity turns it into
%   the 3-point model with p = 0. Distances are relative to the bracket width
%   and ordinates to fa - fb, so the scale does not matter. The result can be
%   NaN, or outside the bracket.
fa = ya * weight;
fb = yb;
if abs(fa) < abs(fb) % Measure from the end with the smaller ordinate
    t = xa; xa = xb; xb = t;
    t = ya; ya = yb; yb = t;
    t = xa0; xa0 = xb0; xb0 = t;
    t = ya0; ya0 = yb0; yb0 = t;
    t = fa; fa = fb; fb = t;
end
w = xa - xb;
k = 1 / (fa - fb);
gb = fb * k; % Within [-1/2, 0)
step = w * gb; % The secant step. It cannot overflow.
agb = abs(gb);
if ~(agb >= realmin && agb <= realmax) % fa - fb or fb * k is out of range
    if k == 0 % fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
        if isinf(fa)
            x = NaN;
        else
            x = xb - w * (0.5 * fb / (0.5 * fa - 0.5 * fb));
        end
        return;
    end
    if ~isfinite(k) % fa - fb is subnormal: plain secant
        x = xb - w * (fb / (fa - fb));
        return;
    end
    t = w * k; % fb * k has underflowed: multiply by the width first
    if isfinite(t)
        step = t * fb;
    end
end
u = w / (xb - xb0);
v = w / (xa0 - xa); % 0 for a point at infinity
dy = ya - yb;
db = dy - (yb - yb0) * u;
da = (ya0 - ya) * v - dy;
% The curvature does not change sign: da and db have the same sign
if u == 0 || v == 0 || (da < 0 && db < 0) || (da > 0 && db > 0)
    ga = fa * k;
    ga0 = ya0 * k;
    gb0 = yb0 * k;
    ca = ga0 * u * (1 + v);
    cb = gb0 * v * (1 + u);
    dga = ga - ga0;
    % The step in units of the secant step
    s = -(cb * dga * (1 + v) + ca * (ga - gb0)) / ...
         (cb * (gb * dga * v + ga0) + ca * (ga * (gb0 - gb) * u + gb0));
    if isfinite(s)
        if s < 0.3
            s = 0.3;
        elseif s > 1.7
            s = 1.7;
        end
        step = step * s;
    end
end
x = xb - step;
end
