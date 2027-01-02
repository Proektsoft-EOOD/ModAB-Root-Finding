function h = fit_steep_exponent(p, q, c)
%FIT_STEEP_EXPONENT Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c.
%   The power function then passes through both ends of the bracket and the
%   point b between them. P and Q are the ordinates at the ends on the side of
%   b and on the opposite one, relative to that of b. C is the width of the
%   bracket relative to the distance from b to the opposite end. H is NaN if no
%   such exponent up to 12 is found.
%   The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1.
%   Its residual F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the
%   exponential is at most 1 and known at h = 1. The first crossing, on the
%   rising branch, is found by Halley's method.
%   The result is an estimate, and it is used only if two steps agree. If
%   q > p, there are two such h or none. A near miss at the maximum of F may
%   also give a result.
h = NaN;
if ~(p > 1 && q > 0 && c > 1 && p <= realmax && q <= realmax && c <= realmax)
    return;
end
% The left side cannot reach c. These bounds need no logarithms and reject most steps at kinks
% and jumps.
if q >= p
    if c >= 1 + p / q % The left side is below 1 + (p/q)^h <= 1 + p/q
        return;
    end
elseif p < 2
    p4 = p * p;
    p4 = p4 * p4;
    if p4 * p4 * p4 < c % The left side is at most p^h <= p^12
        return;
    end
end
if q > 1
    a = log(p / q);
    b = log(q);
    s = c - 1;
    v = c;
    t = 1 / q;
else
    a = log(p);
    b = -log(q);
    s = c;
    v = c - 1;
    t = q;
end
z = 1; % The exponent h, with t = exp(-b*h)
for i = 1:8
    u = v * t;
    w = s + u;
    if ~isfinite(w)
        return;
    end
    d = a + b * (u / w); % F'
    if d <= 0 % Beyond the maximum
        return;
    end
    g = log(w) - a * z; % -F
    if i == 1 && g <= 0 % m > 1
        return;
    end
    k = b * b * (u / w) * (s / w); % -F''
    d2 = d * d;
    if d2 == 0
        return;
    end
    % The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
    dz = g * d / max(d2 - 0.5 * g * k, 0.5 * d2);
    z = min(z + dz, 4 * z);
    if ~(z >= 1 && z <= 12) % Also for NaN
        return;
    end
    if abs(dz) < 0.02 * z % The stop is heuristic
        h = z;
        return;
    end
    t = exp(-b * z);
end
end
