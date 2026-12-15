function x = safe_secant(x1, y1, x2, y2)
%SAFE_SECANT Secant point of (x1, y1), (x2, y2), clamped to [x1, x2].
%   Falls back to the midpoint when |y1| + |y2| is zero or NaN, or when
%   either residual is infinite; an overflowing sum of finite residuals
%   is halved first.
a = abs(y1);
b = abs(y2);
den = a + b;
if ~(den > 0)
    x = safe_midpoint(x1, x2);
    return;
end

if isinf(den)
    if isinf(a) || isinf(b)
        x = safe_midpoint(x1, x2);
        return;
    end
    a = a * 0.5;
    b = b * 0.5;
    den = a + b;
end

x = (b / den) * x1 + (a / den) * x2;
if x < x1
    x = x1;
elseif x > x2
    x = x2;
end
end
