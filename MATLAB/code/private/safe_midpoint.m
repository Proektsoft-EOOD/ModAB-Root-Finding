function x = safe_midpoint(x1, x2)
%SAFE_MIDPOINT Midpoint of [x1, x2] that does not overflow for large x1 + x2.
x = 0.5 * x1 + 0.5 * x2;
end
