function s = is_near_linear(y1, y2, y3, margin)
%IS_NEAR_LINEAR Compares the midpoint value y3 with that of the chord.
%   The more symmetric the bracket, the larger the allowed deviation.
%   Infinite values fail the test.
dy = y2 - y1;
ym = 0.5 * (y1 + y2);
r = 1 - abs(ym / dy);
k = margin * r * r;
s = isfinite(dy) && abs(ym - y3) < k * abs(ym) + k * abs(y3);
end
