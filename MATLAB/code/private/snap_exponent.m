function s = snap_exponent(m, err, margin)
%SNAP_EXPONENT Rounds the exponent M to a likely value, or gives 0.
%   This is an odd number within 10 % of M, or a multiple of 1/2, if M is that
%   close to it. A smooth function that changes its sign has an odd m, and its
%   inverse an odd 1/m. ERR is the relative error of M.
s = 2 * round(0.5 * (m - 1)) + 1;
if abs(m - s) <= 0.1 * margin * s
    return;
end
halves = round(2 * m);
if abs(2 * m - halves) <= (err + 2e-3) * halves
    s = 0.5 * halves;
else
    s = 0;
end
end
