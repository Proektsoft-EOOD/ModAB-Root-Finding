function [power, fits, p1, q1, c1, h1] = steep_root_power(xa, ya, xb, yb, xb0, yb0, margin, ...
    fits, p1, q1, c1, h1)
%STEEP_ROOT_POWER Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1.
%   It fits this model to the interpolation steps: to both ends of the bracket
%   before the step, a and b0, and the point b inside. It is called after an
%   interpolation step that is slow, although the bracket does not lag behind.
%   POWER is the exponent 1/m > 1 that makes the function linear at the root,
%   or 1 if it is not certain: the exponents of two such steps must agree
%   within 5 % (less after each return to bisection).
%   FITS counts the fits made. At the limit, they stop. P1 and Q1 are the
%   ratios of the ordinates at the first step that looks steep. It is fitted
%   only if the next one is. C1 is its ratio of distances and then that of the
%   last such step, or 0 if there is none. H1 is the last exponent fitted, 0 if
%   none was tried, or -1 if the fits failed.
power = 1;
if fits >= 12
    return;
end
c = (xb0 - xa) / (xb - xa);
if ~((yb0 - ya) / (yb - ya) < 0.97 * c) % f does not grow less than linearly from b to b0
    c1 = 0;
    h1 = 0;
    return;
end
p = yb0 / yb;
q = -ya / yb;
if c1 == 0 % The first such step
    p1 = p;
    q1 = q;
else % Fast and closing steps between them are skipped
    fits = fits + 1;
    h = fit_steep_exponent(p, q, c);
    if ~isnan(h)
        if h1 == 0
            h1 = fit_steep_exponent(p1, q1, c1);
        end
        err = abs(h - h1);
        h1 = h;
        if err <= 0.05 * margin * h
            power = snap_exponent(h, err / h, margin);
            % An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
            if power == 0 || (err < 0.001 * h && abs(power - h) > 0.002 * h)
                power = h;
            end
        end
    elseif h1 == 0
        h1 = -1; % The next step has no exponent to agree with, so the first one is never fitted
    end
end
c1 = c;
end
