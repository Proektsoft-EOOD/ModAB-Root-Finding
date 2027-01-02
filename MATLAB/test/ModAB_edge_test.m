function ok = ModAB_edge_test()
%MODAB_EDGE_TEST Edge-case tests for the modAB solver and its helpers.
%   The benchmark suite hardly ever produces a non-finite or overflowing residual,
%   so the overflow/NaN branches of the helpers and of the solver are covered here.
%
%   The reference implementation is in C#/Root/Solvers/RModAB.cs. Every language
%   port is held to the same table.
%   The helpers live in code/private/, which only code/ can see, so the helper
%   checks run with code/private as the current folder.

code_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'code');
addpath(code_dir);
old_dir = cd(fullfile(code_dir, 'private'));
restore_dir = onCleanup(@() cd(old_dir));

passed = 0;
total = 0;
count = 0;
before1 = 1 - eps / 2;
f3 = @(x) (x - 0.25) / (x + 2);
f4 = @(x) (x - 0.25) / (x * x + x + 2);
% rational_step without dropped points
secant = @(x1, y1, x2, y2, weight) rational_step(x1, y1, x2, y2, -Inf, y1, Inf, y2, weight);

    function check(ok, varargin)
        total = total + 1;
        if ok
            passed = passed + 1;
        else
            fprintf(['FAIL ' varargin{1} '\n'], varargin{2:end});
        end
    end

    function ck(name, i, got, want)
        check(isequaln(got, want), '%s[%d]: got%s want%s', name, i, sprintf(' %.17g', got), sprintf(' %.17g', want));
    end

    function ck_near(name, got, want, tol)
        check(abs(got - want) <= tol, '%s: got %.17g want %.17g', name, got, want);
    end

    function ck_root(name, f, a, b, want)
        ck_near(name, modAB_root(f, a, b, 0, 1e-14, 0, 200), want, 1e-13 * max(abs(want), 1));
    end

    function y = skewed(x)
        count = count + 1;
        q = x - 0.3;
        if q < 0
            y = 0.001 * q;
        else
            y = q * (1 + 10000 * q^4);
        end
    end

    function ck_budget(xtol, budget)
        count = 0;
        [x, evals] = modAB_root(@skewed, 0, 1, 0, xtol);
        ck_near(sprintf('skewed %g', xtol), x, 0.3, xtol);
        check(count <= budget && evals == count, 'skewed %g: %d evaluations, returned %d', xtol, count, evals);
    end

    function ck_evals(name, f, a, b, want, budget)
        for swapped = 0:1
            if swapped
                [x, evals] = modAB_root(f, b, a);
            else
                [x, evals] = modAB_root(f, a, b);
            end
            ck_near(name, x, want, 2e-14);
            check(evals <= budget, '%s: %d evaluations', name, evals);
        end
    end

% --- same_sign ---
ck('same_sign', 0, same_sign(1, 2), true);
ck('same_sign', 1, same_sign(-1, -2), true);
ck('same_sign', 2, same_sign(1, -2), false);
ck('same_sign', 3, same_sign(-1, 2), false);
ck('same_sign', 4, same_sign(0, 1), false);
ck('same_sign', 5, same_sign(1, 0), false);
ck('same_sign', 6, same_sign(0, 0), false);
ck('same_sign', 7, same_sign(-0, -1), false);
ck('same_sign', 8, same_sign(NaN, 1), false);
ck('same_sign', 9, same_sign(1, NaN), false);
ck('same_sign', 10, same_sign(NaN, NaN), false);
ck('same_sign', 11, same_sign(Inf, 1), true);
ck('same_sign', 12, same_sign(-Inf, -1), true);
ck('same_sign', 13, same_sign(Inf, -Inf), false);

% --- is_near_linear ---
ck('is_near_linear', 0, is_near_linear(-1, 1, 0, 1), false);
ck('is_near_linear', 1, is_near_linear(-1, 1, 0.5, 1), false);
ck('is_near_linear', 2, is_near_linear(-1, 3, 1, 1), true);
ck('is_near_linear', 3, is_near_linear(-1, 3, 2, 1), true);
ck('is_near_linear', 4, is_near_linear(-1, 3, 2, 0.5), false);
ck('is_near_linear', 5, is_near_linear(-1.7e308, 1.7e308, 0, 1), false);
ck('is_near_linear', 6, is_near_linear(-Inf, 1, 1, 1), false);
ck('is_near_linear', 7, is_near_linear(-Inf, Inf, 1, 1), false);
ck('is_near_linear', 8, is_near_linear(-1, 3, Inf, 1), false);

% --- fit_exponent: f = x^3 in [d - 2, d], with p and q relative to the midpoint d - 1 < 0 ---
ck_near('fit_exponent 0', fit_exponent(log(64), log(8)), 1 / 3, 5e-4); % r = 1/3, m = 3
ck_near('fit_exponent 1', fit_exponent(log(1048576), log(1024)), 0.1, 2e-4); % m = 10
ck('fit_exponent', 2, fit_exponent(log(1e300), log(1e-300)) > 0, true);
ck('fit_exponent', 3, fit_exponent(log(3), -Inf), NaN); % The ratio has underflowed
ck('fit_exponent', 6, fit_exponent(0, log(0.5)), NaN); % p = 1
d = 0.001 * (1:989);
h = zeros(2, numel(d));
for i = 1:numel(d)
    p = (1 + 1 / d(i))^3;
    q = (1 / d(i) - 1)^3;
    h(1, i) = fit_exponent(log(p), log(q));
    h(2, i) = refine_exponent(log(p), log(q), h(1, i));
end
ck_near('fit_exponent 4', max(abs(3 * h(1, d >= 0.035) - 1)), 0, 1.5e-3);
ck('fit_exponent', 5, min(h(1, :)) > 0.2, true);
ck_near('refine_exponent 0', max(abs(3 * h(2, d >= 0.035) - 1)), 0, 1e-5);
ck('refine_exponent', 1, min(h(2, :)) > 0.2, true);

% --- signed_power and inverse_power ---
ck_near('signed_power 0', signed_power(-8, 1 / 3, 0), -2, 1e-14);
ck_near('signed_power 1', signed_power(8, 3, log(4)), 8, 1e-13); % (8/4)^3
ck('signed_power', 2, signed_power(1e-300, 12, 0), 5e-324); % Not 0: the sign is kept
ck('signed_power', 3, signed_power(-1e-300, 12, 0), -5e-324);
ck('signed_power', 4, signed_power(-Inf, 3, 0), -Inf);
ck('signed_power', 5, signed_power(-1e200, 3, 0), -Inf);
ck_near('inverse_power 0', inverse_power(-8, 1 / 3, log(4)), -8, 1e-13); % 8^(1/3)*4
ck_near('inverse_power 1', inverse_power(signed_power(1e300, 5, log(2e300)), 0.2, log(2e300)) / 1e300, 1, 1e-13);
ck('inverse_power', 2, inverse_power(-1e-300, 12, 0), -5e-324);

% --- snap_exponent ---
ck('snap_exponent', 0, snap_exponent(3.2, 0, 1), 3); % Within 10 % of an odd number
ck('snap_exponent', 1, snap_exponent(3.2, 0, 0.5), 0); % Stricter margin
ck('snap_exponent', 2, snap_exponent(2, 0, 1), 2); % Multiples of 1/2
ck('snap_exponent', 3, snap_exponent(2.501, 0, 1), 2.5);
ck('snap_exponent', 4, snap_exponent(2.3, 0, 1), 0);
ck('snap_exponent', 5, snap_exponent(2.3, 0.1, 1), 2.5); % A larger error of the fit allows more

% --- fit_steep_exponent ---
% f = sign(x)*|x|^(1/3) at a = -1, b = 0.5, b0 = 2, and at a = -2, b = 0.5, b0 = 1, where q > p
cbrt = @(x) sign(x) * abs(x)^(1 / 3);
ck_near('fit_steep_exponent 0', fit_steep_exponent(cbrt(4), cbrt(2), 2), 3, 6e-3);
ck_near('fit_steep_exponent 1', fit_steep_exponent(cbrt(2), cbrt(4), 1.2), 3, 6e-2);
ck_near('fit_steep_exponent 2', fit_steep_exponent(4^0.1, 2^0.1, 2), 10, 2e-2);
ck('fit_steep_exponent', 3, fit_steep_exponent(64, 8, 2), NaN); % m = 3: a flat root
ck('fit_steep_exponent', 4, fit_steep_exponent(4, 2, 2), NaN); % m = 1
ck('fit_steep_exponent', 5, fit_steep_exponent(4^0.05, 2^0.05, 2), NaN); % 1/m = 20
ck('fit_steep_exponent', 6, fit_steep_exponent(0.5, 2, 2), NaN); % Out of range
ck('fit_steep_exponent', 7, fit_steep_exponent(2, -1, 2), NaN);
ck('fit_steep_exponent', 8, fit_steep_exponent(2, 1, 1), NaN);
ck('fit_steep_exponent', 9, fit_steep_exponent(Inf, 2, 2), NaN);
ck('fit_steep_exponent', 10, fit_steep_exponent(2, Inf, 2), NaN);
ck('fit_steep_exponent', 11, fit_steep_exponent(NaN, 2, 2), NaN);
ck('fit_steep_exponent', 12, fit_steep_exponent(1e300, 1e-300, 2), NaN); % Both powers underflow
% The error for m from 0.1 to 0.9, the root at 0, a = -1, and all b and b0 = 2*b, where p > q
err = 0;
for m = 0.1:0.1:0.9
    for xb = 1.11:0.1:10.91
        h = fit_steep_exponent(2^m, (1 / xb)^m, (2 * xb + 1) / (xb + 1));
        if isnan(h)
            err = 1;
        end
        err = max(err, abs(m * h - 1));
    end
end
ck_near('fit_steep_exponent 13', err, 0, 2e-3);
% Steps without an exponent are found before any logarithm: those at a jump, with p > q or not
ck('fit_steep_exponent', 14, fit_steep_exponent(1.001, 1.0005, 1.9), NaN);
ck('fit_steep_exponent', 15, fit_steep_exponent(1.001, 1.5, 2.5), NaN);
% A step of a power function with m >= 0.1 and p > q always has one, wherever a, b and b0 are
rejected = 0;
for m = 0.1:0.1:0.9
    for xb = 0.2:0.2:9.8
        for xb0 = xb * (1.2:0.2:10.8)
            p = (xb0 / xb)^m;
            q = (1 / xb)^m;
            if p > q && ~(abs(m * fit_steep_exponent(p, q, (xb0 + 1) / (xb + 1)) - 1) < 1e-3)
                rejected = rejected + 1;
            end
        end
    end
end
ck('fit_steep_exponent', 16, rejected, 0);

% --- steep_root_power ---
% s holds the number of fits, the first p and q, and the last c and h
start = zeros(1, 5);
% Two steps in a row that fit the cube root: the first one is only stored
[power, s1] = steep(-1, -1, 0.5, cbrt(0.5), 2, cbrt(2), start);
ck('steep_root_power', 0, power, 1);
[power, s] = steep(-1, -1, 0.25, cbrt(0.25), 0.5, cbrt(0.5), s1);
ck('steep_root_power', 1, power, 3);
% A step that does not look steep starts over
[power, s] = steep(-1, -1, 0.25, 0.25, 0.5, 0.5, s);
ck('steep_root_power', 2, [power, s(4), s(5)], [1, 0, 0]);
[power, s] = steep(-1, -1, 0.5, cbrt(0.5), 2, cbrt(2), s);
ck('steep_root_power', 3, power, 1);
% An exponent that is neither odd, nor a multiple of 1/2, is used as fitted: m = 0.44
[~, s] = steep(-1, -1, 0.5, 0.5^0.44, 2, 2^0.44, start);
ck_near('steep_root_power 4', steep(-1, -1, 0.25, 0.25^0.44, 0.5, 0.5^0.44, s), 1 / 0.44, 2e-2);
% A fit that fails is not paired with the step before it, which is then not fitted at all
[power, s] = steep(0, -1.0005, 1, 1, 1.9, 1.001, s1);
ck('steep_root_power', 5, [power, s(5)], [1, -1]);
[power, s] = steep(-1, -1, 0.5, cbrt(0.5), 2, cbrt(2), s);
ck('steep_root_power', 6, power, 1);
ck('steep_root_power', 7, steep(-1, -1, 0.25, cbrt(0.25), 0.5, cbrt(0.5), s), 3);
% An exponent that repeats within 0.1 % is not rounded to an odd number more than 0.2 % away
[~, s] = steep(-1, -1, 0.5, 0.5^0.3125, 2, 2^0.3125, start);
ck_near('steep_root_power 8', steep(-1, -1, 0.25, 0.25^0.3125, 0.5, 0.5^0.3125, s), 3.2, 4e-3);
% The fits stop at the limit
ck('steep_root_power', 9, steep(-1, -1, 0.25, cbrt(0.25), 0.5, cbrt(0.5), [12, s1(2:5)]), 1);

% --- flat_root_power: x^3 at the third step in [-1, 2], [-1, 0.5], [-0.25, 0.5] ---
[power, h1, h2, unsettled] = flat_root_power(1/8, -1/64, -1, 1/512, 1, 3, -1, 8, 1/8, 0, 0, 0);
ck('flat_root_power', 0, [power, unsettled], [1/3, 0]);
ck_near('flat_root_power 1', max(abs([h1, h2] - 1/3)), 0, 5e-4);
% The exponents do not agree: 1 more that did not settle
[power, ~, ~, unsettled] = flat_root_power(1/8, -1/64, -1000, 1/512, 1, 3, -1, 8, 1/8, 0, 0, 5);
ck('flat_root_power', 2, [power, unsettled], [1, 6]);
% Out of range
[power, ~, ~, unsettled] = flat_root_power(-1, 3, -5, 4, 1, 3, -1, 8, 1/8, 0, 0, 5);
ck('flat_root_power', 3, [power, unsettled], [1, 5]);

% --- rational_step without dropped points: the plain secant, overflow- and NaN-safe ---
ck('secant', 0, secant(0, -1, 1, 1, 1), 0.5);
ck('secant', 1, secant(0, -1, 1, 3, 1), 0.25);
ck('secant', 2, secant(0, -1e308, 1, 1e308, 1), 0.5);
ck('secant', 3, secant(0, -1.7e308, 1, 1.7e308, 1), 0.5);
% An infinite ordinate gives NaN, for which the solver takes the midpoint
ck('secant', 4, secant(0, Inf, 1, -1, 1), NaN);
ck('secant', 5, secant(0, -1, 1, Inf, 1), NaN);
ck('secant', 6, secant(0, -Inf, 1, Inf, 1), NaN);
ck('secant', 7, secant(0, NaN, 1, 1, 1), NaN);
ck('secant', 8, secant(0, -1e-300, 1, 1e300, 1), 0);
ck('secant', 9, secant(0, -1e300, 1, 1e-300, 1), 1);
ck('secant', 10, secant(1e308, -1, 1.7e308, 1, 1), 1.35e308);
% Subnormal fa - fb, the weight of a, and a weight that has underflowed
ck('secant', 11, secant(0, -5e-324, 1, 5e-324, 1), 0.5);
ck('secant', 12, secant(0, -1, 1, 1, 0.5), 1 / 3);
ck('secant', 13, secant(0, -1, 1, 1, 0), 0);

% --- next_after ---
ck('next_after', 0, next_after(1, 0), before1);
ck('next_after', 1, next_after(1, 2), 1 + eps);
ck('next_after', 2, next_after(-1, 0), -before1);
ck('next_after', 3, next_after(-1, -2), -1 - eps);
ck('next_after', 4, next_after(0, 1), 5e-324);
ck('next_after', 5, next_after(0, -1), -5e-324);
ck('next_after', 6, next_after(5e-324, -1), 0);

% --- rational_step ---
% (x - 0.25)/(x + 2) through 3 points, and (x - 0.25)/(x^2 + x + 2) through 4 points
ck_near('3 points, right', rational_step(0, f3(0), 1, f3(1), -Inf, f3(0), 2, f3(2), 1), 0.25, 1e-15);
ck_near('3 points, left', rational_step(0, f3(0), 1, f3(1), -1, f3(-1), Inf, f3(1), 1), 0.25, 1e-15);
ck_near('4 points', rational_step(0, f4(0), 0.5, f4(0.5), -0.25, f4(-0.25), 0.75, f4(0.75), 1), 0.25, 1e-15);
ck_near('4 points, swapped', rational_step(0.5, f4(0.5), 0, f4(0), 0.75, f4(0.75), -0.25, f4(-0.25), 1), 0.25, 1e-15);
% The curvature changes sign: the plain secant
ck_near('inflection', rational_step(-1, -1, 2, 8, -2, -8, 3, 27, 1), -2 / 3, 1e-15);
% The step is kept within 0.3 to 1.7 of the secant step, which is 0.5 here
ck_near('clamp, long', rational_step(0, -1, 1, 1, -Inf, -1, 2, 1, 1), 1 - 1.7 * 0.5, 1e-15);
ck_near('clamp, short', rational_step(0, -1, 1, 1, -Inf, -1, 1.01, 1e6, 1), 1 - 0.3 * 0.5, 1e-15);
% The model has no root: its denominator is 0 and the ratio is infinite. The plain secant
ck('no root', 0, rational_step(0, -2, 1, 2, -1, -0.25, 1.5, 16, 1), 0.5);
ck('no root', 1, rational_step(0, -2, 1, 2, -0.5, -16, 2, 0.25, 1), 0.5);

% --- closing_step: the new point and threshold ---
% At b: eps/2 inside
[x, threshold] = closing_step(1, 0, -1, 1, -Inf, -1, 0.25, 4);
ck('closing_step', 0, [x, threshold], [0.875, 4]);
% Within eps/2 of a, but not on it: kept
[x, threshold] = closing_step(0.0625, 0, -1, 1, -Inf, -1, 0.25, 4);
ck('closing_step', 1, [x, threshold], [0.0625, 4]);
% On a: eps/2 inside, and the threshold is lowered
[x, threshold] = closing_step(0, 0, -1, 1, -Inf, -1, 0.25, 4);
ck('closing_step', 2, [x, threshold], [0.125, 0.25]);
% At a: the secant step through a and the point dropped beyond it, if longer
[x, threshold] = closing_step(0.0625, 0, -1, 1, -0.5, -2, 0.25, 4);
ck('closing_step', 3, [x, threshold], [0.5, 0.25]);
% eps/2 is lost to rounding: the next number inside, which is a when there are none
[x, threshold] = closing_step(1, 0, -1, 1, -Inf, -1, 0, 4);
ck('closing_step', 4, [x, threshold], [before1, 4]);
[x, threshold] = closing_step(1, before1, -1, 1, -Inf, -1, 0, 4);
ck('closing_step', 5, [x, threshold], [before1, 4]);

cd(old_dir);

% --- the solver: overflow and infinite residuals ---
% x1 + x2 overflows
ck_root('overflowing bracket', @(x) x * 1e-308 - 1.2, 1e308, 1.7e308, 1.2e308);
% |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite
ck_root('hump', @(x) pick(x <= 0, realmax * (-0.2 + 1.2 * (x + 1)), realmax * (1 - 0.2 * x)), -1, 1, -5 / 6);
% y2 - y1 overflows: switching is disabled until the residuals shrink
ck_root('y2 - y1 overflow', @(x) 1.7e308 * tanh(10 * (x - 0.3)), -1, 1, 0.3);
% Infinite residuals at one or both ends of the bracket
ck_root('inf left', @(x) pick(x < -0.5, -Inf, x - 0.1), -1, 1, 0.1);
ck_root('inf both', @(x) pick(x < -0.5, -Inf, pick(x > 0.9, Inf, x - 0.1)), -1, 1, 0.1);
% Subnormal residuals: the ordinates underflow towards zero
ck_root('subnormal', @(x) 1e-300 * (x^3 - 0.2), -1, 1, 0.2^(1 / 3));
% The bracket spans the whole range: its width overflows
ck_root('infinite width', @(x) atan(x - 3), -1.7e308, 1.7e308, 3);
% The weight of the retained end, and then the residual, underflow
ck_root('tiny residuals', @(x) pick(x > 0.3, 5e-324, -5e-324), -1, 1, 0.3);

% --- the solver: no root, no convergence, and exact cases ---
% No sign change
ck('solver', 0, modAB_root(@(x) x * x + 1, -1, 1, 0, 1e-14, 0, 200), NaN);
ck('solver', 1, modAB_root(@(x) x, -Inf, 1, 0, 1e-14, 0, 200), NaN);
ck('solver', 2, modAB_root(@(x) x, -1, Inf, 0, 1e-14, 0, 200), NaN);
ck('solver', 3, modAB_root(@(x) x, NaN, 1, 0, 1e-14, 0, 200), NaN);
ck('solver', 4, modAB_root(@(x) pick(x > 0.9, NaN, x), -1, 1, 0, 1e-14, 0, 200), NaN);
ck('solver', 5, modAB_root(@(x) pick(abs(x) < 0.5, NaN, x), -1, 1.5, 0, 1e-14, 0, 200), NaN);
% Out of iterations
ck('solver', 6, modAB_root(@(x) x^3 - 0.2, 0, 1, 0, 1e-14, 0, 3), NaN);
% Roots at the ends
ck('solver', 7, modAB_root(@(x) x, 0, 1, 0, 1e-14, 0, 200), 0);
ck('solver', 8, modAB_root(@(x) x, -1, 0, 0, 1e-14, 0, 200), 0);
% No numbers left inside the bracket
ck('solver', 9, modAB_root(@(x) x * x - 2, 1, 2, 0, 0, 0, 200), NaN);
ck_near('reversed bracket', modAB_root(@(x) x^3 - 0.2, 1, 0, 0, 1e-14, 0, 200), 0.2^(1 / 3), 1e-14);
ck_near('nonzero y', modAB_root(@(x) x^3, 0, 3, 8, 1e-14, 0, 200), 2, 2e-14);
% An infinite y makes the tolerance for f(x) infinite too, so any point would pass for a root
ck('infinite y', 0, modAB_root(@(x) x^3, 0, 3, Inf, 1e-14, 1e-3, 200), NaN);
ck('infinite y', 1, modAB_root(@(x) x^3, 0, 3, -Inf, 1e-14, 1e-3, 200), NaN);
ck_near('tolerance for y', modAB_root(@(x) x^3, 0, 3, 8, 0, 1e-3, 200), 2, 8e-3 / 12.0 * 1.01);

% --- interpolation keeps a few residual-only steps while the bracket lags ---
ck_budget(1e-6, 21);
ck_budget(1e-12, 21);

% --- flat roots, f ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these. ---
ck_evals('flat m=3', @(x) (x - 0.3)^3 * exp(x), -1, 2, 0.3, 15);
ck_evals('flat m=9', @(x) -(x - 0.3)^9 * exp(x), -1, 2, 0.3, 15);
ck_evals('flat m=2', @(x) (x - 0.3) * abs(x - 0.3), -1, 2, 0.3, 12);
ck_evals('flat m=2.5', @(x) sign(x - 0.3) * abs(x - 0.3)^2.5 * exp(x), -1, 2, 0.3, 20);
% Rounding these powers to 3 and 1/3 would leave a curved function
ck_evals('flat m=3.2', @(x) sign(x - 0.3) * abs(x - 0.3)^3.2, -1, 2, 0.3, 10);
ck_evals('steep m=1/3.2', @(x) sign(x - 0.3) * abs(x - 0.3)^0.3125, -1, 2, 0.3, 10);
% These look like a pure power from far away, but the root is simple
ck_evals('flat from far', @(x) x^3 - 0.001, -10, 10, 0.1, 20);
ck_evals('nearly flat', @(x) (x - 0.3)^3 + 1e-3 * (x - 0.3), -11, 9, 0.3, 20);
% Infinite residuals far from the root
ck_evals('flat huge', @(x) (1e110 * (x - 0.3))^3, -1, 2, 0.3, 35);
ck('flat, subnormal', 0, isfinite(modAB_root(@(x) 1e-318 * (x - 0.3)^3, -1, 2)), true);

% --- steep roots, f ~ c*(x - r)^m with m < 1. Without this step, they take 30 to 50 evaluations. ---
for m = [0.2, 1 / 3, 0.5, 0.7]
    for s = [1, -1]
        ck_evals(sprintf('steep m=%.3g', m), @(x) s * sign(x - 0.3) * abs(x - 0.3)^m * exp(x), -1, 2, 0.3, 20);
    end
end
% The ordinates are scaled, so their powers do not overflow or underflow
ck_evals('steep tiny', @(x) 1e-300 * cbrt(x - 0.3), -1, 2, 0.3, 20);
ck_evals('steep huge', @(x) 1e300 * cbrt(x - 0.3), -1, 2, 0.3, 20);
% These look steep from far away, but the root is simple
ck_evals('steep from far', @(x) asinh(1e4 * (x - 0.3)), -1, 2, 0.3, 25);
ck_evals('nearly steep', @(x) (x - 0.3) / sqrt(abs(x - 0.3) + 1e-3), -1, 2, 0.3, 25);
% The root of f(x) = y is steep, not that of f
ck_near('steep, nonzero y', modAB_root(@(x) 1 + cbrt(x - 0.3), -1, 2, 1), 0.3, 2e-14);

if passed == total
    verdict = 'PASS';
else
    verdict = 'FAIL';
end
fprintf('MATLAB edge-cases: %d/%d %s\n', passed, total, verdict);
ok = passed == total;
end

function y = pick(condition, a, b)
if condition
    y = a;
else
    y = b;
end
end

function [power, s] = steep(xa, ya, xb, yb, xb0, yb0, s)
[power, s(1), s(2), s(3), s(4), s(5)] = steep_root_power(xa, ya, xb, yb, xb0, yb0, 1, ...
    s(1), s(2), s(3), s(4), s(5));
end
