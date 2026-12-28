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
ck_near('tolerance for y', modAB_root(@(x) x^3, 0, 3, 8, 0, 1e-3, 200), 2, 8e-3 / 12.0 * 1.01);

% --- interpolation keeps a few residual-only steps while the bracket lags ---
ck_budget(1e-6, 21);
ck_budget(1e-12, 21);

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
