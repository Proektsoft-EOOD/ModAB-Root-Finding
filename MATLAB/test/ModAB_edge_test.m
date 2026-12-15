function ok = ModAB_edge_test()
%MODAB_EDGE_TEST Edge-case tests for the shared modAB safeguards.
%   The 100-problem benchmark suite never produces a non-finite or overflowing
%   residual, so the overflow/NaN branches of same_sign, safe_midpoint and
%   safe_secant, and the overflow cases of the switching test, are covered here.
%
%   Expected values come from the C# reference in C#/Root/Node.cs and
%   C#/Root/Solvers/RModAB.cs; every language port is held to the same table
%   (Python/Native/ModAB_edge_test.py). The helpers live in code/private/, which
%   only code/ can see, so the helper checks run with code/private as the
%   current folder.

code_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'code');
addpath(code_dir);
old_dir = cd(fullfile(code_dir, 'private'));
restore_dir = onCleanup(@() cd(old_dir));

passed = 0;
total = 0;

    function ck(name, i, got, want)
        total = total + 1;
        if isequaln(got, want)
            passed = passed + 1;
            return;
        end
        fprintf('FAIL %s[%d]: got %.17g want %.17g\n', name, i, got, want);
    end

    function ck_root(name, f, a, b, want)
        rtol = 1e-13;
        total = total + 1;
        got = modAB_root(f, a, b, 0, 1e-14, 0, 200);
        if abs(got - want) <= rtol * max(abs(want), 1)
            passed = passed + 1;
        else
            fprintf('FAIL %s: got %.17g want %.17g\n', name, got, want);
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

% --- safe_midpoint ---
ck('safe_midpoint', 0, safe_midpoint(2, 4), 3);
ck('safe_midpoint', 1, safe_midpoint(1e+308, 1e+308), 1e+308);
ck('safe_midpoint', 2, safe_midpoint(-1e+308, 1e+308), 0);
ck('safe_midpoint', 3, safe_midpoint(1e+308, 1.7e+308), 1.35e+308);
ck('safe_midpoint', 4, safe_midpoint(-1.7e+308, -1e+308), -1.35e+308);
ck('safe_midpoint', 5, safe_midpoint(0, 1), 0.5);
ck('safe_midpoint', 6, safe_midpoint(-1, 1), 0);

% --- safe_secant ---
ck('safe_secant', 0, safe_secant(0, -1, 1, 1), 0.5);
ck('safe_secant', 1, safe_secant(0, -1, 1, 3), 0.25);
ck('safe_secant', 2, safe_secant(0, -1e+308, 1, 1e+308), 0.5);
ck('safe_secant', 3, safe_secant(0, -1.7e+308, 1, 1.7e+308), 0.5);
ck('safe_secant', 4, safe_secant(0, Inf, 1, -1), 0.5);
ck('safe_secant', 5, safe_secant(0, -1, 1, Inf), 0.5);
ck('safe_secant', 6, safe_secant(0, 0, 1, 0), 0.5);
ck('safe_secant', 7, safe_secant(0, NaN, 1, 1), 0.5);
ck('safe_secant', 8, safe_secant(0, -1e-300, 1, 1e+300), 0);
ck('safe_secant', 9, safe_secant(0, -1e+300, 1, 1e-300), 1);
ck('safe_secant', 10, safe_secant(1e+308, -1, 1.7e+308, 1), 1.35e+308);

cd(old_dir);

% --- solver-level regression: x1 + x2 overflows, this returned inf before ---
total = total + 1;
root = modAB_root(@(x) x * 1e-308 - 1.2, 1e308, 1.7e308, 0, 1e-14, 0, 200);
if abs(root - 1.2e308) <= 1e-13 * 1.2e308
    passed = passed + 1;
else
    fprintf('FAIL overflowing bracket: got %.17g want 1.2e308\n', root);
end

% --- solver-level: overflow and infinite residuals in the switching test ---
% |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite
ck_root('hump', @hump, -1, 1, -5 / 6);
% f2 - f1 overflows: switching is disabled until the residuals shrink
ck_root('f2-f1 overflow', @(x) 1.7e308 * tanh(10 * (x - 0.3)), -1, 1, 0.3);
% infinite residuals at one or both ends of the bracket
ck_root('inf left', @inf_left, -1, 1, 0.1);
ck_root('inf both', @inf_both, -1, 1, 0.1);
% subnormal residuals: AB corrections underflow towards zero
ck_root('subnormal', @(x) 1e-300 * (x^3 - 0.2), -1, 1, 0.2^(1 / 3));

if passed == total
    verdict = 'PASS';
else
    verdict = 'FAIL';
end
fprintf('MATLAB edge-cases: %d/%d %s\n', passed, total, verdict);
ok = passed == total;
end

function y = hump(x)
M = realmax;
if x <= 0
    y = M * (-0.2 + 1.2 * (x + 1));
else
    y = M * (1 - 0.2 * x);
end
end

function y = inf_left(x)
if x < -0.5, y = -Inf; else, y = x - 0.1; end
end

function y = inf_both(x)
if x < -0.5
    y = -Inf;
elseif x > 0.9
    y = Inf;
else
    y = x - 0.1;
end
end
