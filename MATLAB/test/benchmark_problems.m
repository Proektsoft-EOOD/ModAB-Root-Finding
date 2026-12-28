function problems = benchmark_problems()
%BENCHMARK_PROBLEMS The 101 benchmark problems as rows {name, f, a, b}.
%   The same problems as Python/Native/ModAB_test.py, shared by ModAB_test
%   and ModAB_benchmark.

P = @(x) x + 1.11111;

problems = {
    % Sergio Galdino. A family of regula falsi root-finding methods
    'f01', @(x) x^3 - 1, 0.5, 1.5
    'f02', @(x) x^2 * (x^2 / 3 + sqrt(2) * sin(x)) - sqrt(3) / 18, 0.1, 1
    'f03', @(x) 11 * x^11 - 1, 0.1, 1
    'f04', @(x) x^3 + 1, -1.8, 0
    'f05', @(x) x^3 - 2 * x - 5, 2, 3
    'f06', @(x) 2 * x * exp(-5) + 1 - 2 * exp(-5 * x), 0, 1
    'f07', @(x) 2 * x * exp(-10) + 1 - 2 * exp(-10 * x), 0, 1
    'f08', @(x) 2 * x * exp(-20) + 1 - 2 * exp(-20 * x), 0, 1
    'f09', @(x) (1 + (1 - 5)^2) * x^2 - (1 - 5 * x)^2, 0, 1
    'f10', @(x) (1 + (1 - 10)^2) * x^2 - (1 - 10 * x)^2, 0, 1
    'f11', @(x) (1 + (1 - 20)^2) * x^2 - (1 - 20 * x)^2, 0, 1
    'f12', @(x) x^2 - (1 - x)^5, 0, 1
    'f13', @(x) x^2 - (1 - x)^10, 0, 1
    'f14', @(x) x^2 - (1 - x)^20, 0, 1
    'f15', @(x) (1 + (1 - 5)^4) * x - (1 - 5 * x)^4, 0, 1
    'f16', @(x) (1 + (1 - 10)^4) * x - (1 - 10 * x)^4, 0, 1
    'f17', @(x) (1 + (1 - 20)^4) * x - (1 - 20 * x)^4, 0, 1
    'f18', @(x) exp(-5 * x) * (x - 1) + x^5, 0, 1
    'f19', @(x) exp(-10 * x) * (x - 1) + x^10, 0, 1
    'f20', @(x) exp(-20 * x) * (x - 1) + x^20, 0, 1
    'f21', @(x) x^2 + sin(x / 5) - 1 / 4, 0, 1
    'f22', @(x) x^2 + sin(x / 10) - 1 / 4, 0, 1
    'f23', @(x) x^2 + sin(x / 20) - 1 / 4, 0, 1
    'f24', @(x) (x + 2) * (x + 1) * (x - 3)^3, 2.6, 4.6
    'f25', @(x) (x - 4)^5 * log(x), 3.6, 5.6
    'f26', @(x) (sin(x) - x / 4)^3, 2, 4
    'f27', @(x) (81 - P(x) * (108 - P(x) * (54 - P(x) * (12 - P(x))))) * sign(3 - P(x)), 1, 3
    'f28', @(x) sin((x - 7.143)^3), 7, 8
    'f29', @(x) exp((x - 3)^5) - 1, 2.6, 4.6
    'f30', @(x) exp((x - 3)^5) - exp(x - 1), 4, 5
    'f31', @(x) pi - 1 / x, 0.05, 5
    'f32', @(x) 4 - tan(x), 0, 1.5
    'f33', @(x) cos(x) - x^3, 0, 4
    % Steven A. Stage. Comments on An Improvement to the Brent's Method
    'f34', @(x) cos(x) - x, -11, 9
    'f35', @f35, -11, 9
    'f36', @f36, -11, 9
    'f37', @(x) (x - 7 / 9)^3 + (x - 7 / 9) * 1e-3, -11, 9
    'f38', @f38, -11, 9
    'f39', @f39, -11, 9
    'f40', @f40, -11, 9
    % A. Swift and G.R. Lindfield. Comparison of a Continuation Method with Brents Method
    'f41', @(x) 2 * x * exp(-5) - 2 * exp(-5 * x) + 1, 0, 10
    'f42', @(x) (x^2 - x - 6) * (x^2 - 3 * x + 2), 0, pi
    'f43', @(x) x^3, -1, 1.5
    'f44', @(x) x^5, -1, 1.5
    'f45', @(x) x^7, -1, 1.5
    'f46', @(x) (exp(-5 * x) - x - 0.5) / x^5, 0.09, 0.7
    'f47', @(x) 1 / sqrt(x) - 2 * log(5e3 * sqrt(x)) + 0.8, 0.0005, 0.5
    'f48', @(x) 1 / sqrt(x) - 2 * log(5e7 * sqrt(x)) + 0.8, 0.0005, 0.5
    'f49', @f49, -1, 1
    'f50', @(x) x^3 - 2 * x - x + 3, -3, 2
    'f51', @(x) log(x), 0.5, 5
    'f52', @(x) (10 - x) * exp(-10 * x) - x^10 + 1, 0.5, 8
    'f53', @(x) exp(sin(x)) - x - 1, 1.0, 4
    'f54', @(x) 2 * sin(x) - 1, 0.1, pi / 3
    'f55', @(x) (x - 1) * exp(-x), 0.0, 1.5
    'f56', @(x) (x - 1)^3 - 1, 1.5, 3
    'f57', @(x) exp(x^2 + 7 * x - 30) - 1, 2.6, 3.5
    'f58', @(x) atan(x) - 1, 1.0, 8
    'f59', @(x) exp(x) - 2 * x - 1, 0.2, 3
    'f60', @(x) exp(-x) - x - sin(x), 0.0, 2
    'f61', @(x) x^2 - sin(x)^2 - 1, -1, 2
    'f62', @(x) sin(x) - x / 2, pi / 2, pi
    % Oliveira I. F. D., Takahashi R. H. C.
    % An Enhancement of the Bisection Method Average Performance Preserving Minmax Optimality
    'f63', @(x) x * exp(x) - 1, -1, 1
    'f64', @(x) tan(x - 1 / 10), -1, 1
    'f65', @(x) sin(x) + 0.5, -1, 1
    'f66', @(x) 4 * x^5 + x * x + 1, -1, 1
    'f67', @(x) x + x^10 - 1, -1, 1
    'f68', @(x) pi^x - exp(1), -1, 1
    'f69', @(x) log(abs(x - 10 / 9)), -1, 1
    'f70', @(x) 1 / 3 + sign(x) * abs(x)^(1 / 3) + x^3, -1, 1
    'f71', @(x) (x + 2 / 3) / (x + 101 / 100), -1, 1
    'f72', @(x) (x * 1e6 - 1)^3, -1, 1
    'f73', @(x) exp(x) * (x * 1e6 - 1)^3, -1, 1
    'f74', @(x) (x - 1 / 3)^2 * atan(x - 1 / 3), -1, 1
    'f75', @(x) sign(3 * x - 1) * (1 - sqrt(1 - (3 * x - 1)^2 / 81)), -1, 1
    'f76', @f76, -1, 1
    'f77', @f77, -1, 1
    'f78', @(x) x * x / 4 + ceil(x / 2) - 0.5, -1, 1
    'f79', @(x) ceil(10 * x - 1) + 0.5, -1, 1
    'f80', @(x) x + sin(x * 1e6) / 10 + 1e-3, -1, 0.9
    'f81', @f81, -1, 1
    'f82', @(x) 202 * x - 2 * floor((2 * x + 1e-2) / 2e-2) - 0.1, -1, 1
    'f83', @(x) (202 * x - 2 * floor((2 * x + 1e-2) / 2e-2) - 0.1)^3, -1, 1
    % SciML project benchmarks suite
    'f84', @(x) (x - 1) * (x - 2) * (x - 3) * (x - 4) * (x - 5) - 0.05, 0.5, 5.5
    'f85', @(x) sin(x) - 0.5 * x - 0.3, -10.0, 10.0
    'f86', @(x) exp(x) - 1 - x - x * x / 2 - 0.005, -2.0, 2.0
    'f87', @(x) 1 / (x - 0.5) - 2 - 0.05, 0.6, 2.0
    'f88', @(x) log(x) - x + 2 - 0.05, 0.1, 3.0
    'f89', @(x) sin(20 * x) + 0.1 * x - 0.1, -4.0, 5.0
    'f90', @(x) x^3 - 2 * x^2 + x - 0.025, -1.0, 2.0
    'f91', @(x) x * sin(1 / x) - 0.1 - 0.01, 0.01, 1.0
    'f92', @(x) x^3 - 0.001, -10, 10
    'f93', @(x) x^5 - 0.001, -10, 10
    'f94', @(x) x^7 - 0.001, -10, 10
    'f95', @(x) x^9 - 0.001, -10, 10
    'f96', @(x) x^11 - 0.001, -10, 10
    'f97', @(x) x^13 - 0.001, -10, 10
    'f98', @(x) x^15 - 0.001, -10, 10
    'f99', @(x) x^17 - 0.001, -10, 10
    'f100', @V, 0, exp(1)
    % L. Tomov counterexample: A&B keeps halving the residual without shrinking the bracket
    'f101', @f101, -pi, 1
};
end

% Piecewise test functions: MATLAB anonymous functions have no if/else, and
% arithmetic with logical masks would evaluate both branches (complex roots of
% negative numbers, 0*inf = NaN).

function y = f35(x)
if x <= 2 / 3, s = 1; else, s = -1; end
y = sqrt(abs(x - 2 / 3)) * s - 0.1;
end

function y = f36(x)
if x <= 2 / 3, s = 1; else, s = -1; end
y = abs(x - 2 / 3)^0.2 * s;
end

function y = f38(x)
if x <= 1 / 3, y = -0.5; else, y = 0.5; end
end

function y = f39(x)
if x <= 1 / 3, y = -1e-3; else, y = 1 - 1e-3; end
end

function y = f40(x)
if x == 0, y = 0; else, y = 1 / (x - 2 / 3); end
end

function y = f49(x)
if x <= 0
    y = -x^3 - x - 1;
else
    y = x^(1 / 3) - x - 1;
end
end

function y = f76(x)
if x > (1 - 1e6) / 1e6, y = (1 + 1e6) / 1e6; else, y = -1; end
end

function y = f77(x)
if x ~= 1 / 21, y = 1 / (21 * x - 1); else, y = 0; end
end

function y = f81(x)
if x > -1, y = 1 + sin(1 / (x + 1)); else, y = -1; end
end

function y = V(x)
% Vertical tangent at the root x = 0.75; -inf at x = 0 as Math.Cbrt(-3/0.0) in C#
if x == 0
    y = -Inf;
else
    y = nthroot((4 * x - 3) / x, 3);
end
end

function y = f101(x)
if x < 0, y = -x * x; else, y = 7 * x * x; end
end
