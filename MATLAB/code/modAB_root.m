function [x, evals] = modAB_root(f, x1, x2, y, xtol, ytol, maxiter)
%MODAB_ROOT Root of f(x) = y in the bracket [x1, x2] by the rational modAB method.
%   X = MODAB_ROOT(F, X1, X2) finds a root of F(x) = 0 in [X1, X2].
%   X = MODAB_ROOT(F, X1, X2, Y, XTOL, YTOL, MAXITER) solves F(x) = Y with
%   the tolerance XTOL on x, relative to max(|x|, 1) (default 1e-14), the
%   tolerance YTOL on the residual, relative to max(|Y|, 1) (default 0),
%   and at most MAXITER iterations (default 200). An empty argument takes
%   its default.
%   [X, EVALS] = MODAB_ROOT(...) also returns the number of evaluations of F.
%   X is NaN when F(X1) - Y and F(X2) - Y have the same sign, when X1, X2
%   or Y is not finite, when a residual is NaN, or when MAXITER iterations do not
%   converge. F(x) must be continuous.
%
%   Rational version of the modified Anderson-Bjorck method (RModAB):
%       Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
%       Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
%       Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
%
%   The method starts with bisection and switches to interpolation when the
%   function is close to linear within the bracket (is_near_linear). An
%   interpolation step is the root of a rational model through four points
%   (rational_step). When a is retained, its ordinate gets an Anderson-Bjorck
%   weight. A step too close to an end of the bracket is moved inside
%   (closing_step). The method returns to bisection when the bracket lags
%   behind, unless the residual drops fast.
%
%   At a flat (multiple) root, f ~ c*(x - r)^m, the function never gets close to
%   linear. When it looks like that, m is found from the bisection steps
%   (flat_root_power). Then the method interpolates sign(f)*|f|^(1/m),
%   which has a simple root there. It returns to bisection as above, or if a step
%   does not even halve it.
%
%   At a steep root, which is the same with m < 1, the interpolation steps are slow,
%   but the bracket does not lag behind. So, m is found from two such steps
%   (steep_root_power). If a step with the transformed function does not drop it
%   8 times, the interpolation goes on without it.
%
%   This is the MATLAB form of the reference implementation in
%   C#/Root/Solvers/RModAB.cs. The helpers in private/ hold the numerics and
%   the overflow/NaN safeguards. In all of them, (xb, yb) is the point
%   evaluated last, (xa, ya) is the opposite end of the bracket, and
%   (xa0, ya0), (xb0, yb0) are the points dropped last beyond a and b. A side
%   that has none yet takes it at infinity.
%
%   Example:
%       [x, n] = modAB_root(@(x) x^3 - 2*x - 5, 2, 3)

if nargin < 4 || isempty(y), y = 0; end
if nargin < 5 || isempty(xtol), xtol = 1e-14; end
if nargin < 6 || isempty(ytol), ytol = 0; end
if nargin < 7 || isempty(maxiter), maxiter = 200; end

x = NaN;
evals = 0;
if ~(isfinite(x1) && isfinite(x2) && isfinite(y))
    return;
end
epsy = ytol * max(abs(y), 1);
% The bracket: b is the point evaluated last and a is the opposite end
if x2 < x1
    xa = x2; xb = x1;
else
    xa = x1; xb = x2;
end
ya = f(xa) - y;
evals = 1;
if abs(ya) <= epsy
    x = xa;
    return;
end
yb = f(xb) - y;
evals = 2;
if abs(yb) <= epsy
    x = xb;
    return;
end
% NaN has no usable sign, and same_sign is false for it, so it must be rejected separately
if isnan(ya) || isnan(yb) || same_sign(ya, yb)
    return; % No sign change - no root guaranteed
end

% The points dropped last beyond a and b. A side that has none yet takes it at infinity.
xa0 = -Inf; ya0 = ya;
xb0 = Inf; yb0 = yb;
bisection = true;
weight = 1; % Anderson-Bjorck weight of a. The latest point b is never scaled.
margin = 1; % Reduces the deviation allowed by the switching test: halved on each return to bisection
threshold = 0; % Bracket width that bisection would have reached, times 4
slow_steps = 0; % Steps in a row that lag behind, with the residual dropping 4 times
fast_steps = 0; % The same, dropping 42 times
power = 1; % Exponent 1/m of the ordinates: below 1 while solving for a flat root, above 1 for a steep one
log_scale = 0; % Large exponents need scaling of the ordinates, against overflow
flat_steps = 0; % Bisection steps in a row that look flat
first_ya = 0; first_yb = 0; first_y = 0; % The first of them: both ends and the midpoint
h1 = 0; h2 = 0; % Exponents fitted to the last two of them
unsettled = 0; % Steps with exponents that did not settle. At the limit, the fits stop.
% The same for m < 1, from the slow interpolation steps: see steep_root_power
steep_fits = 0; steep_p = 0; steep_q = 0; steep_c = 0; steep_h = 0;
for iter = 1:maxiter
    x3 = 0.5 * xa + 0.5 * xb; % xa + xb can overflow
    if ~bisection
        xs = rational_step(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight);
        if (xa <= xs && xs <= xb) || (xb <= xs && xs <= xa)
            x3 = xs;
        end % Otherwise, the step has overflowed or underflowed: keep the midpoint
    end
    epsx = xtol * max(abs(x3), 1);
    width = abs(xa - xb);
    if width <= epsx
        x = x3;
        return;
    end
    h = 0.5 * epsx;
    closing = abs(x3 - xa) <= h || abs(x3 - xb) <= h;
    if closing
        [x3, threshold] = closing_step(x3, xa, ya, xb, xa0, ya0, epsx, threshold);
        if x3 == xa || x3 == xb
            break; % There are no numbers left inside the bracket
        end
    end
    y3 = f(x3) - y;
    evals = evals + 1;
    ay3 = abs(y3);
    if ~(ay3 > epsy) % Exit on y-convergence or NaN with a single branch on the hot path
        if ay3 <= epsy
            x = x3;
        end
        return;
    end
    switching = false;
    if ~bisection
        if power ~= 1
            y3 = signed_power(y3, power, log_scale);
            ay3 = abs(y3);
        end
    elseif is_near_linear(ya, yb, y3, margin)
        switching = true;
    elseif (y3 > 0 && ya + yb > 0 && (ya > y3 || yb > y3)) || ...
           (y3 < 0 && ya + yb < 0 && (ya < y3 || yb < y3))
        % c*(x - r)^m, with any m > 0, can pass through both ends and the midpoint: the end on the
        % side of the midpoint exceeds both y3 and the opposite end
        flat_steps = flat_steps + 1;
        if flat_steps == 1
            first_ya = ya; first_yb = yb; first_y = y3;
        elseif flat_steps >= 3 && unsettled < 12
            [power, h1, h2, unsettled] = flat_root_power(ya, yb, yb0, y3, margin, ...
                flat_steps, first_ya, first_yb, first_y, h1, h2, unsettled);
            switching = power ~= 1;
        end
    else
        flat_steps = 0;
    end
    if (yb < 0) == (y3 < 0) % The same sign: neither of them is zero or NaN
        if ~bisection % a is retained once more: Anderson-Bjorck
            m = 1 - y3 / yb;
            if m > 0
                weight = weight * m;
            else
                weight = weight * 0.5;
            end
        end
        xb0 = xb; yb0 = yb;
    else
        xa0 = xb0; ya0 = yb0;
        xb0 = xa; yb0 = ya;
        xa = xb; ya = yb;
        weight = 1;
    end
    xb = x3; yb = y3;
    if switching
        bisection = false;
        flat_steps = 0;
        threshold = min(width, realmax);
    elseif ~bisection
        % The smaller residual of the bracket before this step. Its ends are now a and b0.
        y_min = min(abs(ya), abs(yb0));
        is_lagging = ~(abs(xb - xa) <= threshold);
        % At a steep root, the steps are slow, but the bracket does not lag behind. A lagging
        % step is not checked: a switch there would renew the limits below and weaken the worst case.
        if power == 1 && 6 * ay3 > y_min && ~closing && ~is_lagging
            [power, steep_fits, steep_p, steep_q, steep_c, steep_h] = steep_root_power( ...
                xa, ya, xb, yb, xb0, yb0, margin, steep_fits, steep_p, steep_q, steep_c, steep_h);
            switching = power > 1;
        end
        if switching
            weight = 1;
            slow_steps = 0;
            fast_steps = 0;
            threshold = 0.5 * abs(xb0 - xa);
        else
            % Return to bisection if the bracket lags behind, unless the residual drops 42 times
            % for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
            % always returns. Each return makes the next switch stricter.
            % The limits apply to the transformed residuals at a flat root. The true ones drop m
            % times faster in digits, so they would let the bracket lag for too long.
            % The power is wrong if the residual does not even halve at a flat root, or drop 8
            % times at a steep one. In the second case, the interpolation goes on without it,
            % unless the bracket lags behind.
            is_wrong_power = (power < 1 && 2 * ay3 > y_min) || (power > 1 && 8 * ay3 > y_min);
            can_go_on = ~(closing || is_wrong_power);
            if ~(is_lagging || is_wrong_power)
                slow_steps = 0;
                fast_steps = 0;
            elseif can_go_on && 42 * ay3 < y_min && fast_steps < 7
                fast_steps = fast_steps + 1;
            elseif can_go_on && 4 * ay3 < y_min && slow_steps < 3
                slow_steps = slow_steps + 1;
            else
                bisection = ~(power > 1 && is_wrong_power && ~closing && ~is_lagging);
                weight = 1;
                margin = margin * 0.5;
                slow_steps = 0;
                fast_steps = 0;
                steep_c = 0;
                steep_h = 0;
                if power ~= 1 % Restore the ordinates
                    m = 1 / power;
                    ya = inverse_power(ya, m, log_scale);
                    yb = inverse_power(yb, m, log_scale);
                    ya0 = inverse_power(ya0, m, log_scale);
                    yb0 = inverse_power(yb0, m, log_scale);
                    power = 1;
                end
            end
            threshold = threshold * 0.5;
        end
    end
    if switching && power ~= 1 % Transform the ordinates
        if power > 1
            log_scale = log(max(abs(ya), abs(yb)));
        else
            log_scale = 0;
        end
        ya = signed_power(ya, power, log_scale);
        yb = signed_power(yb, power, log_scale);
        ya0 = signed_power(ya0, power, log_scale);
        yb0 = signed_power(yb0, power, log_scale);
    end
end
% Out of iterations, or of numbers inside the bracket. The tolerance is out of reach, unless the
% end that is larger in size meets it.
if abs(xa) > abs(xb)
    x3 = xa;
else
    x3 = xb;
end
if abs(xa - xb) <= xtol * max(abs(x3), 1)
    x = x3;
end
end
