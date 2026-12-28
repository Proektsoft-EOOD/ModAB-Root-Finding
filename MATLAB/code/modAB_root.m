function [x, evals] = modAB_root(f, x1, x2, y, xtol, ytol, maxiter)
%MODAB_ROOT Root of f(x) = y in the bracket [x1, x2] by the rational modAB method.
%   X = MODAB_ROOT(F, X1, X2) finds a root of F(x) = 0 in [X1, X2].
%   X = MODAB_ROOT(F, X1, X2, Y, XTOL, YTOL, MAXITER) solves F(x) = Y with
%   the tolerance XTOL on x, relative to max(|x|, 1) (default 1e-14), the
%   tolerance YTOL on the residual, relative to max(|Y|, 1) (default 0),
%   and at most MAXITER iterations (default 200). An empty argument takes
%   its default.
%   [X, EVALS] = MODAB_ROOT(...) also returns the number of evaluations of F.
%   X is NaN when F(X1) - Y and F(X2) - Y have the same sign, when X1 or X2
%   is not finite, when a residual is NaN, or when MAXITER iterations do not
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
if ~(isfinite(x1) && isfinite(x2))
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
    switching = bisection && is_near_linear(ya, yb, y3, margin);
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
        threshold = min(width, realmax);
    elseif ~bisection
        % Return to bisection if the bracket lags behind, unless the residual drops 42 times
        % for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
        % always returns. Each return makes the next switch stricter.
        if abs(xb - xa) <= threshold
            slow_steps = 0;
            fast_steps = 0;
        else
            % The smaller residual of the bracket before this step. Its ends are now a and b0.
            y_min = min(abs(ya), abs(yb0));
            if ~closing && 42 * ay3 < y_min && fast_steps < 7
                fast_steps = fast_steps + 1;
            elseif ~closing && 4 * ay3 < y_min && slow_steps < 3
                slow_steps = slow_steps + 1;
            else
                bisection = true;
                weight = 1;
                margin = margin * 0.5;
                slow_steps = 0;
                fast_steps = 0;
            end
        end
        threshold = threshold * 0.5;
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
