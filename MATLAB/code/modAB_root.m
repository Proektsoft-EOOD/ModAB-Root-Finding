function [x, evals] = modAB_root(f, x1, x2, y, xtol, ytol, maxiter)
%MODAB_ROOT Root of f(x) = y in the bracket [x1, x2] by the rational modAB method.
%   X = MODAB_ROOT(F, X1, X2) finds a root of F(x) = 0 in [X1, X2].
%   X = MODAB_ROOT(F, X1, X2, Y, XTOL, YTOL, MAXITER) solves F(x) = Y with
%   the tolerance XTOL on x, relative to max(|x|, 1) (default 1e-14), the
%   tolerance YTOL on the residual, relative to max(|Y|, 1) (default 0),
%   and at most MAXITER iterations (default 200). An empty argument takes
%   its default.
%   [X, EVALS] = MODAB_ROOT(...) also returns the number of evaluations of F.
%   X is NaN when F(X1) and F(X2) have the same sign, when a residual is
%   NaN, or when MAXITER iterations do not converge.
%   F(x) must be continuous and sign(F(X1)) ~= sign(F(X2)).
%
%   Improved version of the modified Anderson-Bjorck method:
%       Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
%       Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
%       Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
%   Additional fixes proposed by L. Tomov are applied in this version:
%       1. The secant point is clamped to the interval [x1, x2] before the X-convergence exit
%       2. The original function values y1 and y2 (without A&B corrections)
%          are stored for later use in bisection fallback
%   The A&B phase adds two changes:
%       1. Rational correction: the A&B secant is corrected for curvature by a 4-point rational
%          model through the A&B-corrected bracket and the endpoints last dropped on each side
%          (3 points, with the endpoint most recently dropped, while one side has none yet),
%          with the step kept within 0.7 of the distance from the A&B secant point to the
%          nearer endpoint. The plain A&B secant is used when the curvature changes sign
%          within the bracket.
%       2. Closing step: an A&B point is kept at least epsx/2 away from the endpoint that was
%          just evaluated, so that one-sided convergence still closes the bracket.
%
%   Rational correction with three points. The linear-fractional model
%   f(x) = (x - r) / (p*x + q)  through
%   the A&B-corrected bracket (x1, y1), (x2, y2) and the dropped endpoint (xp, fp) outside it,
%   with its true residual, fits both nearly-quadratic shapes and functions with a pole; for a
%   straight line it gives the secant point. With w = x2 - x1, u = xp - x1 and the residuals
%   relative to y2, q1 = y1/y2 and qp = fp/y2 (so the step does not depend on the scale of f),
%   and c = 1 - q1 > 1, its root is
%       r = x1 + t,   t = w*u*q1*(qp - 1) / (w*(qp - q1) - u*qp*c),
%   two divisions per step, 1/y2 and this one. The A&B secant point is xs = x1 - w*q1/c and its
%   distance to the nearer endpoint is d = w*min(|q1|, 1)/c. The step is kept within 0.7*d of
%   xs (on a plateau the model degenerates towards a step function), so it stays at least 0.3*d
%   inside the bracket. Multiplied by c, the test reads
%       |t*c + w*q1| <= 0.7*w*min(|q1|, 1),
%   with no division. A step outside it is clamped to xs +- 0.7*d on the side the model points
%   to; this did better than the A&B secant in randomized-bracket tests and on 200,000 random
%   functions, where factors 0.6 to 0.9 differed little. A non-finite 1/y2 or t falls back to
%   the A&B secant; a step that rounds onto x2 gives x2, whose residual is already stored.
%
%   Rational correction with four points, used once an endpoint has been dropped on each side.
%   The model  f(x) = (x - r) / (p*x^2 + q*x + s)  through the A&B-corrected bracket and the
%   dropped endpoints (xl, fl), (xr, fr), with their true residuals, contains the 3-point model
%   (p = 0) and the secant, so it is exact for them too. Through the four latest iterates such
%   a model has order 1.928 (t^4 = t^3 + t^2 + t + 1) against 1.839 for three; here the dropped
%   endpoints can be older. With h = 1/f, the condition that (x - r)*h is a quadratic gives
%       r = x1 + h[x2, xl, xr] / h[x1, x2, xl, xr].
%   The root does not change when all h are multiplied by one factor. With ql = fl/y2,
%   qr = fr/y2 and h multiplied by q1*ql*qr, every h becomes a product of q's and needs no
%   division. With the distances u = (x1 - xl)/w and v = (xr - x2)/w in units of w, this is
%   r = x1 + t,
%       A = qr*(ql*c*u + ql - q1),   B = ql*(q1*(1 - qr) + qr*c*v),
%       C = q1*(ql*(1 - qr)*(1 + u) + qr*(1 - ql)*v),
%       t = w*C*u*(1 + v) / (B*u*(1 + u) + A*v*(1 + v)),
%   where -A and B are the left and right second divided differences of h, scaled (ga, gb, gc
%   in the code). Three divisions: 1/y2 and 1/w, which are independent, and the one for t. The
%   distances are taken in units of w so that the products of up to four of them do not
%   underflow or overflow for brackets far from 1 in size (with w itself, the step broke when x
%   was scaled by 2^+-300). The step is clamped as with three points. On the 101 benchmark
%   problems (C#): 1844 evaluations against 1870 with three points; on 200,000 random functions
%   -0.76 %, with no failures, and on random sub-brackets -1.2 %.
%   The dropped endpoints can lie from 1e-16 to 1e15 bracket widths away (u, v). A point very
%   close to the bracket makes the divided difference sensitive to errors in f, but the 3-point
%   step has the same exposure through the same point, and the clamp bounds the damage; a very
%   distant point fixes only the model's far-field behaviour (p -> 0 as xr -> infinity while
%   f(xr) stays away from 0), so the step tends to the 3-point one through the other dropped
%   endpoint. Guards that skip such points (u or v outside [1e-8, inf), [1e-4, inf), [0, 1e4],
%   [1e-6, 1e6], ...) were neutral or worse on the benchmark, on random brackets and functions,
%   and on the benchmark with noise of 1e-14 to 1e-8 added to f.
%   The 4-point model can follow an inflection, but using it across one (even with a tighter
%   clamp) helped atan/tanh/cubic by 1-2 % and cost more on sign(x)|x|^q roots and on random
%   sub-brackets, so the A&B secant is kept there.
%
%   The curvature changes sign
%   within the bracket when the second divided differences on the left (xl, x1, x2) and on
%   the right (x1, x2, xr) have opposite signs. Scaled by positive factors, they are
%       pl = (f2 - f1)*(x1 - xl) - (f1 - fl)*w,   pr = (fr - f2)*w - (f2 - f1)*(xr - x2),
%   and only their signs are compared.
%   The overflow- and NaN-safe form of the interpolation lives in the shared safeguards
%   (private/same_sign.m, safe_midpoint.m, safe_secant.m, ab_factor.m); the switching test
%   is written so that it cannot overflow.
%
%   Example:
%       [x, n] = modAB_root(@(x) x^3 - 2*x - 5, 2, 3)

if nargin < 4 || isempty(y), y = 0; end
if nargin < 5 || isempty(xtol), xtol = 1e-14; end
if nargin < 6 || isempty(ytol), ytol = 0; end
if nargin < 7 || isempty(maxiter), maxiter = 200; end

x = NaN;
if x2 < x1
    t = x1; x1 = x2; x2 = t;
end

epsy = ytol * max(abs(y), 1);
y1 = f(x1) - y;
evals = 1;
if abs(y1) <= epsy
    x = x1;
    return;
end

y2 = f(x2) - y;
evals = 2;
if abs(y2) <= epsy
    x = x2;
    return;
end

% NaN has no usable sign, and same_sign is false for it, so it must
% be rejected before the predicate is used to update a bracket.
if isnan(y1) || isnan(y2) || same_sign(y1, y2)
    return; % No sign change - no root guaranteed
end

f1 = y1; f2 = y2; % Values for symmetry check kept unmodified by A&B corrections
side = 0;
bisection = true;
threshold = x2 - x1; % Threshold to fall back to bisection if AB fails to shrink the interval enough
C = 2; % Threshold safety factor
% A switching bisection whose midpoint reduces the residual of the replaced endpoint by less
% than 1 % lies on a plateau; the first A&B step is then not rescaled.
PLATEAU_RATIO = 0.99;
% Each return from A&B to bisection halves the margin of the switching test, so that
% borderline switches are rejected after unsuccessful A&B phases.
margin = 1;
MAX_RESIDUAL_STEPS = 3; % Max consecutive A&B steps kept by a 4x residual reduction alone
residual_steps = 0;
last = 0; % Endpoint set by the last evaluation: 1 = x1, -1 = x2
xl = NaN; fl = NaN; xr = NaN; fr = NaN; % Last endpoints dropped on the left and on the right
for iter = 1:maxiter
    dx = x2 - x1; % Bracket width
    if bisection
        x3 = safe_midpoint(x1, x2);
        epsx = xtol * max(abs(x3), 1);
    else
        % Rational correction through both dropped endpoints (4 points), or through the one
        % dropped by the last update while the other side has none yet (3 points), or the A&B
        % secant when the curvature changes sign within the bracket. A missing endpoint is
        % NaN, which fails the curvature test and sends the 3-point step to the A&B secant.
        df = f2 - f1;
        pl = df * (x1 - xl) - (f1 - fl) * dx;
        pr = (fr - f2) * dx - df * (xr - x2);
        if (pl < 0 && pr > 0) || (pr < 0 && pl > 0)
            x3 = safe_secant(x1, y1, x2, y2);
        else
            % Rational step through the A&B-corrected bracket (x1, y1), (x2, y2) and the
            % dropped endpoints (xl, fl), (xr, fr), or the one of them dropped last (xp, fp),
            % clamped to 0.7 of the distance from the A&B secant point to the nearer endpoint.
            % A non-finite 1/y2 (a zero or subnormal y2) or a non-finite t (overflow in its
            % terms, a zero denominator or a NaN third point) falls back to the A&B secant;
            % a step that rounds onto x2 gives x2. As in C, a division by zero gives inf or
            % NaN, so it needs no test of its own.
            t = NaN;
            k = 1 / y2; % Residuals relative to y2, so the step does not depend on the scale of f
            if isfinite(k)
                q1 = y1 * k;
                c = 1 - q1;
                if ~(isnan(xl) || isnan(xr)) % 4-point model
                    ql = fl * k;
                    qr = fr * k;
                    s = 1 / dx;
                    u = (x1 - xl) * s;
                    v = (xr - x2) * s;
                    ga = qr * (ql * c * u + (ql - q1));
                    qr1 = 1 - qr;
                    u1 = 1 + u;
                    v1 = 1 + v;
                    gb = ql * (q1 * qr1 + qr * c * v);
                    gc = q1 * (ql * qr1 * u1 + qr * (1 - ql) * v);
                    t = dx * gc * u * v1 / (gb * u * u1 + ga * v * v1);
                else % 3-point model
                    if last == 1
                        xp = xl; fp = fl;
                    else
                        xp = xr; fp = fr;
                    end
                    qp = fp * k;
                    u = xp - x1;
                    t = dx * u * q1 * (qp - 1) / (dx * (qp - q1) - u * qp * c);
                end
            end
            if isfinite(t)
                a = abs(q1);
                if a < 1
                    lim = 0.7 * (dx * a); % c * 0.7 * d
                else
                    lim = 0.7 * dx;
                end
                dev = t * c + dx * q1; % c * (x - xs)
                if abs(dev) > lim % Clamp: t = ts +- 0.7*d
                    t = (sign(dev) * lim - dx * q1) / c; % dev ~= 0 here
                end
                t = t + x1;
                if t < x2
                    x3 = t;
                else
                    x3 = x2;
                end
            else
                x3 = safe_secant(x1, y1, x2, y2);
            end
        end
        epsx = xtol * max(abs(x3), 1);
        % Closing step: when A&B converges from one side, its next point lands within epsx/2
        % of the endpoint just evaluated and the bracket does not shrink. A step of epsx/2
        % towards the far side then crosses the root and closes the bracket.
        h = 0.5 * epsx;
        if last == 1
            if x3 - x1 < h && x1 + h < x2
                x3 = x1 + h;
            end
        elseif x2 - x3 < h && x2 - h > x1
            x3 = x2 - h;
        end
    end
    if dx <= epsx % x-convergence check
        x = x3;
        return;
    end

    switching = false; % This bisection switches to A&B
    if bisection
        y3 = f(x3) - y; % Function value at midpoint
        evals = evals + 1;
        dy = f2 - f1;
        if isfinite(dy) % Avoids overflow in the calculations below
            ym = (f1 + f2) * 0.5; % Ordinate of chord at midpoint; f1, f2 have opposite signs
            r = 1 - abs(ym / dy); % Symmetry factor
            k = r * r; % Deviation factor
            % k*|ym| + k*|y3| cannot overflow; an infinite y3 fails the test.
            if abs(ym - y3) < (k * abs(ym) + k * abs(y3)) * margin
                bisection = false;
                switching = true;
                threshold = C * dx; % Safety factor: skips two AB steps before the first fallback
                y1 = f1; y2 = f2; % A&B starts from the true residuals
            end
        end
    else
        % If x3 got clamped, reuse the true residual stored at the endpoint.
        if x3 == x1
            y3 = f1;
        elseif x3 == x2
            y3 = f2;
        else
            y3 = f(x3) - y;
            evals = evals + 1;
        end
        threshold = threshold * 0.5;
    end

    ay3 = abs(y3);
    if ~(ay3 > epsy) % Exit on y-convergence or NaN with a single branch on the hot path
        if ay3 <= epsy
            x = x3;
        end
        % A NaN residual has no usable sign, so the bracket cannot be updated: x stays NaN.
        return;
    end
    if bisection
        if same_sign(f1, y3) % Same sign check
            xl = x1; fl = f1;
            x1 = x3; f1 = y3; last = 1;
        else
            xr = x2; fr = f2;
            x2 = x3; f2 = y3; last = -1;
        end
    else
        yl = f1; yr = f2; % True residuals of the bracket before the update
        if same_sign(f1, y3) % Same sign check
            if side == 1
                y2 = y2 * ab_factor(y3, y1);
            elseif ~switching || ay3 <= PLATEAU_RATIO * abs(yl)
                side = 1; % A switching bisection on a plateau starts the A&B phase afresh
            end
            if x3 ~= x1
                xl = x1; fl = f1;
            end
            % Also store the unmodified y1 value to be used for bisection fallback
            x1 = x3; y1 = y3; f1 = y3; last = 1;
        else
            if side == -1
                y1 = y1 * ab_factor(y3, y2);
            elseif ~switching || ay3 <= PLATEAU_RATIO * abs(yr)
                side = -1; % A switching bisection on a plateau starts the A&B phase afresh
            end
            if x3 ~= x2
                xr = x2; fr = f2;
            end
            % Also store the unmodified y2 value to be used for bisection fallback
            x2 = x3; y2 = y3; f2 = y3; last = -1;
        end

        % Fallback if AB fails to reduce the bracket width, unless it still shrinks the residual more than 42 times
        % (2^(1074/200) = 41.4: at this rate the residual underflows within 200 steps from |y| = 1), or more than
        % 4 times for no more than MAX_RESIDUAL_STEPS consecutive steps. Near a root where |f| grows as x^2, a 4x
        % smaller residual halves the distance to the root, as bisection does.
        if x2 - x1 > threshold
            y_min = min(abs(yl), abs(yr)); % Best true residual of the bracket
            if 42 * ay3 < y_min
                % Fast residual progress: needs no cap
            elseif residual_steps < MAX_RESIDUAL_STEPS && 4 * ay3 < y_min
                residual_steps = residual_steps + 1;
            else
                bisection = true;
                side = 0;
                margin = margin * 0.5;
                residual_steps = 0;
            end
        else
            residual_steps = 0;
        end
    end
end
end
