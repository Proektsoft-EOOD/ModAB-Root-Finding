(* ::Package:: *)

(* Rational Modified Anderson-Bjorck (RModAB) root finder in the Wolfram Language.
   Port of Python/Native/ModAB.py (reference: C#/Root/Solvers/RModAB.cs).

   Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
   Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
   Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332

   RModAB[f, x1, x2] finds a root of f(x) = 0 in [x1, x2], where f is continuous and
   changes sign on the bracket. Options: "Target" (y, solves f(x) = y, default 0.),
   "XTolerance" (default 1.*^-14, relative to max(|x|, 1)), "YTolerance" (default 0.,
   relative to max(|y|, 1)) and "MaxIterations" (default 200).
   Returns the root, or Indeterminate if there is no sign change, x1, x2 or y is not finite,
   f gives NaN, or the tolerance is not reached within the iterations.

   The method starts with bisection and switches to interpolation when the function is
   close to linear within the bracket (nearLinearQ). An interpolation step is the root of a
   rational model through four points (rationalStep). When a is retained, its ordinate gets
   an Anderson-Bjorck weight. A step too close to an end of the bracket is moved inside
   (closingStep). The method returns to bisection when the bracket lags behind, unless the
   residual drops fast. In all functions, (xb, yb) is the point evaluated last, (xa, ya) is
   the opposite end of the bracket, and (xa0, ya0), (xb0, yb0) are the points dropped last
   beyond a and b. A side that has none yet takes it at infinity.

   At a flat (multiple) root, f ~ c (x - r)^m, the function never gets close to linear. When
   it looks like that (canBePowerQ), m is found from the bisection steps (flatRootPower). Then
   the method interpolates Sign[f] Abs[f]^(1/m), which has a simple root there. It returns to
   bisection as above, or if a step does not even halve it.

   At a steep root, which is the same with m < 1, the interpolation steps are slow, but the
   bracket does not lag behind. So, m is found from two such steps (steepRootPower). If a step
   with the transformed function does not drop it 8 times, the interpolation goes on without it.

   The steps are the same as in ModAB.py, in machine doubles. The Wolfram Language compares
   machine reals with a tolerance of a few ulps by default; the solver turns that off
   (Internal`$EqualTolerance = 0), so that every comparison is the IEEE one, as in C# and
   Python. *)

BeginPackage["RModAB`"];

RModAB::usage =
  "RModAB[f, x1, x2, opts] finds a root of f in the bracket [x1, x2] with the rational \
Modified Anderson-Bjorck method.";

Begin["`Private`"];

Options[RModAB] = {"Target" -> 0., "XTolerance" -> 1.*^-14, "YTolerance" -> 0.,
   "MaxIterations" -> 200};

nan = Indeterminate;
finiteQ[x_] := NumberQ[x];
infQ[x_] := MatchQ[x, DirectedInfinity[1 | -1]];
nanQ[x_] := ! (NumberQ[x] || infQ[x]);
sameSign[x_, y_] := TrueQ[(x < 0. && y < 0.) || (x > 0. && y > 0.)];

(* x is within the bracket, ends included; False for NaN *)
insideQ[x_, xa_, xb_] := finiteQ[x] && If[xa < xb, xa <= x <= xb, xb <= x <= xa];

(* Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
   larger the allowed deviation. Infinite values fail the test. *)
nearLinearQ[y1_, y2_, y3_, margin_] := Module[{dy = y2 - y1, ym, r, k},
   If[! finiteQ[dy] || ! finiteQ[y3], Return[False, Module]];
   ym = 0.5 (y1 + y2);
   r = 1. - Abs[ym/dy];
   k = margin r r;
   TrueQ[Abs[ym - y3] < k Abs[ym] + k Abs[y3]]];

(* Checks if c (x - r)^m, with any m > 0, can pass through the ends of the bracket and its
   midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end. *)
canBePowerQ[y1_, y2_, y3_] := ! (infQ[y1] && infQ[y2]) &&
   If[y3 > 0., TrueQ[y1 + y2 > 0. && (y1 > y3 || y2 > y3)],
    TrueQ[y1 + y2 < 0. && (y1 < y3 || y2 < y3)]];

maxExponent = 12.; (* larger ones belong to jumps, or to functions like a logarithm *)
maxFits = 12;
trueMin = Quiet[N[2^-1074]]; (* the smallest positive double, with no underflow message *)

(* Exp[t] of a machine number, with an infinity where a double overflows *)
safeExp[t_] := Which[infQ[t], If[t > 0, Infinity, 0.], t > 709.782712893384, Infinity,
   t < -745.1332191019412, 0., t < -708., Quiet[Exp[t], General::munfl], True, Exp[t]];

(* The power keeps the sign of y. It is never 0. *)
withSign[y_, z_] := If[z == 0., If[y < 0, -1, 1] trueMin, If[y < 0, -1, 1] z];

(* Sign[y] Abs[y/scale]^p and its opposite, with p = 1/power, for y != 0 *)
signedPower[y_, p_, logScale_] := If[infQ[y], y, withSign[y, safeExp[p (Log[Abs[y]] - logScale)]]];
inversePower[y_, p_, logScale_] := If[infQ[y], y, withSign[y, safeExp[p Log[Abs[y]] + logScale]]];

(* An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
   A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
   err is the relative error of m. *)
snapExponent[m_, err_, margin_] :=
  Module[{odd = 2. Round[0.5 (m - 1.)] + 1., halves = N[Round[2. m]]},
   Which[
    Abs[m - odd] <= 0.1 margin odd, odd,
    Abs[2. m - halves] <= (err + 2.*^-3) halves, 0.5 halves,
    True, 0.]];

(* Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket.
   It takes the logarithms of p and q. The product h Log[p] depends only on r = Log[q]/Log[p],
   so a rational function of r replaces the iterations. Its error is below 0.12 % for r <= 0.98.
   For larger r, the root is within 3.5 % of the half width from the midpoint. The error grows
   there, but the result remains positive and finite. *)
fitExponent[lnp_, lnq_] := Which[
   ! finiteQ[lnq] || lnp == 0., nan, (* a ratio is out of range, or 1 *)
   infQ[lnp], 0.,
   True, Module[{r = lnq/lnp},
    (1.09811 + r (-1.562382 + r (0.553924 + r (-0.09719 + r 0.03509))))/
     (lnp (1. + r (-1.752531 + r (0.849116 + r (-0.141262 + r 0.050565)))))]];

(* Makes the exponent from fitExponent more exact, with one step of Halley's method for
   Log[2 + q^h] - h Log[p] = 0. The step is limited to 10 times that of Newton's method. *)
refineExponent[lnp_, lnq_, h_] := Module[{qh, t, g, d, d2, k},
   qh = safeExp[lnq h];
   If[infQ[qh], Return[nan, Module]];
   t = 2. + qh;
   g = Log[t] - lnp h;
   d = lnp t - lnq qh; (* the first derivative times -t *)
   d2 = d d;
   k = g lnq lnq qh; (* from the second derivative *)
   h + g t d/(d2 - Min[k, 0.9 d2])];

(* Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both
   ends of the bracket and the point b between them. p and q are the ordinates at the ends on
   the side of b and on the opposite one, relative to that of b, and c is the width of the
   bracket relative to the distance from b to the opposite end. NaN if there is no such h up to
   maxExponent. The equation is solved as p^h = c + (c - 1) q^h, divided by q^h if q > 1. Its
   residual F(h) = a h - Log[s + v Exp[-b h]] is concave, and the exponential is at most 1 and
   known at h = 1. The first crossing, on the rising branch, is found by Halley's method.
   The result is an estimate, and it is used only if two steps agree. If q > p, there are two
   such h or none. A near miss at the maximum of F may also give a result. *)
fitSteepExponent[p_, q_, c_] := Module[{a, b, s, v, t, u, w, d, d2, g, k, dh, h = 1., p4},
   If[! (finiteQ[p] && finiteQ[q] && finiteQ[c] && p > 1. && q > 0. && c > 1.),
    Return[nan, Module]];
   (* The left side cannot reach c. These bounds need no logarithms and reject most steps at
      kinks and jumps. It is below 1 + (p/q)^h <= 1 + p/q, or at most p^h <= p^12. *)
   If[q >= p, If[c >= 1. + p/q, Return[nan, Module]],
    If[p < 2., p4 = p p; p4 = p4 p4; If[p4 p4 p4 < c, Return[nan, Module]]]];
   {a, b, s, v, t} = If[q > 1., {Log[p/q], Log[q], c - 1., c, 1./q},
     {Log[p], -Log[q], c, c - 1., q}];
   Do[ (* t = Exp[-b h] *)
    u = v t;
    w = s + u;
    d = a + b (u/w); (* F' *)
    g = Log[w] - a h; (* -F *)
    k = b b (u/w) (s/w); (* -F'' *)
    d2 = d d;
    (* beyond the maximum, or m > 1 *)
    If[d <= 0. || d2 == 0. || (i == 1 && g <= 0.), Return[nan, Module]];
    (* The step of Halley's method, at most twice that of Newton's. The next h is at most 4 h. *)
    dh = g d/Max[d2 - 0.5 g k, 0.5 d2];
    h = Min[h + dh, 4. h];
    If[! TrueQ[1. <= h <= maxExponent], Return[nan, Module]];
    If[Abs[dh] < 0.02 h, Return[h, Module]]; (* the stop is heuristic *)
    t = safeExp[-b h],
    {i, 8}];
   nan];

(* The ordinates at the ends of a bracket relative to that of its midpoint: p for the end on the
   same side of the root as the midpoint and q for the opposite one *)
ratios[ya_, yb_, y_] := If[sameSign[ya, y], {ya/y, -yb/y}, {yb/y, -ya/y}];

(* Checks if the root is flat, f(x) ~ c (x - r)^m, by fitting this model to the bisection steps:
   to both ends of the bracket and its midpoint. This needs no other evaluations of f. It finds
   a steep root too, if the bisection steps get to it first.
   It is called for the third step in a row that looks like that (steps = 3) and the next ones,
   from the ends a and b to y. The end dropped by the previous step is b0.
   Gives {power, h1, h2, unsettled}, where power is the exponent 1/m that makes the function
   linear at the root, or 1 if it is not certain: the last three exponents must settle within 5 %
   (less after each return to bisection). Those of a function like x^3 - c, which looks flat only
   from far away, drift.
   first holds the first step in the row: both ends and the midpoint. h1 and h2 are the exponents
   fitted to the last two steps. unsettled counts the steps with exponents that did not settle. *)
flatRootPower[ya_, yb_, yb0_, y_, margin_, steps_, first_, h11_, h21_, unsettled_] :=
  Module[{h1 = h11, h2 = h21, p, q, lnp, lnq, h, limit, d1, d2, m, estimate, power, refined},
   {p, q} = ratios[ya, yb, y];
   If[! (finiteQ[p] && finiteQ[q] && p > q && q > 0. && p > 1.), (* out of range *)
    Return[{1., h1, h2, unsettled}, Module]];
   If[steps == 3,
    h1 = 0.; (* fitted only if the next two agree *)
    h2 = fitExponent @@ Log[{yb0/yb, -ya/yb}]];
   lnp = Log[p];
   lnq = Log[q];
   h = fitExponent[lnp, lnq];
   limit = 0.05 margin h;
   d2 = Abs[h - h2];
   If[TrueQ[h1 == 0. && d2 <= limit], h1 = fitExponent @@ Log[ratios @@ first]];
   d1 = Abs[h2 - h1];
   {h1, h2} = {h2, h};
   (* For a pure power, both differences are just errors of the fit *)
   If[! TrueQ[d2 <= limit && d2 <= d1 + 3.*^-3 h], (* not settled *)
    Return[{1., h1, h2, unsettled + 1}, Module]];
   If[! TrueQ[0. < h <= maxExponent], Return[{1., h1, h2, unsettled}, Module]];
   (* After each return to bisection, m must be closer to an odd number. If it is neither odd, nor
      a multiple of 1/2, as for x Abs[x], it needs a more exact fit. *)
   estimate = If[h > 1., h, 1./h];
   m = snapExponent[estimate, d2/h, margin];
   power = Which[m == 0., 1., h > 1., m, True, 1./m];
   (* Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
      Sign[x] Abs[x]^3.2. Closer ones may only be biased, as at a root with different constants on
      its two sides. *)
   If[m == 0. || (Max[d1, d2] < 0.003 h && Abs[m - estimate] > 0.01 m),
    refined = refineExponent[lnp, lnq, h];
    If[TrueQ[0. < refined <= maxExponent] && (m == 0. || Abs[refined - power] > 0.01 power),
     power = refined]];
   {power, h1, h2, unsettled}];

(* Checks if the root is steep, f(x) ~ c (x - r)^m with m < 1, by fitting this model to the
   interpolation steps: to both ends of the bracket before the step, a and b0, and the point b
   inside. It is called after an interpolation step that is slow, although the bracket does not
   lag behind.
   Gives {power, {fits, p1, q1, c1, h1}}, where power is the exponent 1/m > 1 that makes the
   function linear at the root, or 1 if it is not certain: the exponents of two such steps must
   agree within 5 % (less after each return to bisection).
   fits counts the fits made. At the limit, they stop. p1 and q1 are the ratios of the ordinates
   at the first step that looks steep. It is fitted only if the next one is. c1 is its ratio of
   distances and then that of the last such step, or 0 if there is none. h1 is the last exponent
   fitted, 0 if none was tried, or -1 if the fits failed. *)
steepRootPower[xa_, ya_, xb_, yb_, xb0_, yb0_, margin_, state_] :=
  Module[{fits, p1, q1, c1, h1, c, p, q, h, err, power = 1.},
   {fits, p1, q1, c1, h1} = state;
   If[fits >= maxFits, Return[{1., state}, Module]];
   c = (xb0 - xa)/(xb - xa);
   (* f must grow less than linearly from b to b0 *)
   If[! TrueQ[(yb0 - ya)/(yb - ya) < 0.97 c], Return[{1., {fits, p1, q1, 0., 0.}}, Module]];
   p = yb0/yb;
   q = -ya/yb;
   If[c1 == 0., Return[{1., {fits, p, q, c, h1}}, Module]]; (* the first such step *)
   fits++; (* fast and closing steps between them are skipped *)
   h = fitSteepExponent[p, q, c];
   Which[
    finiteQ[h],
    If[h1 == 0., h1 = fitSteepExponent[p1, q1, c1]];
    err = Abs[h - h1];
    h1 = h;
    If[TrueQ[err <= 0.05 margin h],
     power = snapExponent[h, err/h, margin];
     (* An exponent that repeats within 0.1 % is not rounded by more than 0.2 % *)
     If[power == 0. || (err < 0.001 h && Abs[power - h] > 0.002 h), power = h]],
    h1 == 0., h1 = -1.]; (* nothing to agree with at the next step, so the first is never fitted *)
   {power, {fits, p1, q1, c, h1}}];

(* Root of f(x) = (x - r)/(p x^2 + q x + s) through a, b (with the weight of a) and the dropped
   points a0, b0. A point at infinity turns it into the 3-point model with p = 0. Distances
   are relative to the bracket width and ordinates to fa - fb, so the scale does not matter.
   The result can be NaN, or outside the bracket. *)
rationalStep[xa1_, ya1_, xb1_, yb1_, xa01_, ya01_, xb01_, yb01_, weight_] :=
  Module[{xa = xa1, ya = ya1, xb = xb1, yb = yb1, xa0 = xa01, ya0 = ya01, xb0 = xb01,
    yb0 = yb01, fa = ya1 weight, fb = yb1, w, k, gb, step, t, u, v, dy, da, db, ga, ga0, gb0,
    ca, cb, dga, den, s},
   If[Abs[fa] < Abs[fb], (* measure from the end with the smaller ordinate *)
    {xa, ya, xb, yb} = {xb, yb, xa, ya};
    {xa0, ya0, xb0, yb0} = {xb0, yb0, xa0, ya0};
    {fa, fb} = {fb, fa}];
   w = xa - xb;
   If[! finiteQ[fa] || fa - fb == 0., Return[nan, Module]]; (* bisection *)
   k = 1./(fa - fb);
   gb = fb k; (* within [-1/2, 0) *)
   step = w gb; (* the secant step *)
   If[Abs[gb] < $MinMachineNumber, (* fb k has underflowed: multiply by the width first *)
    t = w k;
    If[finiteQ[t], step = t fb]];
   u = w/(xb - xb0); (* 0 for a point at infinity *)
   v = w/(xa0 - xa);
   dy = ya - yb;
   db = dy - (yb - yb0) u;
   da = (ya0 - ya) v - dy;
   (* The curvature does not change sign: da and db have the same sign *)
   If[u == 0. || v == 0. || sameSign[da, db],
    ga = fa k; ga0 = ya0 k; gb0 = yb0 k;
    ca = ga0 u (1. + v);
    cb = gb0 v (1. + u);
    dga = ga - ga0;
    den = cb (gb dga v + ga0) + ca (ga (gb0 - gb) u + gb0);
    If[finiteQ[den] && den != 0.,
     s = -(cb dga (1. + v) + ca (ga - gb0))/den; (* in units of the secant step *)
     If[finiteQ[s], step *= Which[s < 0.3, 0.3, s > 1.7, 1.7, True, s]]]];
   xb - step];

(* The next machine number after x in the direction of y *)
nextAfter[x_, y_] := If[x == 0., Sign[y] $MinMachineNumber,
   x + Sign[y - x] (0.5 $MachineEpsilon (1. + $MachineEpsilon)) Abs[x]];

(* Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end, to
   get to the other side of the root. At b, the step is eps/2. Gives the new x and threshold.
   x is an end of the bracket if there are no numbers inside. *)
closingStep[x1_, xa_, ya_, xb_, xa0_, ya0_, eps_, threshold1_] :=
  Module[{x = x1, threshold = threshold1, h = 0.5 eps, dx = xa - xb, dy, u = 0.},
   If[Abs[x - xa] <= h,
    (* At the retained end a, it is the step of the secant through a and the point dropped
       beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
       that falls on a itself is moved. *)
    dy = Abs[ya0] - Abs[ya];
    If[finiteQ[xa0] && finiteQ[dy] && dy > 0., u = Abs[xa - xa0] (Abs[ya]/dy)];
    If[h < u < Abs[dx] - h, h = u, If[x != xa, Return[{x, threshold}, Module]]];
    x = xa - Sign[dx] h;
    threshold = Min[threshold, eps], (* if a is just flat: bisect *)
    x = xb + Sign[dx] h];
   (* If eps/2 is lost to rounding: take the next number inside *)
   Which[x == xa, x = nextAfter[xa, xb], x == xb, x = nextAfter[xb, xa]];
   {x, threshold}];

RModAB[f_, x1_?NumericQ, x2_?NumericQ, OptionsPattern[]] :=
  Block[{Internal`$EqualTolerance = 0., Internal`$SameQTolerance = 0},
   Module[{y = N@OptionValue["Target"], xtol = N@OptionValue["XTolerance"],
     ytol = N@OptionValue["YTolerance"], maxiter = OptionValue["MaxIterations"],
     xa = Min[N[x1], N[x2]], xb = Max[N[x1], N[x2]], ya, yb, xa0 = -Infinity, ya0,
     xb0 = Infinity, yb0, bisection = True, weight = 1., margin = 1., threshold = 0.,
     slowSteps = 0, fastSteps = 0, power = 1., flatSteps = 0, first, h1 = 0., h2 = 0.,
     unsettled = 0, steep = {0, 0., 0., 0., 0.}, logScale = 0., epsy, eps, width, closing, switching, x, xs, y3, ay3, m, ymin,
     lagging, wrongPower, canGoOn},
    If[! (finiteQ[xa] && finiteQ[xb] && finiteQ[y]), Return[nan, Module]];
    epsy = ytol Max[Abs[y], 1.];
    Catch[
     ya = f[xa] - y;
     If[TrueQ[Abs[ya] <= epsy], Throw[xa]];
     yb = f[xb] - y;
     If[TrueQ[Abs[yb] <= epsy], Throw[xb]];
     (* NaN has no usable sign *)
     If[nanQ[ya] || nanQ[yb] || sameSign[ya, yb], Throw[nan]];
     ya0 = ya; yb0 = yb;
     Do[
      x = 0.5 xa + 0.5 xb;
      If[! bisection,
       xs = rationalStep[xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight];
       If[insideQ[xs, xa, xb], x = xs]]; (* otherwise keep the midpoint *)
      eps = xtol Max[Abs[x], 1.];
      width = Abs[xa - xb];
      If[width <= eps, Throw[x]]; (* x-convergence *)
      closing = Min[Abs[x - xa], Abs[x - xb]] <= 0.5 eps;
      If[closing,
       {x, threshold} = closingStep[x, xa, ya, xb, xa0, ya0, eps, threshold];
       If[x == xa || x == xb, Break[]]]; (* no numbers left inside the bracket *)
      y3 = f[x] - y;
      ay3 = Abs[y3];
      If[! TrueQ[ay3 > epsy],
       If[TrueQ[ay3 <= epsy], Throw[x]];
       Throw[nan]]; (* NaN residual *)
      switching = False;
      Which[
       ! bisection, (* power is below 1 while solving for a flat root and above 1 for a steep one *)
       If[power != 1., y3 = signedPower[y3, power, logScale]; ay3 = Abs[y3]],
       nearLinearQ[ya, yb, y3, margin], switching = True,
       canBePowerQ[ya, yb, y3],
       flatSteps++;
       If[flatSteps == 1, first = {ya, yb, y3}];
       If[flatSteps >= 3 && unsettled < 12,
        {power, h1, h2, unsettled} =
         flatRootPower[ya, yb, yb0, y3, margin, flatSteps, first, h1, h2, unsettled];
        switching = power != 1.],
       True, flatSteps = 0];
      If[sameSign[yb, y3],
       If[! bisection, (* a is retained once more: Anderson-Bjorck *)
        m = 1. - Divide[y3, yb]; (* y3/yb is y3 (1/yb), which may differ from 1 if they are equal *)
        weight *= If[TrueQ[m > 0.], m, 0.5]];
       xb0 = xb; yb0 = yb,
       xa0 = xb0; ya0 = yb0;
       xb0 = xa; yb0 = ya;
       xa = xb; ya = yb;
       weight = 1.];
      xb = x; yb = y3;
      If[switching, bisection = False; flatSteps = 0; threshold = width,
       If[! bisection,
        (* The smaller residual of the bracket before this step. Its ends are now a and b0. *)
        ymin = Min[Abs[ya], Abs[yb0]];
        lagging = ! TrueQ[Abs[xb - xa] <= threshold];
        (* At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
           is not checked: a switch there would renew the limits below and weaken the worst case. *)
        If[power == 1. && 6. ay3 > ymin && ! closing && ! lagging,
         {power, steep} = steepRootPower[xa, ya, xb, yb, xb0, yb0, margin, steep];
         switching = power > 1.];
        If[switching,
         weight = 1.; slowSteps = fastSteps = 0; threshold = 0.5 Abs[xb0 - xa],
         (* Return to bisection if the bracket lags behind, unless the residual drops 42 times
            for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
            always returns. Each return makes the next switch stricter.
            The limits apply to the transformed residuals at a flat root. The true ones drop m
            times faster in digits, so they would let the bracket lag for too long.
            The power is wrong if the residual does not even halve at a flat root, or drop 8 times
            at a steep one. In the second case, the interpolation goes on without it, unless the
            bracket lags behind. *)
         wrongPower = power != 1. && If[power < 1., 2., 8.] ay3 > ymin;
         canGoOn = ! (closing || wrongPower);
         Which[
          ! (lagging || wrongPower), slowSteps = fastSteps = 0,
          canGoOn && 42. ay3 < ymin && fastSteps < 7, fastSteps++,
          canGoOn && 4. ay3 < ymin && slowSteps < 3, slowSteps++,
          True, bisection = ! (power > 1. && wrongPower && ! closing && ! lagging);
          weight = 1.; margin *= 0.5; slowSteps = fastSteps = 0;
          steep[[4]] = steep[[5]] = 0.;
          If[power != 1., (* restore the ordinates *)
           {ya, yb, ya0, yb0} = inversePower[#, 1./power, logScale] & /@ {ya, yb, ya0, yb0};
           power = 1.]];
         threshold *= 0.5]]];
      If[switching && power != 1., (* transform the ordinates *)
       logScale = If[power > 1., Log[Max[Abs[ya], Abs[yb]]], 0.];
       {ya, yb, ya0, yb0} = signedPower[#, power, logScale] & /@ {ya, yb, ya0, yb0}],
      {maxiter}];
     (* Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
        unless the end that is larger in size meets it. *)
     x = If[Abs[xa] > Abs[xb], xa, xb];
     If[Abs[xa - xb] <= xtol Max[Abs[x], 1.], x, nan]]]];

End[];
EndPackage[];
