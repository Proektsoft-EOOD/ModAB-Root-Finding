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
   Returns the root, or Indeterminate if there is no sign change, f gives NaN, or the
   tolerance is not reached within the iterations.

   The method starts with bisection and switches to interpolation when the function is
   close to linear within the bracket (nearLinearQ). An interpolation step is the root of a
   rational model through four points (rationalStep). When a is retained, its ordinate gets
   an Anderson-Bjorck weight. A step too close to an end of the bracket is moved inside
   (closingStep). The method returns to bisection when the bracket lags behind, unless the
   residual drops fast. In all functions, (xb, yb) is the point evaluated last, (xa, ya) is
   the opposite end of the bracket, and (xa0, ya0), (xb0, yb0) are the points dropped last
   beyond a and b. A side that has none yet takes it at infinity.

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
     slowSteps = 0, fastSteps = 0, epsy, eps, width, closing, switching, x, xs, y3, ay3,
     m, ymin},
    If[! (finiteQ[xa] && finiteQ[xb]), Return[nan, Module]];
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
      switching = bisection && nearLinearQ[ya, yb, y3, margin];
      If[sameSign[yb, y3],
       If[! bisection, (* a is retained once more: Anderson-Bjorck *)
        m = 1. - y3/yb;
        weight *= If[TrueQ[m > 0.], m, 0.5]];
       xb0 = xb; yb0 = yb,
       xa0 = xb0; ya0 = yb0;
       xb0 = xa; yb0 = ya;
       xa = xb; ya = yb;
       weight = 1.];
      xb = x; yb = y3;
      Which[
       switching, bisection = False; threshold = width,
       ! bisection,
       (* Return to bisection if the bracket lags behind, unless the residual drops 42 times
          for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
          always returns. Each return makes the next switch stricter. *)
       If[Abs[xb - xa] <= threshold,
        slowSteps = fastSteps = 0,
        ymin = Min[Abs[ya], Abs[yb0]];
        Which[
         ! closing && 42. ay3 < ymin && fastSteps < 7, fastSteps++,
         ! closing && 4. ay3 < ymin && slowSteps < 3, slowSteps++,
         True, bisection = True; weight = 1.; margin *= 0.5; slowSteps = fastSteps = 0]];
       threshold *= 0.5],
      {maxiter}];
     (* Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
        unless the end that is larger in size meets it. *)
     x = If[Abs[xa] > Abs[xb], xa, xb];
     If[Abs[xa - xb] <= xtol Max[Abs[x], 1.], x, nan]]]];

End[];
EndPackage[];
