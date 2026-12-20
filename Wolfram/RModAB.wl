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
   iterations run out.

   The steps are the same as in ModAB.py, in machine doubles. The Wolfram Language compares
   machine reals with a tolerance of a few ulps by default; the solver turns that off
   (Internal`$EqualTolerance = 0), so that every comparison is the IEEE one, as in C# and
   Python. It does not need the overflow guards of the double version where the Wolfram
   Language switches to arbitrary precision, but keeps them, so the logic stays line by
   line the same. *)

BeginPackage["RModAB`"];

RModAB::usage =
  "RModAB[f, x1, x2, opts] finds a root of f in the bracket [x1, x2] with the rational \
Modified Anderson-Bjorck method.";

Begin["`Private`"];

Options[RModAB] = {"Target" -> 0., "XTolerance" -> 1.*^-14, "YTolerance" -> 0.,
   "MaxIterations" -> 200};

nan = Indeterminate;
finiteQ[x_] := NumberQ[x];
nanQ[x_] := ! (NumberQ[x] || MatchQ[x, DirectedInfinity[1 | -1]]);
infQ[x_] := MatchQ[x, DirectedInfinity[1 | -1]];
sameSign[x_, y_] := TrueQ[(x < 0. && y < 0.) || (x > 0. && y > 0.)];

safeMidpoint[x1_, x2_] := 0.5 x1 + 0.5 x2;

safeSecant[x1_, y1_, x2_, y2_] := Module[{a = Abs[y1], b = Abs[y2], den, x},
   den = a + b;
   Which[
    ! TrueQ[den > 0.], safeMidpoint[x1, x2],
    infQ[den] && (infQ[a] || infQ[b]), safeMidpoint[x1, x2],
    True,
    If[infQ[den], a *= 0.5; b *= 0.5; den = a + b];
    x = (b/den) x1 + (a/den) x2;
    Which[x < x1, x1, x > x2, x2, True, x]]];

abFactor[y3_, ymoved_] := With[{m = 1. - y3/ymoved}, If[TrueQ[m > 0.], m, 0.5]];

RModAB[f_, x1in_?NumericQ, x2in_?NumericQ, OptionsPattern[]] :=
  Block[{Internal`$EqualTolerance = 0., Internal`$SameQTolerance = 0},
   Module[{x1 = N[x1in], x2 = N[x2in], y = N@OptionValue["Target"],
     xtol = N@OptionValue["XTolerance"], ytol = N@OptionValue["YTolerance"],
     maxiter = OptionValue["MaxIterations"], epsy, y1, y2, f1, f2, side = 0,
     bisection = True, threshold, cc = 2., plateauRatio = 0.99, margin = 1.,
     maxResidualSteps = 3, residualSteps = 0, last = 0, xl = nan, fl = nan, xr = nan,
     fr = nan, dx, x3, epsx, df, pl, pr, t, k, q1, c, ql, qr, s, u, v, ga, gb, gc, qr1,
     u1, v1, den, xp, fp, qp, a, lim, dev, h, switching, y3, dy, ym, r, kk, ay3, yl, yr,
     ymin},
    If[x2 < x1, {x1, x2} = {x2, x1}];
    epsy = ytol Max[Abs[y], 1.];
    Catch[
     y1 = f[x1] - y;
     If[TrueQ[Abs[y1] <= epsy], Throw[x1]];
     y2 = f[x2] - y;
     If[TrueQ[Abs[y2] <= epsy], Throw[x2]];
     (* NaN has no usable sign *)
     If[nanQ[y1] || nanQ[y2] || sameSign[y1, y2], Throw[nan]];
     f1 = y1; f2 = y2; (* true residuals, kept unmodified by the A&B corrections *)
     threshold = x2 - x1;
     Do[
      dx = x2 - x1;
      If[bisection,
       x3 = safeMidpoint[x1, x2];
       epsx = xtol Max[Abs[x3], 1.],
       (* A&B phase: rational step through both dropped endpoints (4 points), or through
          the one dropped last (3 points), or the A&B secant across an inflection *)
       df = f2 - f1;
       pl = df (x1 - xl) - (f1 - fl) dx;
       pr = (fr - f2) dx - df (xr - x2);
       If[TrueQ[pl < 0. < pr] || TrueQ[pr < 0. < pl],
        x3 = safeSecant[x1, y1, x2, y2],
        t = nan;
        If[TrueQ[y2 != 0.],
         k = 1./y2;
         If[finiteQ[k],
          q1 = y1 k; c = 1. - q1;
          If[! (nanQ[xl] || nanQ[xr]),
           (* 4-point model *)
           ql = fl k; qr = fr k; s = 1./dx;
           u = (x1 - xl) s; v = (xr - x2) s;
           ga = qr (ql c u + (ql - q1));
           qr1 = 1. - qr; u1 = 1. + u; v1 = 1. + v;
           gb = ql (q1 qr1 + qr c v);
           gc = q1 (ql qr1 u1 + qr (1. - ql) v);
           den = gb u u1 + ga v v1;
           If[finiteQ[den] && TrueQ[den != 0.], t = dx gc u v1/den],
           (* 3-point model *)
           If[last == 1, xp = xl; fp = fl, xp = xr; fp = fr];
           qp = fp k; u = xp - x1;
           den = dx (qp - q1) - u qp c;
           If[finiteQ[den] && TrueQ[den != 0.], t = dx u q1 (qp - 1.)/den]]]];
        If[finiteQ[t],
         a = Abs[q1];
         lim = 0.7 If[a < 1., dx a, dx];
         dev = t c + dx q1;
         If[Abs[dev] > lim, t = (If[dev < 0., -lim, lim] - dx q1)/c];
         t += x1;
         x3 = If[t < x2, t, x2],
         x3 = safeSecant[x1, y1, x2, y2]]];
       epsx = xtol Max[Abs[x3], 1.];
       (* Closing step: keep the A&B point at least epsx/2 from the endpoint just evaluated *)
       h = 0.5 epsx;
       If[last == 1,
        If[x3 - x1 < h && x1 + h < x2, x3 = x1 + h],
        If[x2 - x3 < h && x2 - h > x1, x3 = x2 - h]]];
      If[dx <= epsx, Throw[x3]]; (* x-convergence *)
      switching = False;
      If[bisection,
       y3 = f[x3] - y;
       dy = f2 - f1;
       If[finiteQ[dy],
        ym = (f1 + f2) 0.5; (* chord ordinate at the midpoint *)
        r = 1. - Abs[ym/dy]; (* symmetry factor *)
        kk = r r; (* deviation factor *)
        If[TrueQ[Abs[ym - y3] < (kk Abs[ym] + kk Abs[y3]) margin],
         bisection = False; switching = True;
         threshold = cc dx;
         y1 = f1; y2 = f2]],
       (* reuse the stored true residual if x3 was clamped onto an endpoint *)
       y3 = Which[x3 == x1, f1, x3 == x2, f2, True, f[x3] - y];
       threshold *= 0.5];
      ay3 = Abs[y3];
      If[! TrueQ[ay3 > epsy],
       If[TrueQ[ay3 <= epsy], Throw[x3]];
       Throw[nan]]; (* NaN residual *)
      If[bisection,
       If[sameSign[f1, y3],
        xl = x1; fl = f1; x1 = x3; f1 = y3; last = 1,
        xr = x2; fr = f2; x2 = x3; f2 = y3; last = -1],
       yl = f1; yr = f2; (* true residuals of the bracket before the update *)
       If[sameSign[f1, y3],
        Which[side == 1, y2 *= abFactor[y3, y1],
         ! switching || ay3 <= plateauRatio Abs[yl], side = 1];
        If[x3 != x1, xl = x1; fl = f1];
        x1 = x3; y1 = y3; f1 = y3; last = 1,
        Which[side == -1, y1 *= abFactor[y3, y2],
         ! switching || ay3 <= plateauRatio Abs[yr], side = -1];
        If[x3 != x2, xr = x2; fr = f2];
        x2 = x3; y2 = y3; f2 = y3; last = -1];
       (* Fallback to bisection if A&B does not shrink the bracket, unless the residual
          drops more than 42 times, or more than 4 times for at most 3 steps in a row *)
       If[x2 - x1 > threshold,
        ymin = Min[Abs[yl], Abs[yr]];
        Which[
         42 ay3 < ymin, Null,
         residualSteps < maxResidualSteps && 4 ay3 < ymin, residualSteps++,
         True, bisection = True; side = 0; margin *= 0.5; residualSteps = 0],
        residualSteps = 0]],
      {maxiter}];
     nan]]];

End[];
EndPackage[];
