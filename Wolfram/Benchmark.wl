(* ::Package:: *)

(* RModAB vs the FindRoot methods of the Wolfram Language on the 101 test problems.
   Run:  wolframscript -file Benchmark.wl
   or evaluate it in a notebook in this folder. Writes "Benchmark results.md". *)

$dir = Quiet@Check[
    If[StringQ[$InputFileName] && $InputFileName =!= "",
     DirectoryName[$InputFileName], NotebookDirectory[]], Directory[]];
Get[FileNameJoin[{$dir, "RModAB.wl"}]];
Get[FileNameJoin[{$dir, "TestFunctions.wl"}]];

$tol = 1.*^-14;      (* x tolerance: |bracket| <= tol*max(|x|, 1) for RModAB *)
$goal = 14;          (* AccuracyGoal and PrecisionGoal for FindRoot *)
$maxIterations = 500;(* MaxIterations for FindRoot *)

(* IEEE comparisons inside f, as in C# and Python (see RModAB.wl) *)
SetAttributes[exact, HoldAll];
exact[expr_] := Block[{Internal`$EqualTolerance = 0., Internal`$SameQTolerance = 0}, expr];

(* Each solver gets f as a black box that counts its calls *)
runRModAB[{_, f_, a_, b_}] := Module[{n = 0, g, x},
   g = Function[z, n++; exact[f[z]]];
   x = RModAB[g, a, b, "XTolerance" -> $tol];
   {x, n}];

runFindRoot[{_, f_, a_, b_}, method_, start_] := Module[{n = 0, g, z, x},
   g[w_?NumericQ] := (n++; exact[f[w]]);
   (* Replace does not run FindRoot again if it returns unevaluated, as on f100 *)
   x = Quiet[Replace[FindRoot[g[z], start[z, a, b], Method -> method,
       AccuracyGoal -> $goal, PrecisionGoal -> $goal, MaxIterations -> $maxIterations],
      {{_ -> root_} :> root, _ -> Indeterminate}]];
   {If[NumberQ[x], x, Indeterminate], n}];

bracket = {#1, #2, #3} &;          (* two starting values: the ends of the bracket *)
midpoint = {#1, (#2 + #3)/2} &;    (* one starting value: the middle of the bracket *)

$methods = {
   {"RModAB", runRModAB},
   {"Brent", runFindRoot[#, "Brent", bracket] &},
   {"Automatic", runFindRoot[#, Automatic, bracket] &},
   {"Secant", runFindRoot[#, "Secant", bracket] &},
   {"Newton", runFindRoot[#, "Newton", midpoint] &},
   {"ACNewton", runFindRoot[#, "AffineCovariantNewton", midpoint] &}};

(* A returned x is "ok" if f is 0 at x or changes sign within 4*tol*max(1, |x|) of it,
   "out" if it is such a root but outside the bracket, and "F" (failed) otherwise. *)
signChange[u_, v_] := TrueQ[(u <= 0 && v >= 0) || (u >= 0 && v <= 0)];
grade[{_, f_, a_, b_}, x_] := exact@Module[{d, fx, fm, fp, root},
    If[! (NumberQ[x] && Im[x] == 0), Return["F", Module]];
    d = 4 $tol Max[1., Abs[x]];
    {fm, fx, fp} = Quiet[f /@ {x - d, x, x + d}];
    root = TrueQ[fx == 0] || signChange[fm, fx] || signChange[fx, fp];
    Which[! root, "F", a - d <= x <= b + d, "ok", True, "out"]];

$results = Table[
   Module[{res = #[[2]][p] & /@ $methods},
    <|"Name" -> p[[1]], "Evals" -> res[[All, 2]], "Roots" -> res[[All, 1]],
     "Status" -> (grade[p, #] & /@ res[[All, 1]])|>],
   {p, $ModABProblems}];

(* ---------- Markdown ---------- *)

names = $methods[[All, 1]];
nm = Length[names];
evals = Lookup[$results, "Evals"];
status = Lookup[$results, "Status"];
row[cells_] := "| " <> StringRiffle[ToString /@ cells, " | "] <> " |";
sep[n_] := "|---" <> StringRepeat["|---:", n] <> "|";
fmt2[x_] := ToString[NumberForm[N[x], {Infinity, 2}, NumberPadding -> {"", "0"}]];
solvedBy[set_] := Flatten@Position[status, s_ /; AllTrue[s[[set]], # === "ok" &], {1}, Heads -> False];
commonAll = solvedBy[Range[nm]];
commonBr = solvedBy[{1, 2}];
sumOn[idx_] := Total[evals[[idx]]];
countOf[tag_] := Count[#, tag] & /@ Transpose[status];

summary = {
   "| | " <> StringRiffle[names, " | "] <> " |", sep[nm],
   row[Prepend[Total[evals], "evals, all 101"]],
   row[Prepend[sumOn[commonBr], "evals on the " <> ToString[Length[commonBr]] <>
      " problems RModAB and Brent both solve"]],
   row[Prepend[sumOn[commonAll], "evals on the " <> ToString[Length[commonAll]] <>
      " problems all methods solve"]],
   row[Prepend[fmt2 /@ (sumOn[commonAll]/First[sumOn[commonAll]]),
      "relative to RModAB, on those " <> ToString[Length[commonAll]]]],
   row[Prepend[countOf["ok"], "ok"]],
   row[Prepend[countOf["out"], "root outside the bracket"]],
   row[Prepend[countOf["F"], "failed"]]};

(* RModAB vs each method, on the problems that both solve *)
pair[j_] := Module[{idx = solvedBy[{1, j}], e1, ej, d},
   e1 = evals[[idx, 1]]; ej = evals[[idx, j]]; d = ej - e1;
   {Length[idx], Total[e1], Total[ej], fmt2[Total[ej]/Total[e1]],
    fmt2[Total[e1]/Length[idx]], fmt2[Total[ej]/Length[idx]],
    Count[d, _?Positive], Count[d, 0], Count[d, _?Negative]}];
pairLabels = {"Problems that both solve", "Evaluations, RModAB", "Evaluations, FindRoot method",
   "FindRoot method relative to RModAB", "Average per problem, RModAB",
   "Average per problem, FindRoot method", "RModAB needs fewer", "Same", "Method needs fewer"};
pairwise = Join[
   {"| | " <> StringRiffle[Rest[names], " | "] <> " |", sep[nm - 1]},
   MapThread[row[Prepend[#2, #1]] &, {pairLabels, Transpose[pair /@ Range[2, nm]]}]];

mark[e_, s_] := ToString[e] <> Switch[s, "ok", "", "out", " o", _, " F"];
perProblem = Join[
   {"| func | " <> StringRiffle[names, " | "] <> " |", sep[nm]},
   MapThread[row[Prepend[MapThread[mark, {#2, #3}], #1]] &,
    {Lookup[$results, "Name"], evals, status}]];

md = StringRiffle[Join[{
     "# RModAB vs Wolfram Language FindRoot on the 101 problems",
     "",
     "Wolfram Language " <> ToString[NumberForm[$VersionNumber, {3, 1}]] <> "." <> ToString[$ReleaseNumber] <>
      " (" <> $SystemID <> "), run on " <> DateString[{"Day", ".", "Month", ".", "Year"}] <> ".",
     "",
     "* `RModAB` - the rational Modified Anderson-Bjorck method, `RModAB.wl` (port of `Python/Native/ModAB.py`), xtol = 1e-14, ytol = 0, at most 200 iterations",
     "* `Brent` - `FindRoot[f[x], {x, a, b}, Method -> \"Brent\"]`",
     "* `Automatic` - `FindRoot[f[x], {x, a, b}]`, the method FindRoot picks for two starting values",
     "* `Secant` - `FindRoot[f[x], {x, a, b}, Method -> \"Secant\"]`",
     "* `Newton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> \"Newton\"]`, derivatives by finite differences",
     "* `ACNewton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> \"AffineCovariantNewton\"]`",
     "",
     "FindRoot runs with AccuracyGoal -> " <> ToString[$goal] <> ", PrecisionGoal -> " <>
      ToString[$goal] <> " and MaxIterations -> " <> ToString[$maxIterations] <>
      ", in machine precision. Every solver gets f as a black box (`f[x_?NumericQ]`) that counts its calls.",
     "",
     "Every returned x is checked the same way: **ok** if f is 0 at x or changes sign within 4 * 1e-14 * max(1, |x|) of it, **o** if such a root lies outside the bracket [a, b], **F** (failed) otherwise, or if no number is returned.",
     "",
     "## Summary",
     ""}, summary, {
     "",
     "## RModAB vs each method, on the problems both solve",
     "",
     "Each column compares RModAB with one method on the problems that both solve (ok). The Brent column is RModAB vs Brent.",
     ""}, pairwise, {
     "",
     "## Per problem",
     "",
     "Function evaluations (o = root outside the bracket, F = failed).",
     ""}, perProblem, {""}], "\n"];

Export[FileNameJoin[{$dir, "Benchmark results.md"}], md, "Text", CharacterEncoding -> "UTF8"];
md
