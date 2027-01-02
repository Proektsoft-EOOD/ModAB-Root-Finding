# ModAB, step by step — animated Rational ModAB

An interactive animation of the Rational ModAB bracketing root-finding method.
The algorithm is a line-by-line JavaScript port of `Python/Native/ModAB.py`
in [ModAB-Root-Finding](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding).
In the page, b is the end of the bracket evaluated last and a is the opposite end.
a₀ and b₀ are the points dropped last beyond a and b.

For each function and interval, the page runs the method to convergence and then
plays every step inside every iteration:

* **Bisection:** the midpoint x, the chord value yₘ, the evaluation of f(x) and
  the linearity test. The test's tolerance is drawn as a band around yₘ. If
  f(x) falls inside the band, the method switches to A&B.
* **Flat or steep root**, f(x) ≈ c·(x − r)^m with m > 1 (flat, a multiple root) or m < 1 (steep):
  * from the third bisection step in a row that looks flat or steep, the function c·(x − r)^m
    through both ends of the bracket and the midpoint, with its m. If the last three values of m
    agree, the method switches to A&B.
  * at a steep root, also after a slow A&B step whose bracket does not lag behind: the same
    function through both ends of the bracket before the step and the new point. If two such
    steps agree on m, the A&B steps go on with F.
  * the change of the curve from f to F = sign(f)·|f|^(1/m), which is nearly linear at the
    root. At a steep root, f is first divided by the larger ordinate of the bracket, against
    overflow. The A&B steps then work with F. The log shows m at the switch, e.g.
    "Bisection → A&B, m = 3" or "A&B secant (inflection), m = 1/3". Its f(x) column is always f itself.
  * the change back to f, if m turns out to be wrong
* **A&B:**
  * the weight w of a, drawn as the ordinate w·f(a) next to the residual f(a).
    The latest point b never has a weight.
  * the A&B secant point xₛ. The step is measured from the end with the smaller
    ordinate.
  * the curvature test on a₀ and b₀. If the curvature changes sign, the plain
    A&B secant is used.
  * the rational model g(x) = (x − r)/(p·x² + q·x + s) through a, b, a₀ and b₀,
    and its root r. A side that has no dropped point yet takes it at infinity,
    which gives p = 0 and a model through 3 points. The log names the step
    "Rational 4-pt" or "Rational 3-pt".
  * the limits of the step, 0.3 to 1.7 of the secant step. A step outside them is
    moved to the nearer limit ("limited" in the log).
  * the closing step, if x falls within half the tolerance of a or b
  * the bracket update: x becomes b. If f(x) has the sign of f(a), the old b
    becomes a and the old a is dropped. Otherwise a is retained.
  * the A&B weight, as a step of its own when a is retained: w is multiplied by
    m = 1 − f(x)/f(b), or by 0.5 if m ≤ 0, where b is the end before the update.
    The secant pivots, so that its zero moves from "xₛ before" to "next xₛ",
    towards a. In 87 of the 101 test problems, this happens 0 to 3 times. f76, f79,
    f81 and f101 show it 7 to 19 times.
  * the threshold check. The method returns to bisection if the bracket lags
    behind the one that bisection would have reached, unless |f(x)| drops 42 times
    (up to 7 steps) or 4 times (up to 3 steps). At a flat root, it also returns if
    |F(x)| does not even halve. At a steep root, F is dropped if |F(x)| does not drop 8 times,
    and the A&B steps go on with f, unless the bracket lags behind. Each return, and each
    dropped F, halves the margin of the linearity test.

The view zooms smoothly onto each new bracket, down to widths of about 1e-14,
and uses offset tick labels at deep zoom. The y-range is set by the bracket
endpoints' ordinates and widened to fit f(x) when the new point falls outside
it. Other points outside the view, such as the dropped endpoints, are shown as
▲ markers on the plot edge.

The page also shows the current mode, weight, margin and evaluation count, a
convergence chart (bracket width and |f(x)|, log scale) and an iteration log.
Both fill in as the animation goes: an iteration's log row and its |f(x)| dot
appear when f(x) is evaluated, and its bracket width appears when the bracket
is updated. Clicking a row in the log replays that iteration.

When the bracket is not wider than xtol·max(|x|, 1), the solver returns one more
interpolated point without evaluating it. The log's last row, "Result" (pale
dot), shows that x*. Its f(x*) is computed only for display and is not counted as an
evaluation. This matters after a closing step: the closing step deliberately
lands xtol/2 past the root to close the bracket, so its residual can be larger
than the previous step's, while the returned x* is closer to the root.

## Test problems

The dropdown holds the 101 problems of `Python/Native/ModAB_test.py`. They are
written as editable expressions, for example f101 is `if(x < 0, -x*x, 7*x*x)`.
One bracket differs from the test file: f01 uses [0, 1.5] instead of [0.5, 1.5].
With the symmetric bracket, the first midpoint lands exactly on the root x = 1,
so the run would end after one step.
You can also type your own function.

The expression syntax has:

* operators `+ - * / ^`, with unary minus binding below `^`, so `-x^2` is −(x²)
* the comparisons `< <= > >= == !=` and `if(condition, a, b)`
* the constants `pi`, `e` and `inf`
* the functions `sin cos tan asin acos atan sinh cosh tanh exp ln log log10
  log2 sqrt cbrt abs sign floor ceil min max pow atan2 hypot`

The solver evaluates f at the same points as `ModAB.py`, bit for bit, when both use the
same math functions. This was checked against `TypeScript/ModAB.ts`, the port of `ModAB.py`
that runs on the same JavaScript engine: on the 101 test problems with the brackets of the test
file (1259 evaluations) and on more than 19 000 other cases: random brackets, flat and steep
roots, jumps, poles, very large and very small function values, and tolerances down to 0.
The page calculates f and the
powers with the browser's math functions, which can round the last bit differently from
Python's. In Chrome 156, all 101 problems of the page still give the same evaluation
count as in Python, and the same root, except for f26, where the roots differ by 1.2e-14.

## Controls

| Control | Action |
| --- | --- |
| Play / Pause, Space | Run or stop the animation; it plays to convergence. |
| ▶, → | Animate the next step, then stop. |
| ◀, ← | Previous step. |
| ⟲ | Restart. |
| ⇥ | Jump to the result. |
| Speed | 0.25× to 8×. |

The last function and interval are remembered in the browser's local storage.

## Files

| File | Purpose |
| --- | --- |
| `index.html` | The whole page. Self-contained: all CSS and JavaScript are inline. |
| `favicon.svg` | Tab icon, light and dark. |
| `og-image.png` | Social-card preview (1200×630). |
| `.nojekyll` | Tells GitHub Pages to serve the files as they are. |

The only external request is to Google Fonts for Hanken Grotesk. The page falls
back to system fonts if that request is blocked. Light and dark themes follow
the system setting.

## Publishing on GitHub Pages

The folder sits in `docs/` on `main`. With *Settings → Pages* set to deploy
from branch `main`, folder `/docs`, the page appears at

> https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-step-by-step/

## Local preview

Opening `index.html` directly from disk works. To serve it over HTTP instead:

```sh
python3 -m http.server -d . 8000   # then open http://localhost:8000
```
