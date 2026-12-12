# ModAB, step by step — animated Rational ModAB

An interactive animation of the Rational ModAB bracketing root-finding method.
The algorithm is a line-by-line JavaScript port of `Python/Native/ModAB.py`
in [ModAB-Root-Finding](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding).
For each function and interval, the page runs the method to convergence and then
plays every step inside every iteration:

* **Bisection:** the midpoint, the chord value yₘ, the evaluation of f(x₃) and
  the linearity test. The test's tolerance is drawn as a band around yₘ. If
  f(x₃) falls inside the band, the method switches to A&B.
* **A&B:**
  * the A&B-corrected ordinates, drawn next to the true residuals
  * the A&B secant point xₛ and the curvature test on the dropped endpoints x_l and x_r
  * the rational model and its root r. Once an endpoint has been dropped on each
    side, this is the 4-point model g(x) = (x − r)/(p·x² + q·x + s) through the
    A&B-corrected bracket and both dropped endpoints (x_l, f_l), (x_r, f_r), with
    their true residuals. Until then it is the 3-point model
    g(x) = (x − r)/(p·x + q) through the bracket and the endpoint dropped last.
    The log names the step "Rational 4-pt" or "Rational 3-pt".
  * the safeguard window xₛ ± 0.7·d, with the clamp animated when r falls outside it
  * the closing step, when it applies
  * the bracket update
  * the A&B correction, as a step of its own when the same endpoint is replaced
    twice in a row: the kept ordinate shrinks by m = 1 − y₃/y_moved (or 0.5),
    and the secant pivots so that its zero moves from "xₛ before" to "next xₛ",
    towards the far endpoint. With the rational step, x₃ usually lands on
    alternating sides of the root, so corrections are rare on smooth problems:
    f01 and f05 have none. f51, f64, f78, f79, f81 and f84 show several.
  * the threshold check, and the fallback to bisection when it fails

The view zooms smoothly onto each new bracket, down to widths of about 1e-14,
and uses offset tick labels at deep zoom. The y-range is set by the bracket
endpoints' ordinates and widened to fit f(x₃) when the new point falls outside
it. Other points outside the view, such as the dropped endpoints, are shown as
▲ markers on the plot edge.

The page also shows the current mode, side, margin and evaluation count, a
convergence chart (bracket width and |f(x₃)|, log scale) and an iteration log.
Both fill in as the animation goes: an iteration's log row and its |f(x₃)| dot
appear when f(x₃) is evaluated, and its bracket width appears when the bracket
is updated. Clicking a row in the log replays that iteration.

When the bracket width drops below xtol, the solver returns one more interpolated
point without evaluating it. The log's last row, "Result" (pale dot), shows
that x*. Its f(x*) is computed only for display and is not counted as an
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

The port matches `ModAB.py` exactly. f01 isn't compared, because its bracket
differs (see above). Of the other 100 problems, 95 give the same root and
evaluation count as the Python version. f14, f30, f58, f68 and f100 end one or
two units in the last place away, and f68 takes one more evaluation. The reason
is the math library: the browser's `pow`, `exp`, `atan` and `cbrt` round the
last bit differently from the C library's for about 10% of arguments, and that
is enough to change the path of those runs. On 300 random rational functions
built only from + − × ÷, which round identically in both languages, every root
and evaluation count matches, including 991 4-point steps.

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
