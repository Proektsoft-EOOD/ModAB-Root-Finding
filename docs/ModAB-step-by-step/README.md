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
  * the rational model g(x) = (x − r)/(p·x + q) and its root r
  * the safeguard window xₛ ± 0.7·d, with the clamp animated when r falls outside it
  * the closing step, when it applies
  * the bracket update with the A&B factor m
  * the threshold check, and the fallback to bisection when it fails

The view zooms smoothly onto each new bracket, down to widths of about 1e-14,
and uses offset tick labels at deep zoom. The y-range is set by the bracket
endpoints' ordinates. Points outside the view are shown as ▲ markers on the
plot edge.

The page also shows the current mode, side, margin and evaluation count, a
convergence chart (bracket width and |f(x₃)|, log scale) and an iteration log.
Clicking a row in the log replays that iteration.

## Test problems

The dropdown holds the 101 problems of `Python/Native/ModAB_test.py`. They are
written as editable expressions, for example f101 is `if(x < 0, -x*x, 7*x*x)`.
You can also type your own function.

The expression syntax has:

* operators `+ - * / ^`, with unary minus binding below `^`, so `-x^2` is −(x²)
* the comparisons `< <= > >= == !=` and `if(condition, a, b)`
* the constants `pi`, `e` and `inf`
* the functions `sin cos tan asin acos atan sinh cosh tanh exp ln log log10
  log2 sqrt cbrt abs sign floor ceil min max pow atan2 hypot`

On 96 of the 101 problems, the port gives the same root and evaluation count as
`ModAB.py`. f46, f59, f68, f70 and f88 end one unit in the last place away. The
browser's `exp`, `log` and `pow` round the last bit differently from the C
library's for about 10% of arguments, and that is enough to change the path of
those runs.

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
