# Rational ModAB — interactive block scheme

An interactive block scheme (flowchart) of the Rational ModAB bracketing
root-finding method, drawn from `C#/Root/Solvers/RModAB.cs`
in [ModAB-Root-Finding](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding).

The page opens on an overview of seven blocks inside the main iteration loop:

* Interpolation: the midpoint, or the root of a rational model
* Closing step: moves a point that falls within eps/2 of an end of the bracket
* Evaluation
* Switching test: is the function close enough to linear, or is the root flat (multiple) or steep?
* Bracket update, with the Anderson–Björck weight
* Steep root test: after a slow step whose bracket does not lag behind, is the root steep?
* Fallback check: return to bisection if the bracket lags behind, or if the power for a flat or a steep root is wrong

In the diagram, b is the point evaluated last and a is the opposite end of the
bracket. a₀ and b₀ are the points dropped last beyond them, at infinity until they
exist. Only a has a weight. At a flat or a steep root, f(x) ≈ c·(x − r)^m with m > 1 or
m < 1, the ordinates y are sign(f)·|f/scale|^power with power = 1/m. The scale is the larger
ordinate of the bracket at a steep root, against overflow, and 1 at a flat one. Otherwise,
power = 1.

Click a block marked ⊕ to unfold it into its detailed flowchart. Click a
frame's title bar (⊖) to fold it back. The Interpolation block has nested parts:
RationalStep, and inside it the secant step, the curvature test and the rational
model with the limits of the step (0.3 to 1.7 of the secant step). The Switching test contains
the flat root detector, with the formulas that find m from the bisection steps. The Steep
root test contains the fit of m to the interpolation steps and its rounding.

The toolbar unfolds or folds everything at once, switches between fit-to-width
and actual size, and downloads the current view as an SVG file. The page
remembers which blocks were open, in the browser's local storage.

## Files

| File | Purpose |
| --- | --- |
| `index.html` | The whole page. Self-contained: all CSS and JavaScript are inline. |
| `favicon.svg` | Tab icon, light and dark. |
| `og-image.png` | Social-card preview (1200×630). |
| `.nojekyll` | Tells GitHub Pages to serve the files as they are. |

The only external request is to Google Fonts for Inter. The page falls back to
system fonts if that request is blocked. Block sizes are measured after the font
loads, so the layout adapts to whichever font is used.

## Publishing on GitHub Pages

The folder sits in `docs/` on `main`. With *Settings → Pages* set to deploy
from branch `main`, folder `/docs`, the page appears at

> https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/

## Editing the diagram

All the content is in the `diagram data` section of the script in `index.html`:

* `n(id, type, row, col, lines, category)` adds a node: `proc`, `dec`, `term`,
  `ret`, `loop` or `join`.
* `blk(id, shape, row, col, category, title, notes, child)` adds a foldable
  block whose `child` is a diagram of its own.
* `e(from, side, to, side, label, route)` adds an arrow. Each node sits in a
  grid cell, and the layout is computed from the measured text, so nodes need
  no coordinates. `route` is only for lines that go around other nodes: `bus`
  (right side of the frame), `sideL` (left side), `sideR` and `loopL`.

In the labels, `x_1` and `x_{min}` are subscripts and `k^2` and `2^{−n}` are
superscripts.

## Local preview

Opening `index.html` directly from disk works. To serve it over HTTP instead:

```sh
python3 -m http.server -d . 8000   # then open http://localhost:8000
```
