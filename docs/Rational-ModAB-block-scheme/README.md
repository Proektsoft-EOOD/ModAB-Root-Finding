# Rational ModAB — interactive block scheme

An interactive block scheme (flowchart) of the Rational ModAB bracketing
root-finding method, drawn from `C#/Root/Solvers/RModAB.cs`
in [ModAB-Root-Finding](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding)
(commit 703cd03).

The page opens on an overview of six blocks inside the main iteration loop:

* Interpolation
* Convergence check
* Switching check
* A&B step
* Bisection step
* Fallback check

Click a block marked ⊕ to unfold it into its detailed flowchart. Click a
frame's title bar (⊖) to fold it back. Some blocks have nested parts that unfold
one level deeper:

* Interpolation: CurvatureChangesSign, RationalStep4 (the 4-point rational
  model, used once an endpoint has been dropped on each side), RationalStep
  (the 3-point model, used until then), SafeSecant and the closing step.
* A&B step: the left and right endpoint updates.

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
  no coordinates.

In the labels, `x_1` and `x_{min}` are subscripts and `k^2` and `2^{−n}` are
superscripts.

## Local preview

Opening `index.html` directly from disk works. To serve it over HTTP instead:

```sh
python3 -m http.server -d . 8000   # then open http://localhost:8000
```
