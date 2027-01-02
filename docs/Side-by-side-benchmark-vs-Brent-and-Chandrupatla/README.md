# Rational ModAB, Brent and Chandrupatla — step by step

An interactive, step-by-step animation of three bracketing root-finding methods
running side by side on the same interval, over a 101-problem benchmark set.

* **Rational ModAB** — ported line by line from `Python/Native/ModAB.py`
  in [ModAB-Root-Finding](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding).
  It evaluates f at the same points as that version, bit for bit: 1259 evaluations on the 101 problems
  with the brackets of `ModAB_test.py`. The page has 1264, because it starts f01 from
  [0, 1.5]. With the original [0.5, 1.5], the first midpoint is the root.
* **Brent** — ported from `C#/Root/Solvers/Brent.cs` there, the Numerical Recipes
  *zbrent* form of Brent (1971).
* **Chandrupatla** — the published 1997 algorithm.

Each panel draws the model its method actually interpolates with: the
rational model (x − r)/(p·x² + q·x + s) for Rational ModAB, the inverse quadratic (as `x = Q(y)`)
for Brent and Chandrupatla.

In the Rational ModAB panel, b is the point evaluated last and a is the opposite end of
the bracket. a0 and b0 are the points dropped last beyond them, at infinity until they
exist (then the model goes through 3 points and p = 0). The square is the ordinate of a
with its Anderson–Björck weight, and the band shows the allowed step: 0.3 to 1.7 of the
secant step.

At a flat (multiple) or a steep root, f(x) ≈ c·(x − r)^m with m > 1 or m < 1, Rational ModAB finds m
from the bisection steps, or at a steep root from two slow interpolation steps.
The panel then draws F = sign(f)·|f|^(1/m), the function that it solves, instead of f.

Each step forward animates the reduction of the bracket: its ends close in on the next
bracket, and the part that is cut off is grey. After a method has finished, its plot does not
change. The options are:

* *Zoom to the bracket* (Z) — after the bracket has shrunk, the view zooms to it, on both axes.
  With it off, the view stays on the whole interval, and only the bracket shrinks.
* *Relative to the widest* (W) — the view of each running method is as wide as the widest bracket
  of them. They then have the same scale, and the narrower brackets look as narrow as they are in
  comparison. It is off at first.
* *Animate the bracket* (A) — with it off, the plots change at once. It is off at first if the
  system asks for reduced motion, as Windows does when its animation effects are off.

The other keys are space, arrows and Home.

## Files

| File | Purpose |
| --- | --- |
| `index.html` | The whole site. Self-contained: all CSS and JavaScript are inline. |
| `favicon.svg` | Tab icon, light and dark. |
| `og-image.png` | Social-card preview (1200×630). |
| `.nojekyll` | Tells GitHub Pages to serve the files as they are. |

The only external request is to Google Fonts for IBM Plex. The stylesheet falls
back to system fonts, so the page is fully usable if that request is blocked.
To remove it entirely, delete the three `fonts.g*` `<link>` tags in `<head>`,
or download the woff2 files and add a local `@font-face` block.

## Publishing on GitHub Pages

**Option A — the `docs/` folder of this repository (already set up).** The files
are in `docs/` on `main`. Commit and push them, then go to *Settings → Pages* and
set **Source** to *Deploy from a branch*, branch `main`, folder `/docs`. The site
then appears at

> https://proektsoft-eood.github.io/ModAB-Root-Finding/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/

**Option B — a repository of its own.** Create a repository, put these files at
its root, push, then set *Settings → Pages* to branch `main`, folder `/ (root)`.
Naming the repository `<owner>.github.io` serves it at that bare address instead.

The first build takes a minute or two. Pages serves over HTTPS, which the fonts
request needs.

## Local preview

Opening `index.html` directly from disk works. To serve it over HTTP instead:

```sh
python3 -m http.server -d . 8000   # then open http://localhost:8000
```

## Notes

* Social-card tags use a relative `og-image.png`. Most scrapers resolve that
  against the page URL; if a particular one does not, change it to the absolute
  address once the site is live, and add a matching `<link rel="canonical">`.
* The footer at the bottom of `index.html` carries the provenance of the three
  methods. It is one `<footer class="site-footer">` block and can be deleted
  without touching anything else.
