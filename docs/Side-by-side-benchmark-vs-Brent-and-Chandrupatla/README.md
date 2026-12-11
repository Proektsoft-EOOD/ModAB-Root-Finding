# Rational ModAB, Brent and Chandrupatla — step by step

An interactive, step-by-step animation of three bracketing root-finding methods
running side by side on the same interval, over a 101-problem benchmark set.

* **Rational ModAB** — ported line by line from `Python/Native/ModAB.py`
  in [ModAB-Root-Finding](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding).
* **Brent** — ported from `C#/Root/Solvers/Brent.cs` there, the Numerical Recipes
  *zbrent* form of Brent (1971).
* **Chandrupatla** — the published 1997 algorithm.

Each panel draws the model its method actually interpolates with: the
linear-fractional model for Rational ModAB, the inverse quadratic (as `x = Q(y)`)
for Brent and Chandrupatla.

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

> https://proektsoft-eood.github.io/ModAB-Root-Finding/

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
