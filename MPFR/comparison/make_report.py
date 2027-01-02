"""
Side-by-side comparison of RModAB and Brent's method (zeroin) in MPFR on the
101 test problems: a Markdown table and a LaTeX report with the convergence
charts of every problem.

    ../bin/trace 1000 > ../bin/trace_1000.txt
    python make_report.py 1000            -> RModAB-vs-Brent-1000.md, .tex
    tectonic RModAB-vs-Brent-1000.tex     -> RModAB-vs-Brent-1000.pdf

The trace (see trace.c) gives every evaluated point as log10|x_k - x*| and
the kind of step. The order of convergence is measured as on the page
docs/ModAB-multiple-precision: q_k = log(e_k/e_k-1) / log(e_k-1/e_k-2) for
interpolation steps above the precision floor (2^10 units in the last place
of the working precision). The estimate is the geometric mean of q_k over the
last run of such steps, without its first step when the run has three or more,
since the steps of Brent's method have no cycle of sides. (The page averages
only the last whole cycle.)
"""
import json
import math
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOLVERS = ('rmodab', 'brent')
LABEL = {'rmodab': 'RModAB', 'brent': 'Brent'}
TRIPLE = {'f24', 'f25', 'f26', 'f28', 'f43', 'f44', 'f45', 'f72', 'f73', 'f74', 'f83'}
MAXPTS = 300          # points per series in the charts


def read_trace(path):
    data = {}
    cur = None
    with open(path, encoding='ascii') as fh:
        for line in fh:
            t = line.split()
            if t[0] == 'P':
                cur = dict(name=t[1], prec=int(t[2]), wprec=int(t[3]), floor=float(t[4]),
                           tol=float(t[5]), xstar=float(t[6]), ref=t[7], S={}, X={s: [] for s in SOLVERS})
                data[cur['name']] = cur
            elif t[0] == 'S':
                cur['S'][t[1]] = dict(status=t[2], n=int(t[3]), err=float(t[4]), limit=int(t[5]))
            elif t[0] == 'X':
                cur['X'][t[1]].append((int(t[2]), float(t[3]), t[4]))
    return data


def order(points, floor):
    """q_k for each point (None where undefined) and the estimate, as on the page."""
    n = len(points)
    el = [p[1] for p in points]
    kind = [p[2] for p in points]

    def ok(i):
        return i >= 0 and math.isfinite(el[i]) and el[i] > floor
    q = [None] * n
    for i in range(2, n):
        if kind[i] != 'I' or kind[i - 1] != 'I':
            continue
        if not (ok(i) and ok(i - 1) and ok(i - 2)):
            continue
        d1, d0 = el[i] - el[i - 1], el[i - 1] - el[i - 2]
        if d1 < 0 and d0 < 0:
            q[i] = d1 / d0
    last = next((i for i in range(n - 1, -1, -1) if q[i] is not None), -1)
    if last < 0:
        return q, None
    m = last
    while m - 1 >= 0 and q[m - 1] is not None:
        m -= 1
    if last - m + 1 >= 3:
        m += 1
    est = math.exp(sum(math.log(q[i]) for i in range(m, last + 1)) / (last - m + 1))
    return q, dict(q=est, first=m + 1, last=last + 1, count=last - m + 1)


def thin(seq, maxn=MAXPTS):
    if len(seq) <= maxn:
        return list(seq)
    step = (len(seq) - 1) / (maxn - 1)
    idx = sorted({round(j * step) for j in range(maxn)})
    return [seq[i] for i in idx]


def fmt_order(o, with_count=True):
    if o is None:
        return '—'
    return f"{o['q']:.3f} ({o['count']})" if with_count else f"{o['q']:.3f}"


def problems():
    groups = json.load(open(HERE / 'problems.json', encoding='utf-8'))
    return groups


def analyse(data):
    for d in data.values():
        d['O'] = {}
        d['Q'] = {}
        for s in SOLVERS:
            d['Q'][s], d['O'][s] = order(d['X'][s], d['floor'])
        sb = d['S']['brent']
        d['over'] = sb['n'] - 2 > sb['limit']


def summary(data):
    tot = {s: sum(d['S'][s]['n'] for d in data.values()) for s in SOLVERS}
    ratios = [d['S']['brent']['n'] / d['S']['rmodab']['n'] for d in data.values()]
    fewer = sum(d['S']['brent']['n'] < d['S']['rmodab']['n'] for d in data.values())
    equal = sum(d['S']['brent']['n'] == d['S']['rmodab']['n'] for d in data.values())
    more = len(data) - fewer - equal
    split = {}
    for key, sel in (('triple', lambda n: n in TRIPLE), ('other', lambda n: n not in TRIPLE)):
        split[key] = {s: sum(d['S'][s]['n'] for n, d in data.items() if sel(n)) for s in SOLVERS}
        split[key]['count'] = sum(1 for n in data if sel(n))
    med = {}
    for s in SOLVERS:
        qs = [d['O'][s]['q'] for d in data.values() if d['O'][s] and d['O'][s]['count'] >= 3]
        med[s] = (statistics.median(qs) if qs else None, len(qs))
    over = [n for n, d in data.items() if d['over']]
    return dict(tot=tot, gmean=math.exp(sum(map(math.log, ratios)) / len(ratios)),
                fewer=fewer, equal=equal, more=more, split=split, med=med, over=over)


# ------------------------------------------------------------------ Markdown

def markdown(data, groups, dps, sm, path):
    any_d = next(iter(data.values()))
    prec, wprec = any_d['prec'], any_d['wprec']
    L = []
    w = L.append
    w(f"# RModAB vs Brent's method at {dps} digits (MPFR)\n")
    w(f"The 101 test problems solved to {dps} digits ({prec} bits; the solvers work with "
      f"{wprec}) by RModAB (`modab_mpfr_find_root`) and by Brent's zeroin "
      f"(`brent_mpfr_find_root` in [test/brent_mpfr.c](../test/brent_mpfr.c)). "
      "Both stop when the bracket is narrower than 2^(11 − working bits)·max(1, |x|). "
      "Brent runs with no step limit. A † marks the problems where it needs more steps than "
      "the default limit, max(200, 2·working bits + log₂(b − a)), which RModAB never reaches. "
      "RModAB evaluates f at a lower precision while the bracket is wide, and Brent always at "
      "the working precision. All evaluations count the same here.\n")
    w("**Order** is the measured order of convergence, as on the page "
      "[ModAB-multiple-precision](../../docs/ModAB-multiple-precision/README.md). "
      "Every evaluated point gets its error eₖ = |xₖ − x*|, where x* is a reference root found "
      "by RModAB from the same bracket with 64 more bits. For two consecutive interpolation steps "
      "above the precision floor (2¹⁰ units in the last place of the working precision), "
      "qₖ = log(eₖ/eₖ₋₁) / log(eₖ₋₁/eₖ₋₂). The order is the geometric mean of qₖ over the last run "
      "of such steps, without its first step when the run has three or more; the number of steps "
      "used is in parentheses. (The page averages only the last whole cycle of the sides of the "
      "new points, which Brent's method does not have.) Bisection steps, RModAB's closing steps and Brent's minimal steps "
      "(a move of the tolerance) are not interpolation steps. A dash means there were no two "
      "consecutive interpolation steps above the floor (the root was found by bisection, or "
      "exactly). Reference values: 1.618 (secant), √3 ≈ 1.732, 1.839 (inverse quadratic "
      "interpolation) and 1.870 (RModAB's 4-point step, the typical case).\n")
    w("Charts of every problem: [RModAB-vs-Brent-%d.pdf](RModAB-vs-Brent-%d.pdf).\n" % (dps, dps))
    t = sm['tot']
    w("## Summary\n")
    w("| | RModAB | Brent | Brent / RModAB |")
    w("|---|---:|---:|---:|")
    w(f"| Evaluations, all 101 | {t['rmodab']} | {t['brent']} | {t['brent'] / t['rmodab']:.2f} |")
    for key, lab in (('other', 'problems without a triple root'), ('triple', 'problems with a triple root')):
        s = sm['split'][key]
        w(f"| Evaluations, the {s['count']} {lab} | {s['rmodab']} | {s['brent']} | {s['brent'] / s['rmodab']:.2f} |")
    w(f"| Geometric mean of the per-problem ratio | | | {sm['gmean']:.2f} |")
    mr, mb = sm['med']['rmodab'], sm['med']['brent']
    w(f"| Median order (problems with 3 or more q values) | {mr[0]:.3f} ({mr[1]}) | {mb[0]:.3f} ({mb[1]}) | |")
    w("")
    w(f"Brent takes fewer evaluations than RModAB on {sm['fewer']} problems, the same number on "
      f"{sm['equal']} and more on {sm['more']}. It needs more steps than the default limit on "
      f"{len(sm['over'])} problems ({', '.join(sm['over'])}): all have a triple root, where "
      "Brent's interpolation converges only linearly, while RModAB finds the "
      "multiplicity m and solves for sign(f)·|f|^(1/m), which has a simple root.\n")
    w("## Per problem\n")
    for g in groups:
        w(f"### {g['group']}\n")
        w("| | f(x) | [a, b] | RModAB evals | Brent evals | Brent / RModAB | RModAB order | Brent order |")
        w("|---|---|---|---:|---:|---:|---:|---:|")
        for p in g['problems']:
            d = data[p['name']]
            nr, nb = d['S']['rmodab']['n'], d['S']['brent']['n']
            mark = ' †' if d['over'] else ''
            w(f"| {p['name']} | `{p['f']}` | [{p['a']}, {p['b']}] | {nr} | {nb}{mark} | {nb / nr:.2f} | "
              f"{fmt_order(d['O']['rmodab'])} | {fmt_order(d['O']['brent'])} |")
        w("")
    path.write_text('\n'.join(L), encoding='utf-8', newline='\n')


# ------------------------------------------------------------------ LaTeX

def tex_escape(s):
    rep = {'\\': r'\textbackslash{}', '_': r'\_', '%': r'\%', '#': r'\#', '&': r'\&',
           '{': r'\{', '}': r'\}', '^': r'\^{}', '~': r'\~{}', '$': r'\$'}
    return ''.join(rep.get(c, c) for c in s)


def code(s):
    return r'\texttt{' + tex_escape(s) + '}'


def num(v):
    return f"{v:.3f}".rstrip('0').rstrip('.') if abs(v) < 1e6 else f"{v:.0f}"


def coords(points, floor_lo):
    out = []
    for k, el, kind in points:
        if not math.isfinite(el):
            continue
        out.append(f"({k},{max(el, floor_lo):.3f})[{kind}]")
    return ' '.join(out)


def tex_problem(p, d):
    nr, nb = d['S']['rmodab']['n'], d['S']['brent']['n']
    xmax = max(nr, nb) + 1
    vals = [el for s in SOLVERS for _, el, _ in d['X'][s] if math.isfinite(el)]
    ymax = max(0.0, max(vals)) if vals else 0.0
    floor = d['floor']
    ymin = floor - 0.07 * (ymax - floor)
    lo_clip = ymin
    L = []
    w = L.append
    o = d['O']
    w(r'\noindent\begin{minipage}{\textwidth}')
    w(r'\problemhead{' + p['name'] + '}{' + code(p['f']) + '}{' + tex_escape(f"[{p['a']}, {p['b']}]") + '}')
    w(r'\par\smallskip\noindent{\small RModAB: ' + str(nr) + r' evaluations, order ' + fmt_order(o['rmodab']) +
      r'. \quad Brent: ' + str(nb) + r' evaluations' + (r'\textsuperscript{\dag}' if d['over'] else '') +
      r', order ' + fmt_order(o['brent']) + f'. \\quad Ratio {nb / nr:.2f}.' + '}\\par\\smallskip')
    # convergence
    w(r'\begin{tikzpicture}')
    w(r'\begin{axis}[convplot, xmin=0, xmax=' + str(xmax) + f', ymin={ymin:.2f}, ymax={ymax + 0.04 * (ymax - floor):.2f}]')
    w(f'\\fill[floorband] (axis cs:0,{ymin:.2f}) rectangle (axis cs:{xmax},{floor:.3f});')
    w(f'\\draw[tolline] (axis cs:0,{d["tol"]:.3f}) -- (axis cs:{xmax},{d["tol"]:.3f});')
    for s in SOLVERS:
        pts = thin(d['X'][s])
        w(r'\addplot[' + s + r'line] coordinates {' + coords(pts, lo_clip) + '};')
        w(r'\addlegendentry{' + LABEL[s] + '}')
    for s in SOLVERS:
        pts = thin(d['X'][s])
        w(r'\addplot[' + s + r'marks, forget plot] coordinates {' + coords(pts, lo_clip) + '};')
    w(r'\end{axis}')
    w(r'\end{tikzpicture}\hfill')
    # order
    w(r'\begin{tikzpicture}')
    w(r'\begin{axis}[orderplot, xmin=0, xmax=' + str(xmax) + ']')
    for ref in (1.618034, 1.732051, 1.839287):
        w(f'\\draw[refline] (axis cs:0,{ref}) -- (axis cs:{xmax},{ref});')
    for s in SOLVERS:
        qs = [(i + 1, q) for i, q in enumerate(d['Q'][s]) if q is not None]
        if qs:
            qs = thin(qs)
            w(r'\addplot[' + s + r'q] coordinates {' + ' '.join(f"({k},{min(max(q, 0.55), 2.45):.4f})" for k, q in qs) + '};')
        if o[s]:
            w(f'\\draw[{s}est] (axis cs:{o[s]["first"] - 0.5},{o[s]["q"]:.4f}) -- (axis cs:{o[s]["last"] + 0.5},{o[s]["q"]:.4f});')
    w(r'\end{axis}')
    w(r'\end{tikzpicture}')
    w(r'\end{minipage}')
    w(r'\par\bigskip')
    return '\n'.join(L)


TEX_HEAD = r"""\documentclass[10pt,a4paper]{article}
\usepackage[margin=16mm]{geometry}
\usepackage{fontspec}
\usepackage{xcolor}
\usepackage{pgfplots}
\usepackage{longtable,booktabs}
\usepackage{hyperref}
\pgfplotsset{compat=1.18}
\definecolor{cr}{HTML}{0F7A63}
\definecolor{cb}{HTML}{B06D0B}
\definecolor{cgrid}{HTML}{E8EDF2}
\definecolor{cband}{HTML}{DCE4EE}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{3em}
\hypersetup{colorlinks, linkcolor=cr, urlcolor=cr}
\newcommand{\problemhead}[3]{{\large\bfseries #1}\quad #2 \quad on #3}
\tikzset{
  floorband/.style={fill=cband, draw=none},
  tolline/.style={densely dashed, gray, thin},
  refline/.style={densely dotted, gray, thin},
  rmodabest/.style={cr, line width=1.6pt, opacity=0.55},
  brentest/.style={cb, line width=1.6pt, opacity=0.55},
}
\pgfplotsset{
  base/.style={width=0.40\textwidth, height=4.4cm, scale only axis=true,
    /pgf/number format/1000 sep={},
    tick label style={font=\scriptsize}, label style={font=\footnotesize},
    grid=major, grid style={cgrid}, axis line style={gray}, tick style={gray},
    xlabel={evaluations}, xlabel style={yshift=3pt}, ylabel style={yshift=-4pt},
    scaled x ticks=false, clip=true},
  convplot/.style={base, ylabel={$\log_{10}|x_k - x^*|$},
    legend style={font=\scriptsize, draw=none, fill=white, fill opacity=0.85, text opacity=1,
      at={(0.98,0.98)}, anchor=north east}, legend cell align=left},
  orderplot/.style={base, ylabel={order $q_k$}, ymin=0.5, ymax=2.5,
    ytick={0.6,1,1.4,1.618,1.839,2.2}, yticklabels={0.6,1,1.4,1.618,1.839,2.2}},
  rmodabline/.style={cr, line width=0.7pt, mark=none},
  brentline/.style={cb, line width=0.7pt, mark=none},
  rmodabmarks/.style={only marks, scatter, scatter src=explicit symbolic,
    scatter/classes={I={mark=*, mark size=0.9pt, cr},
                     B={mark=o, mark size=1.1pt, cr},
                     C={mark=x, mark size=1.6pt, cr},
                     E={mark=square*, mark size=1.1pt, cr}}},
  brentmarks/.style={only marks, scatter, scatter src=explicit symbolic,
    scatter/classes={I={mark=*, mark size=0.9pt, cb},
                     B={mark=o, mark size=1.1pt, cb},
                     C={mark=x, mark size=1.6pt, cb},
                     E={mark=square*, mark size=1.1pt, cb}}},
  rmodabq/.style={only marks, mark=*, mark size=0.9pt, cr},
  brentq/.style={only marks, mark=triangle*, mark size=1.1pt, cb},
}
\begin{document}
"""


def latex(data, groups, dps, sm, path):
    any_d = next(iter(data.values()))
    prec, wprec = any_d['prec'], any_d['wprec']
    L = [TEX_HEAD]
    w = L.append
    w(r'\begin{center}{\LARGE\bfseries RModAB vs Brent' + "'" + r's method at ' + str(dps) + r' digits}\\[4pt]')
    w(r'{\large Convergence on the 101 test problems with GNU MPFR}\end{center}\medskip')
    w(r"""The 101 test problems solved to %d digits (%d bits; the solvers work with %d) by RModAB
(\texttt{modab\_\allowbreak mpfr\_\allowbreak find\_\allowbreak root}) and by Brent's zeroin (\texttt{brent\_\allowbreak mpfr\_\allowbreak find\_\allowbreak root}, translated from
\texttt{C\#/Root/Solvers/Brent.cs}). Both stop when the bracket is narrower than
$2^{11-\mathrm{working\ bits}}\max(1,|x|)$. Brent runs with no step limit; \dag\ marks the problems where it
needs more steps than the default limit, $\max(200,\ 2\cdot\mathrm{working\ bits} + \log_2(b-a))$, which RModAB
never reaches. RModAB evaluates $f$ at a lower precision while the bracket is wide, and Brent always at the
working precision. All evaluations count the same here.

\medskip\textbf{Charts.} Left: the error of every evaluated point, $\log_{10}|x_k - x^*|$, against the number of
function evaluations, where $x^*$ is a reference root found by RModAB from the same bracket with 64 more bits.
Filled dots are interpolation steps, open circles bisection steps, crosses RModAB's closing steps and Brent's
minimal steps (a move of the tolerance), squares the endpoints. The shaded band is the precision floor,
$2^{10}$ units in the last place of the working precision: errors below it are rounding, not convergence. The
dashed line is the tolerance. Right: the order $q_k = \log(e_k/e_{k-1}) / \log(e_{k-1}/e_{k-2})$ for two
consecutive interpolation steps above the floor (values outside $[0.5, 2.5]$ are drawn at the edge); the
thick bar is the estimate, the geometric mean of $q_k$ over the last run of such steps, without its first
step when the run has three or more. Dotted lines: 1.618 (secant), $\sqrt3\approx1.732$ and 1.839 (inverse
quadratic interpolation); the order of RModAB's 4-point step is typically 1.870. Series longer than %d points are
thinned evenly for drawing; the numbers use every point.
""" % (dps, prec, wprec, MAXPTS))
    t = sm['tot']
    mr, mb = sm['med']['rmodab'], sm['med']['brent']
    w(r'\medskip\textbf{Summary.}\par\smallskip')
    w(r'\begin{tabular}{lrrr}\toprule & RModAB & Brent & Brent / RModAB\\\midrule')
    w(f"Evaluations, all 101 & {t['rmodab']} & {t['brent']} & {t['brent'] / t['rmodab']:.2f}\\\\")
    for key, lab in (('other', 'without a triple root'), ('triple', 'with a triple root')):
        s = sm['split'][key]
        w(f"Evaluations, the {s['count']} problems {lab} & {s['rmodab']} & {s['brent']} & {s['brent'] / s['rmodab']:.2f}\\\\")
    w(f"Geometric mean of the per-problem ratio & & & {sm['gmean']:.2f}\\\\")
    w(f"Median order ($\\ge 3$ values of $q_k$) & {mr[0]:.3f} ({mr[1]}) & {mb[0]:.3f} ({mb[1]}) & \\\\")
    w(r'\bottomrule\end{tabular}')
    w(r'\par\medskip Brent takes fewer evaluations than RModAB on %d problems, the same number on %d and more '
      r'on %d. It needs more steps than the default limit on %d problems (%s): all have a triple root, '
      r"where Brent's interpolation converges only linearly, while RModAB finds the "
      r"multiplicity $m$ and solves for $\mathrm{sign}(f)\,|f|^{1/m}$, which has a simple root."
      % (sm['fewer'], sm['equal'], sm['more'], len(sm['over']), ', '.join(sm['over'])))
    # table
    w(r'\section*{Per problem}')
    w(r'{\small\setlength{\tabcolsep}{4pt}')
    w(r'\begin{longtable}{@{}l p{7.0cm} rrr rr@{}}')
    head = (r'\toprule & $f(x)$ on $[a, b]$ & RModAB & Brent & ratio & \multicolumn{2}{c}{order}\\'
            r' & & evals & evals & & RModAB & Brent\\\midrule')
    w(head + r'\endfirsthead')
    w(head + r'\endhead')
    w(r'\bottomrule\endfoot')
    for g in groups:
        w(r'\multicolumn{7}{@{}l}{\textit{' + tex_escape(g['group']) + r'}}\\[1pt]')
        for p in g['problems']:
            d = data[p['name']]
            nr, nb = d['S']['rmodab']['n'], d['S']['brent']['n']
            mark = r'\textsuperscript{\dag}' if d['over'] else ''
            w(f"{p['name']} & {code(p['f'])} on {tex_escape('[' + p['a'] + ', ' + p['b'] + ']')} & {nr} & {nb}{mark} & "
              f"{nb / nr:.2f} & {fmt_order(d['O']['rmodab'])} & {fmt_order(d['O']['brent'])}\\\\")
        w(r'\addlinespace')
    w(r'\end{longtable}}')
    # charts
    for g in groups:
        w(r'\clearpage\section*{' + tex_escape(g['group']) + '}')
        for p in g['problems']:
            w(tex_problem(p, data[p['name']]))
    w(r'\end{document}')
    path.write_text('\n'.join(L) + '\n', encoding='utf-8', newline='\n')


def main():
    dps = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    trace = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / 'bin' / f'trace_{dps}.txt'
    data = read_trace(trace)
    groups = problems()
    analyse(data)
    sm = summary(data)
    markdown(data, groups, dps, sm, HERE / f'RModAB-vs-Brent-{dps}.md')
    latex(data, groups, dps, sm, HERE / f'RModAB-vs-Brent-{dps}.tex')
    print('totals', sm['tot'], 'gmean ratio %.3f' % sm['gmean'], 'median orders', sm['med'], 'over', sm['over'])


if __name__ == '__main__':
    main()
