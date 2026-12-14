"""Faithful float port of C# RModAB.cs (q-scaled steps), used as a reference."""
import math

NaN = float('nan')

def same_sign(x, y):
    return (x < 0 and y < 0) or (x > 0 and y > 0)

def safe_secant(x1, y1, x2, y2):
    a, b = abs(y1), abs(y2)
    den = a + b
    if not den > 0:
        return 0.5*x1 + 0.5*x2
    if math.isinf(den):
        if math.isinf(a) or math.isinf(b):
            return 0.5*x1 + 0.5*x2
        a *= 0.5; b *= 0.5; den = a + b
    x = b/den*x1 + a/den*x2
    return x1 if x < x1 else x2 if x > x2 else x

def rational_step(x1, y1, x2, y2, x3, y3):
    try:
        k = 1.0/y2
    except ZeroDivisionError:
        return safe_secant(x1, y1, x2, y2)
    if not math.isfinite(k):
        return safe_secant(x1, y1, x2, y2)
    q1, q3 = y1*k, y3*k
    c = 1.0 - q1
    w, u = x2 - x1, x3 - x1
    D = w*(q3 - q1) - u*q3*c
    try:
        t = w*u*q1*(q3 - 1.0)/D
    except ZeroDivisionError:
        t = NaN
    if not math.isfinite(t):
        return safe_secant(x1, y1, x2, y2)
    a = abs(q1)
    lim = 0.7*(w*a if a < 1.0 else w)
    dev = t*c + w*q1
    if abs(dev) > lim:
        t = (math.copysign(lim, dev) - w*q1)/c
    x = x1 + t
    return x if x < x2 else x2

def rational_step4(x1, y1, x2, y2, xl, yl, xr, yr):
    try:
        k = 1.0/y2
    except ZeroDivisionError:
        return safe_secant(x1, y1, x2, y2)
    q1, ql, qr = y1*k, yl*k, yr*k
    c = 1.0 - q1
    w = x2 - x1
    s = 1.0/w
    u, v = (x1 - xl)*s, (xr - x2)*s
    A = qr*(ql*c*u + (ql - q1))
    qr1, u1, v1 = 1.0 - qr, 1.0 + u, 1.0 + v
    B = ql*(q1*qr1 + qr*c*v)
    C = q1*(ql*qr1*u1 + qr*(1.0 - ql)*v)
    try:
        t = w*C*u*v1/(B*u*u1 + A*v*v1)
    except ZeroDivisionError:
        t = NaN
    if not math.isfinite(t):
        return safe_secant(x1, y1, x2, y2)
    a = abs(q1)
    lim = 0.7*(w*a if a < 1.0 else w)
    dev = t*c + w*q1
    if abs(dev) > lim:
        t = (math.copysign(lim, dev) - w*q1)/c
    x = x1 + t
    return x if x < x2 else x2

def curvature_changes_sign(xl, yl, x1, y1, x2, y2, xr, yr):
    dy, w = y2 - y1, x2 - x1
    pl = dy*(x1 - xl) - (y1 - yl)*w
    pr = (yr - y2)*w - dy*(xr - x2)
    return (pl < 0 and pr > 0) or (pl > 0 and pr < 0)

def ab_factor(y3, ym):
    m = 1.0 - y3/ym
    return m if m > 0 else 0.5

def rmodab(f, x1, x2, tol):
    """Returns (root, evaluations). eps = tol*max(1,|x3|) as in mpmath's findroot."""
    n = 0
    def F(x):
        nonlocal n; n += 1; return f(x)
    if x1 > x2: x1, x2 = x2, x1
    y1, y2 = F(x1), F(x2)
    if y1 == 0: return x1, n
    if y2 == 0: return x2, n
    f1 = f2 = 0.0
    isab = False; side = 0; LEFT, RIGHT = -1, 1
    thr = 0.0; margin = 1.0; rs = 0; last = 0
    xl = yl = xr = yr = NaN
    for _ in range(200):
        dx = x2 - x1
        if isab:
            if curvature_changes_sign(xl, yl, x1, y1, x2, y2, xr, yr):
                x3 = safe_secant(x1, f1, x2, f2)
            elif not math.isnan(xl) and not math.isnan(xr):
                x3 = rational_step4(x1, f1, x2, f2, xl, yl, xr, yr)
            else:
                x3 = rational_step(x1, f1, x2, f2, xl, yl) if last == LEFT else \
                     rational_step(x1, f1, x2, f2, xr, yr)
            eps = tol*max(1.0, abs(x3))
            h = 0.5*eps
            if last == LEFT:
                if x3 - x1 < h and x1 + h < x2: x3 = x1 + h
            elif x2 - x3 < h and x2 - h > x1:
                x3 = x2 - h
        else:
            x3 = 0.5*x1 + 0.5*x2
            eps = tol*max(1.0, abs(x3))
        if dx < eps:
            return x3, n
        y3 = y1 if x3 == x1 else y2 if x3 == x2 else F(x3)
        if not abs(y3) > 0:
            return (x3 if y3 == 0 else NaN), n
        switching = False
        if not isab:
            dy = y2 - y1
            if math.isfinite(dy):
                ym = 0.5*(y1 + y2)
                r = 1 - abs(ym/dy); k = r*r
                if abs(ym - y3) < (k*abs(ym) + k*abs(y3))*margin:
                    isab = switching = True; thr = 2.0*dx; f1, f2 = y1, y2
        if isab:
            a1, a2 = abs(y1), abs(y2)
            if same_sign(y1, y3):
                if side == LEFT: f2 *= ab_factor(y3, f1)
                elif not switching or abs(y3) <= 0.99*a1: side = LEFT
                if x3 != x1: xl, yl = x1, y1
                x1, y1, f1, last = x3, y3, y3, LEFT
            else:
                if side == RIGHT: f1 *= ab_factor(y3, f2)
                elif not switching or abs(y3) <= 0.99*a2: side = RIGHT
                if x3 != x2: xr, yr = x2, y2
                x2, y2, f2, last = x3, y3, y3, RIGHT
            if x2 - x1 > thr:
                ymin = min(a1, a2); a3 = abs(y3)
                if 42*a3 < ymin: pass
                elif rs < 3 and 4*a3 < ymin: rs += 1
                else: isab = False; side = 0; margin *= 0.5; rs = 0
            else:
                rs = 0
            thr *= 0.5
        elif same_sign(y1, y3):
            xl, yl = x1, y1; x1, y1, last = x3, y3, LEFT
        else:
            xr, yr = x2, y2; x2, y2, last = x3, y3, RIGHT
    return NaN, n
