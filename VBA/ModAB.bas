Attribute VB_Name = "ModAB"
Option Explicit

' ============================================================
' find_root - Rational Modified Anderson-Bjorck root finder (UDF)
' Usage: = find_root(x_cell, y_cell, a, b, [target], [xtol], [ytol], [maxiter])
'   x_cell  : cell acting as the variable x
'   y_cell  : cell whose FORMULA computes f(x) using x_cell
'   a, b    : bracket bounds (numbers or cell refs); f(a) - target and
'             f(b) - target must have opposite signs
'   target  : right-hand side y in f(x) = y (default 0)
'   xtol    : stops when the bracket is no wider than xtol*(1 + |x|)
'             (default 1e-14)
'   ytol    : also stops when |f(x) - y| <= ytol*max(|y|, 1) (default 0)
'   maxiter : maximum number of iterations (default 200)
' Returns #N/A if f(a) - y and f(b) - y have the same sign, #NUM! if xtol is
' not reached within maxiter iterations and #VALUE! if the formula cannot be evaluated.
'
' Port of RModAB in C#/Root/Solvers/RModAB.cs (31 Dec 2026).
' The method starts with bisection and switches to interpolation when the
' function is close to linear within the bracket (IsNearLinear). An
' interpolation step is the root of a rational model through four points
' (RationalStep). When a is retained, its ordinate gets an Anderson-Bjorck
' weight. A step too close to an end of the bracket is moved inside
' (ClosingStep). The method returns to bisection when the bracket lags behind,
' unless the residual drops fast. At a flat (multiple) or a steep root,
' f ~ c*(x - r)^m with m > 1 or m < 1, it finds m (FlatRootPower,
' SteepRootPower) and solves for Sgn(f)*|f|^(1/m), which has a simple root
' there.
'
' In all functions, (xb, yb) is the point evaluated last, (xa, ya) is the
' opposite end of the bracket, and (xa0, ya0), (xb0, yb0) are the points
' dropped last beyond a and b, once hasA0 and hasB0 are set. In C#, a point
' that does not exist yet is taken at infinity.
'
' VBA raises an error on overflow and division by zero where C# gives an
' infinity or NaN. Where the C# code falls back on a non-finite value, this
' code traps the error and falls back the same way.
' Reference: Ganchovski & Traykov, 2023; Algorithms 2026, 19, 332.
' ============================================================

Private Const MAX_DOUBLE As Double = 1.79769313486231E+308
Private Const MAX_EXPONENT As Double = 12# ' exponents 1/m above this belong to jumps, or to functions like a logarithm
Private Const MAX_FITS As Long = 12

' Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the
' bisection steps: to both ends of the bracket and its midpoint. This needs no
' other evaluations of f. It finds a steep root too, if the bisection steps get
' to it first.
Private Type FlatRootDetector
    steps As Long                     ' steps in a row that look flat
    unsettled As Long                 ' steps with exponents that did not settle. At the limit, the fits stop.
    y1 As Double                      ' the first step in the row: both ends and the midpoint
    y2 As Double
    y3 As Double
    h1 As Double                      ' exponents fitted to the last two steps
    h2 As Double
End Type

' Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this
' model to the interpolation steps: to both ends of the bracket before the step,
' a and b0, and the point b inside.
Private Type SteepRootDetector
    fits As Long                      ' fits made. At the limit, they stop.
    p As Double                       ' the first step that looks steep. It is fitted only if the next one is.
    q As Double
    c As Double                       ' its ratio of distances and then that of the last such step. 0 if there is none.
    h As Double                       ' the last exponent fitted, 0 if none was tried, or -1 if the fits failed
End Type

Public Function find_root(x_cell As Range, y_cell As Range, _
                           ByVal a As Double, ByVal b As Double, _
                  Optional ByVal target As Double = 0#, _
                  Optional ByVal xtol As Double = 0.00000000000001, _
                  Optional ByVal ytol As Double = 0#, _
                  Optional ByVal maxiter As Long = 200) As Variant
    Dim tmpl As String

    On Error GoTo failed

    tmpl = BuildTemplate(x_cell.Cells(1, 1), y_cell.Cells(1, 1))
    If Len(tmpl) = 0 Then GoTo failed

    find_root = RModAB(tmpl, y_cell.Worksheet, a, b, target, xtol, ytol, maxiter)
    Exit Function
failed:
    find_root = CVErr(xlErrValue)       ' bad formula / eval error
End Function

' The solver
Private Function RModAB(ByVal tmpl As String, ws As Worksheet, _
                        ByVal x1 As Double, ByVal x2 As Double, _
                        ByVal target As Double, ByVal xtol As Double, _
                        ByVal ytol As Double, ByVal maxiter As Long) As Variant
    Dim xa As Double, ya As Double, xb As Double, yb As Double
    Dim xa0 As Double, ya0 As Double, xb0 As Double, yb0 As Double
    Dim hasA0 As Boolean, hasB0 As Boolean
    Dim isAB As Boolean, switching As Boolean, closing As Boolean
    Dim weight As Double, margin As Double, threshold As Double
    Dim slowSteps As Long, fastSteps As Long, i As Long
    Dim x As Double, xs As Double, y3 As Double, ay3 As Double, yMin As Double
    Dim eps As Double, epsy As Double, width As Double
    Dim power As Double, logScale As Double
    Dim flatRoot As FlatRootDetector, steepRoot As SteepRootDetector
    Dim isLagging As Boolean, wrongPower As Boolean, canGoOn As Boolean

    epsy = ytol * MaxD(Abs(target), 1#)
    ' The bracket: b is the point evaluated last and a is the opposite end
    xa = MinD(x1, x2)
    xb = MaxD(x1, x2)
    ya = fEval(tmpl, ws, xa) - target
    If Abs(ya) <= epsy Then RModAB = xa: Exit Function
    yb = fEval(tmpl, ws, xb) - target
    If Abs(yb) <= epsy Then RModAB = xb: Exit Function
    If (ya > 0#) = (yb > 0#) Then RModAB = CVErr(xlErrNA): Exit Function

    ya0 = ya          ' until a point is dropped, its side has the ordinate of the end
    yb0 = yb
    weight = 1#       ' Anderson-Bjorck weight of a. The latest point b is never scaled.
    margin = 1#       ' reduces the deviation allowed by the switching test: halved on each return to bisection
    power = 1#        ' exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
    ' logScale        : large exponents need scaling of the ordinates, against overflow
    ' flatRoot        : finds this exponent from the bisection steps in a row
    ' steepRoot       : the same for m < 1, from the slow interpolation steps
    ' threshold       : bracket width that bisection would have reached, times 4
    ' slowSteps       : steps in a row that lag behind, with the residual dropping 4 times
    ' fastSteps       : the same, dropping 42 times
    For i = 1 To maxiter
        x = 0.5 * xa + 0.5 * xb
        If isAB Then
            If RationalStep(xa, ya, xb, yb, hasA0, xa0, ya0, hasB0, xb0, yb0, weight, xs) Then
                If xs >= MinD(xa, xb) And xs <= MaxD(xa, xb) Then x = xs
            End If                    ' otherwise keep the midpoint
        End If
        eps = xtol + xtol * Abs(x)
        width = Distance(xa, xb)
        If width <= eps Then RModAB = x: Exit Function

        closing = MinD(Distance(x, xa), Distance(x, xb)) <= 0.5 * eps
        If closing Then
            ClosingStep x, xa, ya, xb, hasA0, xa0, ya0, eps, threshold
            If x = xa Or x = xb Then Exit For ' there are no numbers left inside the bracket
        End If

        y3 = fEval(tmpl, ws, x) - target
        ay3 = Abs(y3)
        If ay3 <= epsy Then RModAB = x: Exit Function

        switching = False
        If isAB Then
            If power <> 1# Then
                y3 = SignedPower(y3, power, logScale)
                ay3 = Abs(y3)
            End If
        ElseIf IsNearLinear(ya, yb, y3, margin) Then
            switching = True
        ElseIf CanBePower(ya, yb, y3) Then
            power = FlatRootPower(flatRoot, ya, yb, yb0, y3, margin)
            switching = power <> 1#
        Else
            flatRoot.steps = 0
        End If
        If (yb > 0#) = (y3 > 0#) Then
            If isAB Then weight = weight * ABFactor(y3, yb) ' a is retained once more
            xb0 = xb: yb0 = yb: hasB0 = True
        Else                          ' b becomes a, and a is dropped beyond the new b
            xa0 = xb0: ya0 = yb0: hasA0 = hasB0
            xb0 = xa: yb0 = ya: hasB0 = True
            xa = xb: ya = yb
            weight = 1#
        End If
        xb = x: yb = y3

        If switching Then
            isAB = True
            flatRoot.steps = 0
            threshold = width
        ElseIf isAB Then
            ' The smaller residual of the bracket before this step. Its ends are now a and b0.
            yMin = MinD(Abs(ya), Abs(yb0))
            isLagging = Not (Distance(xa, xb) <= threshold)
            ' At a steep root, the steps are slow, but the bracket does not lag behind.
            ' A lagging step is not checked: a switch there would renew the limits
            ' below and weaken the worst case.
            If power = 1# And Not (closing Or isLagging) Then
                If TimesMore(6#, ay3, yMin) Then
                    power = SteepRootPower(steepRoot, xa, ya, xb, yb, xb0, yb0, margin)
                    switching = power > 1#
                End If
            End If
            If switching Then
                weight = 1#
                slowSteps = 0
                fastSteps = 0
                threshold = 0.5 * Distance(xb0, xa)
            Else
                ' Return to bisection if the bracket lags behind, unless the residual
                ' drops 42 times for up to 7 steps, or 4 times for up to 3 steps. A
                ' closing step that lags behind always returns. Each return makes the
                ' next switch stricter.
                ' The limits apply to the transformed residuals at a flat root. The
                ' true ones drop m times faster in digits, so they would let the
                ' bracket lag for too long.
                ' The power is wrong if the residual does not even halve at a flat
                ' root, or drop 8 times at a steep one. In the second case, the
                ' interpolation goes on without it, unless the bracket lags behind.
                If power < 1# Then
                    wrongPower = TimesMore(2#, ay3, yMin)
                ElseIf power > 1# Then
                    wrongPower = TimesMore(8#, ay3, yMin)
                Else
                    wrongPower = False
                End If
                canGoOn = Not (closing Or wrongPower)
                If Not (isLagging Or wrongPower) Then
                    slowSteps = 0
                    fastSteps = 0
                ElseIf canGoOn And TimesLess(42#, ay3, yMin) And fastSteps < 7 Then
                    fastSteps = fastSteps + 1
                ElseIf canGoOn And TimesLess(4#, ay3, yMin) And slowSteps < 3 Then
                    slowSteps = slowSteps + 1
                Else
                    isAB = power > 1# And wrongPower And Not (closing Or isLagging)
                    weight = 1#
                    margin = margin * 0.5
                    slowSteps = 0
                    fastSteps = 0
                    steepRoot.c = 0#: steepRoot.h = 0#
                    If power <> 1# Then ' restore the ordinates
                        power = 1# / power
                        ya = InversePower(ya, power, logScale): ya0 = InversePower(ya0, power, logScale)
                        yb = InversePower(yb, power, logScale): yb0 = InversePower(yb0, power, logScale)
                        power = 1#
                    End If
                End If
                threshold = threshold * 0.5
            End If
        End If
        If switching And power <> 1# Then ' transform the ordinates
            If power > 1# Then logScale = Log(MaxD(Abs(ya), Abs(yb))) Else logScale = 0#
            ya = SignedPower(ya, power, logScale): ya0 = SignedPower(ya0, power, logScale)
            yb = SignedPower(yb, power, logScale): yb0 = SignedPower(yb0, power, logScale)
        End If
    Next i

    ' Out of iterations, or of numbers inside the bracket. The tolerance is out of
    ' reach, unless the end that is larger in size meets it.
    If Abs(xa) > Abs(xb) Then x = xa Else x = xb
    If Distance(xa, xb) <= xtol + xtol * Abs(x) Then
        RModAB = x
    Else
        RModAB = CVErr(xlErrNum)      ' did not converge
    End If
End Function

' Compares the midpoint value y3 with that of the chord. The more symmetric the
' bracket, the larger the allowed deviation. False if y2 - y1 overflows.
' |ym - y3| < k*|ym| + k*|y3| has both sides halved, so that it cannot overflow.
Private Function IsNearLinear(ByVal y1 As Double, ByVal y2 As Double, _
                              ByVal y3 As Double, ByVal margin As Double) As Boolean
    Dim dy As Double, ym As Double, r As Double, k As Double

    On Error GoTo done
    dy = y2 - y1
    ym = 0.5 * (y1 + y2)
    r = 1# - Abs(ym / dy)
    k = margin * r * r
    IsNearLinear = Abs(0.5 * ym - 0.5 * y3) < k * (0.5 * Abs(ym)) + k * (0.5 * Abs(y3))
done:
End Function

' Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket
' and its midpoint y3. Then, the end on the side of y3 exceeds both y3 and the
' opposite end. y1 and y2 have opposite signs, so their sum cannot overflow.
Private Function CanBePower(ByVal y1 As Double, ByVal y2 As Double, ByVal y3 As Double) As Boolean
    If y3 > 0# Then
        CanBePower = y1 + y2 > 0# And (y1 > y3 Or y2 > y3)
    Else
        CanBePower = y1 + y2 < 0# And (y1 < y3 Or y2 < y3)
    End If
End Function

' Called for each step that looks flat, from the ends a and b to y. The end
' dropped by the previous step is b0. Returns the exponent 1/m that makes the
' function linear at the root, or 1 if it is not certain: the last three exponents
' must settle within 5 % (less after each return to bisection). Those of a function
' like x^3 - c, which looks flat only from far away, drift. Returns 1 on overflow too.
Private Function FlatRootPower(ByRef s As FlatRootDetector, ByVal ya As Double, ByVal yb As Double, _
                               ByVal yb0 As Double, ByVal y As Double, ByVal margin As Double) As Double
    Dim p As Double, q As Double, lnp As Double, lnq As Double, h As Double, limit As Double
    Dim d1 As Double, d2 As Double, m As Double, estimate As Double, refined As Double
    Dim power As Double, isSteep As Boolean

    FlatRootPower = 1#
    s.steps = s.steps + 1
    If s.steps = 1 Then
        s.y1 = ya: s.y2 = yb: s.y3 = y
    End If
    If s.steps < 3 Or s.unsettled >= 12 Then Exit Function

    On Error GoTo done
    If s.steps = 3 Then
        s.h1 = 0#                     ' fitted only if the next two agree
        s.h2 = 0#
    End If
    GetRatios ya, yb, y, p, q
    If Not (p > q And q > 0# And p > 1#) Then Exit Function ' out of range

    If s.steps = 3 Then s.h2 = FitExponent(Log(yb0 / yb), Log(-ya / yb))
    lnp = Log(p)
    lnq = Log(q)
    h = FitExponent(lnp, lnq)
    limit = 0.05 * margin * h
    d2 = Abs(h - s.h2)
    If s.h1 = 0# And d2 <= limit Then
        GetRatios s.y1, s.y2, s.y3, p, q
        s.h1 = FitExponent(Log(p), Log(q))
    End If
    d1 = Abs(s.h2 - s.h1)
    s.h1 = s.h2: s.h2 = h
    ' For a pure power, both differences are just errors of the fit
    If Not (d2 <= limit And d2 <= d1 + 0.003 * h) Then ' not settled
        s.unsettled = s.unsettled + 1
        Exit Function
    End If
    If Not (h > 0# And h <= MAX_EXPONENT) Then Exit Function

    ' After each return to bisection, m must be closer to an odd number. If it is
    ' neither odd, nor a multiple of 1/2, as for x*|x|, it needs a more exact fit.
    isSteep = h > 1#
    If isSteep Then estimate = h Else estimate = 1# / h
    m = SnapExponent(estimate, d2 / h, margin)
    If m = 0# Then
        refined = RefineExponent(lnp, lnq, h)
        If refined > 0# And refined <= MAX_EXPONENT Then FlatRootPower = refined
        Exit Function
    End If
    If isSteep Then power = m Else power = 1# / m
    FlatRootPower = power
    ' Three exponents that agree within 0.3 % are not rounded by more than 1 %, as
    ' for sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with
    ' different constants on its two sides.
    If MaxD(d1, d2) < 0.003 * h And Abs(m - estimate) > 0.01 * m Then
        refined = RefineExponent(lnp, lnq, h)
        If refined > 0# And refined <= MAX_EXPONENT Then
            If Abs(refined - power) > 0.01 * power Then FlatRootPower = refined
        End If
    End If
done:
End Function

' An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it.
' Otherwise 0. A smooth function that changes its sign has an odd m, and its
' inverse an odd 1/m.
Private Function SnapExponent(ByVal m As Double, ByVal fitError As Double, ByVal margin As Double) As Double
    Dim odd As Double, halves As Double

    odd = 2# * Round(0.5 * (m - 1#)) + 1#
    halves = Round(2# * m)
    If Abs(m - odd) <= 0.1 * margin * odd Then
        SnapExponent = odd
    ElseIf Abs(2# * m - halves) <= (fitError + 0.002) * halves Then
        SnapExponent = 0.5 * halves
    End If
End Function

' The ordinates at the ends of a bracket relative to that of its midpoint: p for the
' end on the same side of the root as the midpoint and q for the opposite one
Private Sub GetRatios(ByVal ya As Double, ByVal yb As Double, ByVal y As Double, _
                      ByRef p As Double, ByRef q As Double)
    If (ya < 0#) = (y < 0#) Then
        p = ya / y: q = -yb / y
    Else
        p = yb / y: q = -ya / y
    End If
End Sub

' Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in
' the bracket. It takes the logarithms of p and q.
' The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r
' replaces the iterations. Its error is below 0.12 % for r <= 0.98. For larger r,
' the root is within 3.5 % of the half width from the midpoint. The error grows
' there, but the result remains positive and finite.
Private Function FitExponent(ByVal lnp As Double, ByVal lnq As Double) As Double
    Dim r As Double

    r = lnq / lnp
    ' In this order, so that the expressions are not too complex for VBA (error 16)
    FitExponent = ((((0.03509 * r - 0.09719) * r + 0.553924) * r - 1.562382) * r + 1.09811) / _
        (((((0.050565 * r - 0.141262) * r + 0.849116) * r - 1.752531) * r + 1#) * lnp)
End Function

' Makes the exponent from FitExponent more exact, with one step of Halley's method for
' ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
Private Function RefineExponent(ByVal lnp As Double, ByVal lnq As Double, ByVal h As Double) As Double
    Dim qh As Double, t As Double, g As Double, d As Double

    qh = Exp(lnq * h)
    t = 2# + qh
    g = Log(t) - lnp * h
    d = lnp * t - lnq * qh            ' the first derivative times -t
    RefineExponent = h + g * t * d / (d * d - MinD(g * lnq * lnq * qh, 0.9 * d * d))
End Function

' Sgn(y)*|y/scale|^p for y <> 0, with logScale = Ln(scale)
Private Function SignedPower(ByVal y As Double, ByVal p As Double, ByVal logScale As Double) As Double
    SignedPower = Sgn(y) * PositiveExp(p * (Log(Abs(y)) - logScale))
End Function

' The opposite of SignedPower, with p = 1/power
Private Function InversePower(ByVal y As Double, ByVal p As Double, ByVal logScale As Double) As Double
    InversePower = Sgn(y) * PositiveExp(p * Log(Abs(y)) + logScale)
End Function

' Exp(t) within the range of the positive numbers: the largest one if it
' overflows, and never 0, so that an ordinate keeps its sign
Private Function PositiveExp(ByVal t As Double) As Double
    If t < 709.782712893 Then
        PositiveExp = Exp(t)
        If PositiveExp = 0# Then PositiveExp = 2# ^ -1074
    Else
        PositiveExp = MAX_DOUBLE
    End If
End Function

' Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes
' through both ends of the bracket and the point b between them. p and q are the
' ordinates at the ends on the side of b and on the opposite one, relative to that
' of b, and c is the width of the bracket relative to the distance from b to the
' opposite end. 0 if no such h up to MAX_EXPONENT is found, or on overflow.
' The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its
' residual F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at
' most 1 and known at h = 1. The first crossing, on the rising branch, is found by
' Halley's method.
' The result is an estimate, and the detector uses it only if two steps agree. If
' q > p, there are two such h or none. A near miss at the maximum of F may also
' give a result.
Private Function FitSteepExponent(ByVal p As Double, ByVal q As Double, ByVal c As Double) As Double
    Dim a As Double, b As Double, s As Double, v As Double, t As Double
    Dim h As Double, u As Double, w As Double, d As Double, g As Double, k As Double
    Dim n As Double, nMin As Double, dh As Double, h4 As Double, i As Long

    On Error GoTo done
    If Not (p > 1# And q > 0# And c > 1#) Then Exit Function
    ' The left side L(h) cannot reach c. These bounds need no logarithms and reject
    ' most steps at kinks and jumps.
    If q >= p Then
        If c >= 1# + p / q Then Exit Function ' L(h) < 1 + (p/q)^h <= 1 + p/q
    ElseIf p < 2# Then
        t = p * p: t = t * t
        If t * t * t < c Then Exit Function ' L(h) <= p^h <= p^MAX_EXPONENT
    End If
    If q > 1# Then                    ' t = exp(-b*h)
        a = Log(p / q): b = Log(q): s = c - 1#: v = c: t = 1# / q
    Else
        a = Log(p): b = -Log(q): s = c: v = c - 1#: t = q
    End If
    h = 1#
    For i = 1 To 8
        u = v * t
        w = s + u
        d = a + b * (u / w)           ' F'
        If d <= 0# Then Exit Function ' beyond the maximum

        g = Log(w) - a * h            ' -F
        If i = 1 And g <= 0# Then Exit Function ' m > 1

        k = b * b * (u / w) * (s / w) ' -F''
        ' The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
        n = d * d - 0.5 * g * k
        nMin = 0.5 * d * d
        If n < nMin Then n = nMin
        dh = g * d / n
        h4 = 4# * h
        h = h + dh
        If h4 < h Then h = h4
        If Not (h >= 1# And h <= MAX_EXPONENT) Then Exit Function

        If Abs(dh) < 0.02 * h Then FitSteepExponent = h: Exit Function ' the stop is heuristic

        t = Exp(-b * h)
    Next i
done:
End Function

' Called after an interpolation step that is slow, although the bracket does not
' lag behind. Returns the exponent 1/m > 1 that makes the function linear at the
' root, or 1 if it is not certain: the exponents of two such steps must agree
' within 5 % (less after each return to bisection). Starts over on overflow.
Private Function SteepRootPower(ByRef s As SteepRootDetector, ByVal xa As Double, ByVal ya As Double, _
                                ByVal xb As Double, ByVal yb As Double, ByVal xb0 As Double, _
                                ByVal yb0 As Double, ByVal margin As Double) As Double
    Dim c As Double, p As Double, q As Double, h As Double, fitError As Double

    SteepRootPower = 1#
    If s.fits >= MAX_FITS Then Exit Function

    On Error GoTo startOver
    c = (xb0 - xa) / (xb - xa)
    ' f does not grow less than linearly from b to b0
    If Not ((yb0 - ya) / (yb - ya) < 0.97 * c) Then GoTo startOver

    p = yb0 / yb
    q = -ya / yb
    If s.c <> 0# Then                 ' not the first such step. Fast and closing steps between them are skipped.
        s.fits = s.fits + 1
        h = FitSteepExponent(p, q, c)
        If h <> 0# Then
            If s.h = 0# Then s.h = FitSteepExponent(s.p, s.q, s.c)
            fitError = Abs(h - s.h)
            s.h = h
            If fitError <= 0.05 * margin * h Then
                SteepRootPower = SnapExponent(h, fitError / h, margin)
                ' An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                If SteepRootPower = 0# Then
                    SteepRootPower = h
                ElseIf fitError < 0.001 * h And Abs(SteepRootPower - h) > 0.002 * h Then
                    SteepRootPower = h
                End If
            End If
        ElseIf s.h = 0# Then
            s.h = -1#                 ' the next step has no exponent to agree with, so the first one is never fitted
        End If
    Else
        s.p = p: s.q = q
    End If
    s.c = c
    Exit Function
startOver:
    s.c = 0#: s.h = 0#
End Function

' x is the root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the
' weight of a) and the dropped points a0, b0. A missing one turns it into the
' 3-point model with p = 0. Distances are relative to the bracket width and
' ordinates to fa - fb, so the scale does not matter. x can be outside the
' bracket. Returns False if it overflows.
Private Function RationalStep(ByVal xa As Double, ByVal ya As Double, _
                              ByVal xb As Double, ByVal yb As Double, _
                              ByVal hasA0 As Boolean, ByVal xa0 As Double, ByVal ya0 As Double, _
                              ByVal hasB0 As Boolean, ByVal xb0 As Double, ByVal yb0 As Double, _
                              ByVal weight As Double, ByRef x As Double) As Boolean
    Dim fa As Double, fb As Double, w As Double, stp As Double, t As Double, has As Boolean

    On Error GoTo done
    fa = ya * weight
    fb = yb
    If Abs(fa) < Abs(fb) Then         ' measure from the end with the smaller ordinate
        t = xa: xa = xb: xb = t
        t = ya: ya = yb: yb = t
        t = xa0: xa0 = xb0: xb0 = t
        t = ya0: ya0 = yb0: yb0 = t
        t = fa: fa = fb: fb = t
        has = hasA0: hasA0 = hasB0: hasB0 = has
    End If
    w = xa - xb
    If Abs(fa) > 1E+300 Then          ' fa - fb can overflow: scale the ordinates by 2^-10
        t = 0.5 ^ 10                  ' instead of the halving in C#. It is exact, but for tiny fb.
        fa = fa * t: ya = ya * t: ya0 = ya0 * t
        fb = fb * t: yb = yb * t: yb0 = yb0 * t
    End If
    stp = SecantStep(w, fa, fb)
    x = xb - stp * StepRatio(xa, ya, xb, yb, hasA0, xa0, ya0, hasB0, xb0, yb0, fa, fb, w)
    RationalStep = True
done:
End Function

' The secant step w*fb/(fa - fb). It cannot overflow, as |fb| <= |fa - fb|/2.
Private Function SecantStep(ByVal w As Double, ByVal fa As Double, ByVal fb As Double) As Double
    Dim k As Double, gb As Double

    On Error GoTo plain
    k = 1# / (fa - fb)
    gb = fb * k
    SecantStep = w * gb
    If Abs(gb) < 2# ^ -1022 Then      ' fb*k has underflowed: multiply by the width first,
        SecantStep = (w * k) * fb     ' unless that overflows
    End If
    Exit Function
plain:
    If k = 0# Then SecantStep = w * (fb / (fa - fb)) ' 1/(fa - fb) overflows
End Function

' The step of the rational model in units of the secant step, from 0.3 to 1.7.
' It is 1 if the curvature changes sign within the bracket, or on overflow.
Private Function StepRatio(ByVal xa As Double, ByVal ya As Double, _
                           ByVal xb As Double, ByVal yb As Double, _
                           ByVal hasA0 As Boolean, ByVal xa0 As Double, ByVal ya0 As Double, _
                           ByVal hasB0 As Boolean, ByVal xb0 As Double, ByVal yb0 As Double, _
                           ByVal fa As Double, ByVal fb As Double, ByVal w As Double) As Double
    Dim u As Double, v As Double, dy As Double, da As Double, db As Double, k As Double
    Dim ga As Double, gb As Double, ga0 As Double, gb0 As Double, dga As Double
    Dim ca As Double, cb As Double, s As Double

    StepRatio = 1#
    On Error GoTo done
    If hasB0 Then u = w / (xb - xb0)  ' 0 for a point that does not exist
    If hasA0 Then v = w / (xa0 - xa)
    dy = ya - yb
    db = dy - (yb - yb0) * u
    da = (ya0 - ya) * v - dy
    If Not (u = 0# Or v = 0# Or (da < 0# And db < 0#) Or (da > 0# And db > 0#)) Then Exit Function

    k = 1# / (fa - fb)
    ga = fa * k
    gb = fb * k
    ga0 = ya0 * k
    gb0 = yb0 * k
    ca = ga0 * u * (1# + v)
    cb = gb0 * v * (1# + u)
    dga = ga - ga0
    s = -(cb * dga * (1# + v) + ca * (ga - gb0)) / _
         (cb * (gb * dga * v + ga0) + ca * (ga * (gb0 - gb) * u + gb0))
    StepRatio = MinD(MaxD(s, 0.3), 1.7)
done:
End Function

' Closing step: x falls within eps/2 of an end of the bracket. Step inside from
' that end, to get to the other side of the root. At b, the step is eps/2.
' x becomes an end of the bracket if there are no numbers inside.
Private Sub ClosingStep(ByRef x As Double, ByVal xa As Double, ByVal ya As Double, _
                        ByVal xb As Double, ByVal hasA0 As Boolean, ByVal xa0 As Double, _
                        ByVal ya0 As Double, ByVal eps As Double, ByRef threshold As Double)
    Dim h As Double, u As Double

    h = 0.5 * eps
    If Distance(x, xa) <= h Then
        ' At the retained end a, it is the step of the secant through a and the
        ' point dropped beyond it, if that is longer and ends at least eps/2 before
        ' b. Otherwise only a step that falls on a itself is moved.
        If hasA0 Then u = OuterStep(xa, Abs(ya), xa0, Abs(ya0))
        If u > h And u < Distance(xa, xb) - h Then
            h = u
        ElseIf x <> xa Then
            Exit Sub
        End If
        If xa < xb Then x = xa + h Else x = xa - h
        threshold = MinD(threshold, eps) ' if a is just flat: bisect
    ElseIf xa < xb Then
        x = xb - h
    Else
        x = xb + h
    End If
    ' If eps/2 is lost to rounding: take the next number inside
    If x = xa Then
        x = NextAfter(xa, xb)
    ElseIf x = xb Then
        x = NextAfter(xb, xa)
    End If
End Sub

' Step from a of the secant through a and a0, with the absolute values of the
' ordinates; 0 if it leads away from the bracket or overflows
Private Function OuterStep(ByVal xa As Double, ByVal ya As Double, _
                           ByVal xa0 As Double, ByVal ya0 As Double) As Double
    On Error GoTo done
    If ya0 > ya Then OuterStep = Abs(xa - xa0) * (ya / (ya0 - ya))
done:
End Function

' The next number after x in the direction of y (S. Rump et al., BIT 49, 2009).
' For |x| below 1E-306, it can be the second one.
Private Function NextAfter(ByVal x As Double, ByVal y As Double) As Double
    Dim e As Double

    e = (0.5 ^ 53 * (1# + 0.5 ^ 52)) * Abs(x) + 2# ^ -1074
    If y > x Then NextAfter = x + e Else NextAfter = x - e
End Function

' Anderson-Bjorck factor for the ordinate of the end that is retained. If
' y3/yb overflows, it is 0.5, as with the -Infinity that C# gets.
Private Function ABFactor(ByVal y3 As Double, ByVal yb As Double) As Double
    Dim m As Double

    ABFactor = 0.5
    On Error GoTo done
    m = 1# - y3 / yb
    If m > 0# Then ABFactor = m
done:
End Function

' |a - b|, or the largest number if it overflows
Private Function Distance(ByVal a As Double, ByVal b As Double) As Double
    Distance = MAX_DOUBLE
    On Error GoTo done
    Distance = Abs(a - b)
done:
End Function

' m*a < b for a, b >= 0 as in IEEE arithmetic, where an overflowing m*a is
' +Infinity. For large a, both sides are scaled by 2^-6 first, which is exact.
Private Function TimesLess(ByVal m As Double, ByVal a As Double, ByVal b As Double) As Boolean
    If a < 1E+300 Then
        TimesLess = m * a < b
    Else
        TimesLess = (m * 0.015625) * a < b * 0.015625
    End If
End Function

' m*a > b, in the same way
Private Function TimesMore(ByVal m As Double, ByVal a As Double, ByVal b As Double) As Boolean
    If a < 1E+300 Then
        TimesMore = m * a > b
    Else
        TimesMore = (m * 0.015625) * a > b * 0.015625
    End If
End Function

' ---- replace every reference to x_cell in y_cell's formula
'      with the placeholder "{X}" -----------------------------
Private Function BuildTemplate(x_cell As Range, y_cell As Range) As String
    Dim s As String
    s = y_cell.Formula
    If Len(s) = 0 Then Exit Function
    If Left$(s, 1) <> "=" Then Exit Function
    s = Mid$(s, 2)

    ' split x_cell address into column letters + row number
    Dim addr As String, i As Long, ch As String
    Dim col As String, rw As String
    addr = x_cell.Address(False, False)            ' e.g. "AB12"
    For i = 1 To Len(addr)
        ch = Mid$(addr, i, 1)
        If ch >= "0" And ch <= "9" Then
            col = Left$(addr, i - 1)
            rw = Mid$(addr, i)
            Exit For
        End If
    Next i

    Static re As Object
    If re Is Nothing Then
        Set re = CreateObject("VBScript.RegExp")
        re.Global = True
        re.IgnoreCase = True
    End If
    ' (^|non-id char) + optional $ anchors + (lookahead: not id char)
    re.Pattern = "(^|[^A-Za-z0-9_])(\$?" & col & "\$?" & rw & ")(?![0-9A-Za-z_])"

    BuildTemplate = re.Replace(s, "$1{X}")
End Function

' f(x) from y_cell's formula. Str gives at most 15 significant digits, so x is
' written as hi + lo with hi = Val(Str(x)) and lo = x - hi (exact), and the
' formula sees x itself rather than x rounded to 15 digits. Evaluate takes up to
' 255 characters. A longer formula needs LET (Excel 2021 or later). Without it,
' find_root returns #VALUE!.
Private Function fEval(ByVal tmpl As String, ws As Worksheet, _
                       ByVal x As Double) As Double
    Dim s As String, hi As Double, expr As String, y As Variant
    s = Trim$(Str(x))
    hi = Val(s)
    If hi <> x Then s = s & "+" & Trim$(Str(x - hi))
    expr = Replace$(tmpl, "{X}", "(" & s & ")")
    If Len(expr) <= 255 Then
        y = ws.Evaluate(expr)         ' eval in y_cell's sheet
    Else
        y = ws.Evaluate("LET(x_," & s & "," & Replace$(tmpl, "{X}", "x_") & ")")
        If IsError(y) Then Err.Raise 13
    End If
    fEval = CDbl(y)
End Function

Private Function MaxD(ByVal a As Double, ByVal b As Double) As Double
    If a > b Then MaxD = a Else MaxD = b
End Function

Private Function MinD(ByVal a As Double, ByVal b As Double) As Double
    If a < b Then MinD = a Else MinD = b
End Function
