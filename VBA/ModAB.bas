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
' Returns #N/A if f(a) - y and f(b) - y have the same sign, #NUM! if maxiter
' is reached and #VALUE! if the formula cannot be evaluated.
'
' Port of RModAB in C#/Root/Solvers/RModAB.cs (commit 0a12751, 13 Dec 2026).
' Bisection steps run until the curvature test switches to the Anderson-Bjorck
' (AB) phase. There the AB secant is corrected by a rational model through the
' AB-scaled bracket and the endpoints last dropped on each side (4 points), or
' through the endpoint dropped last while one side has none yet (3 points).
' The step stays within 0.7 of the distance from the AB secant point to the
' nearer endpoint; the plain AB secant is used where the curvature changes
' sign within the bracket. A closing step keeps the next point eps/2 away from
' the endpoint just evaluated, so that one-sided convergence still closes the
' bracket. The AB phase returns to bisection when the bracket does not shrink
' on schedule, unless the residual drops more than 42 times, or more than
' 4 times for at most 3 consecutive steps.
'
' VBA raises an error on overflow and division by zero where C# gives an
' infinity or NaN. Where the C# code falls back on a non-finite value, this
' code traps the error and falls back the same way (see RationalStep).
' Reference: Ganchovski & Traykov, 2023; Algorithms 2026, 19, 332.
' ============================================================

Private Const SIDE_LEFT As Long = -1
Private Const SIDE_RIGHT As Long = 1
Private Const FALLBACK_FACTOR As Double = 2#  ' width threshold at the switch to AB, then halved per step
Private Const PLATEAU_RATIO As Double = 0.99
Private Const MAX_RESIDUAL_STEPS As Long = 3  ' AB steps kept by a 4x smaller residual alone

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

' The solver. y1 and y2 hold the true residuals at the bracket ends x1 < x2;
' f1 and f2 are the AB-scaled ordinates, used only in the AB phase. (xl, yl)
' and (xr, yr) are the endpoints dropped last on each side, once hasL and hasR
' are set.
Private Function RModAB(ByVal tmpl As String, ws As Worksheet, _
                        ByVal x1 As Double, ByVal x2 As Double, _
                        ByVal target As Double, ByVal xtol As Double, _
                        ByVal ytol As Double, ByVal maxiter As Long) As Variant
    Dim y1 As Double, y2 As Double, x3 As Double, y3 As Double, t As Double
    Dim f1 As Double, f2 As Double, yb1 As Double, yb2 As Double
    Dim xl As Double, yl As Double, xr As Double, yr As Double
    Dim hasL As Boolean, hasR As Boolean, isAB As Boolean, switching As Boolean
    Dim sideMoved As Long, lastMoved As Long, residualSteps As Long, i As Long
    Dim fallbackThreshold As Double, margin As Double
    Dim dx As Double, eps As Double, h As Double, epsy As Double
    Dim dy As Double, ym As Double, r As Double, k As Double
    Dim yMin As Double, a3 As Double

    If x2 < x1 Then t = x1: x1 = x2: x2 = t

    epsy = ytol * MaxD(Abs(target), 1#)
    y1 = fEval(tmpl, ws, x1) - target
    y2 = fEval(tmpl, ws, x2) - target
    If Abs(y1) <= epsy Then RModAB = x1: Exit Function
    If Abs(y2) <= epsy Then RModAB = x2: Exit Function
    If (y1 > 0#) = (y2 > 0#) Then RModAB = CVErr(xlErrNA): Exit Function

    margin = 1#       ' halved on each return to bisection
    For i = 1 To maxiter
        dx = x2 - x1
        If isAB Then
            ' Rational correction through both dropped endpoints (4 points), or
            ' through the one on the side of the last update while the other side
            ' has none yet (3 points), or the AB secant when the curvature changes
            ' sign within the bracket.
            If hasL And hasR Then
                If CurvatureChangesSign(xl, yl, x1, y1, x2, y2, xr, yr) Then
                    x3 = SafeSecant(x1, f1, x2, f2)
                Else
                    x3 = RationalStep4(x1, f1, x2, f2, xl, yl, xr, yr)
                End If
            ElseIf lastMoved = SIDE_LEFT And hasL Then
                x3 = RationalStep(x1, f1, x2, f2, xl, yl)
            ElseIf lastMoved <> SIDE_LEFT And hasR Then
                x3 = RationalStep(x1, f1, x2, f2, xr, yr)
            Else
                x3 = SafeSecant(x1, f1, x2, f2)
            End If

            eps = xtol + xtol * Abs(x3)
            ' Closing step: a point within eps/2 of the endpoint just evaluated
            ' is moved eps/2 towards the far side, so that it crosses the root.
            h = 0.5 * eps
            If lastMoved = SIDE_LEFT Then
                If x3 - x1 < h And x1 + h < x2 Then x3 = x1 + h
            ElseIf x2 - x3 < h And x2 - h > x1 Then
                x3 = x2 - h
            End If
        Else
            x3 = 0.5 * x1 + 0.5 * x2
            eps = xtol + xtol * Abs(x3)
        End If
        If dx <= eps Then RModAB = x3: Exit Function

        ' A step clamped onto an endpoint reuses the residual stored there.
        If x3 = x1 Then
            y3 = y1
        ElseIf x3 = x2 Then
            y3 = y2
        Else
            y3 = fEval(tmpl, ws, x3) - target
        End If
        If Abs(y3) <= epsy Then RModAB = x3: Exit Function

        switching = False             ' this bisection switches to AB
        If Not isAB Then
            If TrySubtract(y2, y1, dy) Then
                ym = 0.5 * (y1 + y2)
                r = 1# - Abs(ym / dy)   ' symmetry factor
                k = r * r               ' deviation factor
                ' |ym - y3| < (k*|ym| + k*|y3|)*margin with both sides halved, so
                ' that it cannot overflow. Halving is exact: the result is the same.
                If Abs(0.5 * ym - 0.5 * y3) < (k * (0.5 * Abs(ym)) + k * (0.5 * Abs(y3))) * margin Then
                    isAB = True
                    switching = True
                    fallbackThreshold = FALLBACK_FACTOR * dx
                    f1 = y1
                    f2 = y2
                End If
            End If
        End If

        If isAB Then                  ' Anderson-Bjorck step
            yb1 = y1: yb2 = y2        ' true residuals before the update
            If (y1 > 0#) = (y3 > 0#) Then
                If sideMoved = SIDE_LEFT Then
                    f2 = f2 * ABFactor(y3, f1)
                ElseIf Not switching Or Abs(y3) <= PLATEAU_RATIO * Abs(y1) Then
                    sideMoved = SIDE_LEFT ' a switching bisection on a plateau starts AB afresh
                End If
                If x3 <> x1 Then
                    xl = x1: yl = y1: hasL = True
                End If
                x1 = x3: y1 = y3: f1 = y3: lastMoved = SIDE_LEFT
            Else
                If sideMoved = SIDE_RIGHT Then
                    f1 = f1 * ABFactor(y3, f2)
                ElseIf Not switching Or Abs(y3) <= PLATEAU_RATIO * Abs(y2) Then
                    sideMoved = SIDE_RIGHT
                End If
                If x3 <> x2 Then
                    xr = x2: yr = y2: hasR = True
                End If
                x2 = x3: y2 = y3: f2 = y3: lastMoved = SIDE_RIGHT
            End If

            ' Back to bisection if AB fails to shrink the bracket on schedule,
            ' unless it cuts the best true residual of the bracket more than 42
            ' times, or more than 4 times for at most MAX_RESIDUAL_STEPS steps.
            dx = x2 - x1
            If dx > fallbackThreshold Then
                yMin = MinD(Abs(yb1), Abs(yb2))
                a3 = Abs(y3)
                If TimesLess(42#, a3, yMin) Then
                    ' fast residual progress: no cap
                ElseIf residualSteps < MAX_RESIDUAL_STEPS And TimesLess(4#, a3, yMin) Then
                    residualSteps = residualSteps + 1
                Else
                    isAB = False
                    sideMoved = 0
                    margin = margin * 0.5
                    residualSteps = 0
                End If
            Else
                residualSteps = 0
            End If
            fallbackThreshold = fallbackThreshold * 0.5
        ElseIf (y1 > 0#) = (y3 > 0#) Then ' bisection step
            xl = x1: yl = y1: hasL = True
            x1 = x3: y1 = y3: lastMoved = SIDE_LEFT
        Else
            xr = x2: yr = y2: hasR = True
            x2 = x3: y2 = y3: lastMoved = SIDE_RIGHT
        End If
    Next i

    RModAB = CVErr(xlErrNum)          ' did not converge
End Function

' Root of the model f(x) = (x - r)/(p*x + q) through the bracket (x1, y1),
' (x2, y2) and a third point (x3, y3) outside it; y1 and y2 are AB-scaled, y3
' is a true residual. With w = x2 - x1, u = x3 - x1, q1 = y1/y2, q3 = y3/y2
' and c = 1 - q1:  r = x1 + t,  t = w*u*q1*(q3 - 1)/(w*(q3 - q1) - u*q3*c).
' The step is kept within 0.7*d of the AB secant point xs = x1 - w*q1/c, where
' d = w*min(|q1|, 1)/c is its distance to the nearer endpoint; multiplied by
' c, the test reads |t*c + w*q1| <= 0.7*w*min(|q1|, 1). The derivation is in
' the comments of the C# code. An overflow or a division by zero (in C#, a
' non-finite 1/y2 or t) falls back to the AB secant.
Private Function RationalStep(ByVal x1 As Double, ByVal y1 As Double, _
                              ByVal x2 As Double, ByVal y2 As Double, _
                              ByVal x3 As Double, ByVal y3 As Double) As Double
    Dim k As Double, q1 As Double, q3 As Double, c As Double
    Dim w As Double, u As Double, num As Double, den As Double, t As Double
    Dim aq As Double, lim As Double, dev As Double, x As Double

    On Error GoTo secant
    k = 1# / y2
    q1 = y1 * k
    q3 = y3 * k
    c = 1# - q1
    w = x2 - x1
    u = x3 - x1
    den = w * (q3 - q1) - u * q3 * c
    num = w * u * q1 * (q3 - 1#)
    t = num / den

    aq = Abs(q1)
    If aq < 1# Then lim = 0.7 * (w * aq) Else lim = 0.7 * w  ' c*0.7*d
    dev = t * c + w * q1                                      ' c*(x - xs)
    If Abs(dev) > lim Then                                    ' clamp to xs +- 0.7*d
        If dev < 0# Then t = (-lim - w * q1) / c Else t = (lim - w * q1) / c
    End If
    x = x1 + t
    ' Rounding can put x on x2 when the bracket is a few ulps wide.
    If x < x2 Then RationalStep = x Else RationalStep = x2
    Exit Function
secant:
    RationalStep = SafeSecant(x1, y1, x2, y2)
End Function

' Root of the model f(x) = (x - r)/(p*x^2 + q*x + s) through the bracket
' (x1, y1), (x2, y2) and the endpoints dropped on each side, (xl, yl) left of
' it and (xr, yr) right of it, with the residuals relative to y2 as in
' RationalStep (q1, ql, qr, c = 1 - q1) and the distances u = (x1 - xl)/w,
' v = (xr - x2)/w in units of w = x2 - x1:
'   A = qr*(ql*c*u + ql - q1),   B = ql*(q1*(1 - qr) + qr*c*v),
'   C = q1*(ql*(1 - qr)*(1 + u) + qr*(1 - ql)*v),
'   t = w*C*u*(1 + v)/(B*u*(1 + u) + A*v*(1 + v)),   r = x1 + t,
' clamped as in RationalStep. An overflow or a division by zero falls back to
' the AB secant.
Private Function RationalStep4(ByVal x1 As Double, ByVal y1 As Double, _
                               ByVal x2 As Double, ByVal y2 As Double, _
                               ByVal xl As Double, ByVal yl As Double, _
                               ByVal xr As Double, ByVal yr As Double) As Double
    Dim k As Double, q1 As Double, ql As Double, qr As Double, c As Double
    Dim w As Double, s As Double, u As Double, v As Double
    Dim al As Double, bl As Double, cn As Double, qr1 As Double, u1 As Double, v1 As Double
    Dim num As Double, den As Double, t As Double
    Dim aq As Double, lim As Double, dev As Double, x As Double

    On Error GoTo secant
    k = 1# / y2
    q1 = y1 * k
    ql = yl * k
    qr = yr * k
    c = 1# - q1
    w = x2 - x1
    s = 1# / w
    u = (x1 - xl) * s
    v = (xr - x2) * s
    al = qr * (ql * c * u + (ql - q1))
    qr1 = 1# - qr
    u1 = 1# + u
    v1 = 1# + v
    bl = ql * (q1 * qr1 + qr * c * v)
    cn = q1 * (ql * qr1 * u1 + qr * (1# - ql) * v)
    num = w * cn * u * v1
    den = bl * u * u1 + al * v * v1
    t = num / den

    aq = Abs(q1)
    If aq < 1# Then lim = 0.7 * (w * aq) Else lim = 0.7 * w  ' c*0.7*d
    dev = t * c + w * q1                                      ' c*(x - xs)
    If Abs(dev) > lim Then
        If dev < 0# Then t = (-lim - w * q1) / c Else t = (lim - w * q1) / c
    End If
    x = x1 + t
    If x < x2 Then RationalStep4 = x Else RationalStep4 = x2
    Exit Function
secant:
    RationalStep4 = SafeSecant(x1, y1, x2, y2)
End Function

' True if the second divided differences on the left (xl, x1, x2) and on the
' right (x1, x2, xr) have opposite signs: an inflection within the bracket,
' where the secant does better than a model with one-signed curvature. Only
' the signs of positively scaled differences are compared. On overflow it is
' False, so the rational step is tried, which falls back to the secant if it
' overflows too.
Private Function CurvatureChangesSign(ByVal xl As Double, ByVal yl As Double, _
                                      ByVal x1 As Double, ByVal y1 As Double, _
                                      ByVal x2 As Double, ByVal y2 As Double, _
                                      ByVal xr As Double, ByVal yr As Double) As Boolean
    Dim dy As Double, w As Double, pl As Double, pr As Double

    On Error GoTo done
    dy = y2 - y1
    w = x2 - x1
    pl = dy * (x1 - xl) - (y1 - yl) * w
    pr = (yr - y2) * w - dy * (xr - x2)
    CurvatureChangesSign = (pl < 0# And pr > 0#) Or (pl > 0# And pr < 0#)
done:
End Function

' Anderson-Bjorck factor for the ordinate of the endpoint that was kept.
' If y3/yMoved overflows, C# gets m = -Infinity and uses 0.5, as here.
Private Function ABFactor(ByVal y3 As Double, ByVal yMoved As Double) As Double
    Dim m As Double

    ABFactor = 0.5
    On Error GoTo done
    m = 1# - y3 / yMoved
    If m > 0# Then ABFactor = m
done:
End Function

' Secant through (x1, y1) and (x2, y2), kept within [x1, x2]; the ordinates
' may be AB-scaled. Large ordinates are halved first, which is exact, so that
' |y1| + |y2| cannot overflow.
Private Function SafeSecant(ByVal x1 As Double, ByVal y1 As Double, _
                            ByVal x2 As Double, ByVal y2 As Double) As Double
    Dim a As Double, b As Double, den As Double

    a = Abs(y1): b = Abs(y2)
    If a > 1E+307 Or b > 1E+307 Then a = 0.5 * a: b = 0.5 * b
    den = a + b
    If Not (den > 0#) Then
        SafeSecant = 0.5 * x1 + 0.5 * x2
    Else
        SafeSecant = ClampD((b / den) * x1 + (a / den) * x2, x1, x2)
    End If
End Function

' d = a - b; False if it overflows (in C#, an infinite difference).
Private Function TrySubtract(ByVal a As Double, ByVal b As Double, ByRef d As Double) As Boolean
    On Error GoTo done
    d = a - b
    TrySubtract = True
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
' formula sees x itself rather than x rounded to 15 digits.
Private Function fEval(ByVal tmpl As String, ws As Worksheet, _
                       ByVal x As Double) As Double
    Dim s As String, hi As Double
    s = Trim$(Str(x))
    hi = Val(s)
    If hi <> x Then s = s & "+" & Trim$(Str(x - hi))
    fEval = CDbl(ws.Evaluate(Replace$(tmpl, "{X}", "(" & s & ")")))  ' eval in y_cell's sheet
End Function

Private Function MaxD(ByVal a As Double, ByVal b As Double) As Double
    If a > b Then MaxD = a Else MaxD = b
End Function

Private Function MinD(ByVal a As Double, ByVal b As Double) As Double
    If a < b Then MinD = a Else MinD = b
End Function

Private Function ClampD(ByVal c As Double, ByVal a As Double, ByVal b As Double) As Double
    If c < a Then
        ClampD = a
    ElseIf c > b Then
        ClampD = b
    Else
        ClampD = c
    End If
End Function
