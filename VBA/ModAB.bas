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
' Port of RModAB in C#/Root/Solvers/RModAB.cs (25 Dec 2026).
' The method starts with bisection and switches to interpolation when the
' function is close to linear within the bracket (IsNearLinear). An
' interpolation step is the root of a rational model through four points
' (RationalStep). When a is retained, its ordinate gets an Anderson-Bjorck
' weight. A step too close to an end of the bracket is moved inside
' (ClosingStep). The method returns to bisection when the bracket lags behind,
' unless the residual drops fast.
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

        If isAB Then switching = False Else switching = IsNearLinear(ya, yb, y3, margin)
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
            threshold = width
        ElseIf isAB Then
            ' Return to bisection if the bracket lags behind, unless the residual
            ' drops 42 times for up to 7 steps, or 4 times for up to 3 steps. A
            ' closing step that lags behind always returns. Each return makes the
            ' next switch stricter.
            If Distance(xa, xb) <= threshold Then
                slowSteps = 0
                fastSteps = 0
            Else
                ' The smaller residual of the bracket before this step. Its ends are now a and b0.
                yMin = MinD(Abs(ya), Abs(yb0))
                If Not closing And TimesLess(42#, ay3, yMin) And fastSteps < 7 Then
                    fastSteps = fastSteps + 1
                ElseIf Not closing And TimesLess(4#, ay3, yMin) And slowSteps < 3 Then
                    slowSteps = slowSteps + 1
                Else
                    isAB = False
                    weight = 1#
                    margin = margin * 0.5
                    slowSteps = 0
                    fastSteps = 0
                End If
            End If
            threshold = threshold * 0.5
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
