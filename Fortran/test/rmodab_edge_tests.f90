program rmodab_edge_tests
!! Edge-case tests for the safeguards of RModAB, driven through [[rmodab]].
!!
!! The 100-problem benchmark suite in root_tests never produces a non-finite or
!! overflowing residual, so it does not test the overflow and NaN safeguards of the
!! solver. The brackets below do. Without some of the safeguards, the solver still finds
!! the root, but slower. The tests for them also limit the number of evaluations.
!!
!! The safeguards are private to rmodab_module, so this program reaches them only
!! through the solver. The first case is decisive on its own: before
!! safe_midpoint it returned +Inf. The rest pin down the behaviour of brackets
!! and residuals at the extremes of the real kind, where the old inline arithmetic
!! overflowed even though the mathematical answer is an ordinary finite number.
!!
!! The sibling ports (C/test, Java, Python, Rust, TypeScript, Zig, Cython) test
!! the helpers directly against a shared table of expected values, which
!! this program cannot do without widening the module's public interface.
!!
!! The extremes and tolerances are relative to huge, tiny and epsilon of `wp`,
!! so the tests compile and run with each of REAL32, REAL64 and REAL128.

    use rmodab_module, only: wp => rmodab_rk, rmodab
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, &
                               ieee_positive_inf, ieee_negative_inf

    implicit none

    real(wp),parameter :: big = huge(1.0_wp)/1.8_wp       !! 1e308 in binary64: 2*big overflows
    real(wp),parameter :: small = tiny(1.0_wp)*1.0e8_wp   !! 2e-300 in binary64
    real(wp),parameter :: tol = max(1.0e-14_wp, 10.0_wp*epsilon(1.0_wp))   !! solver atol and rtol
    real(wp),parameter :: chk = max(1.0e-12_wp, 1000.0_wp*epsilon(1.0_wp)) !! accepted error of the root
    real(wp),parameter :: w = 0.1_wp*tol                  !! width of a bracket that is already converged

    integer :: passed, total
    integer :: evals      !! number of evaluations of the functions that count them
    real(wp),parameter :: steep_powers(4) = [0.2_wp, 1.0_wp/3.0_wp, 0.5_wp, 0.7_wp]
    real(wp) :: steep_m   !! power of `f_steep` and `f_signed_power`
    real(wp) :: steep_c   !! its factor
    integer :: i
    character(len=40) :: name

    passed = 0
    total = 0

    ! x1 + x2 overflows although both endpoints are finite. The naive midpoint
    ! (x1+x2)*0.5 becomes +Inf, the tolerance test then passes trivially and the
    ! solver returns +Inf. safe_midpoint computes 0.5*x1 + 0.5*x2 instead.
    call ck_root('x1 + x2 overflows',           f_mid,     1.0_wp*big,  1.7_wp*big,  1.2_wp*big)
    call ck_root('x1 + x2 overflows, negative', f_mid_neg, -1.7_wp*big, -1.0_wp*big, -1.2_wp*big)

    ! |f1| + |f2| overflows, so the old symmetry factor divided by an infinite
    ! f2 - f1 and always saw a perfectly symmetric bracket. The switching test
    ! is now skipped while f2 - f1 overflows, so the solver keeps bisecting.
    call ck_root('|f1| + |f2| overflows',       f_sym,     0.0_wp,      1.0_wp,      1.7_wp/2.2_wp)
    call ck_root('|f1| + |f2| overflows, wide', f_sym2,    -0.6_wp,     1.0_wp,      0.6_wp/1.62_wp)

    ! Large abscissae and asymmetric residuals: the textbook secant numerator
    ! x1*y2 - x2*y1 overflows while the secant point is an ordinary point of the
    ! bracket. f is linear, so the first midpoint switches to A&B, and rational_step
    ! works with distances relative to the bracket width: the first step finds the root.
    ! The textbook secant returns +-Inf until the residuals are small. The solver then
    ! falls back to the midpoint, so it still finds the root, but after more than 20
    ! evaluations. That is why their number is limited.
    call ck_root('secant numerator overflows',  f_secant,  1.0_wp*big,  1.7_wp*big,  1.2_wp*big, 8)
    call ck_root('secant numerator, negative',  f_secant_neg, -1.7_wp*big, -1.0_wp*big, -1.2_wp*big, 8)

    ! A NaN residual has no usable sign, so the bracket cannot be updated and
    ! the solver must not report success.
    call ck_rejects('NaN residual mid-solve',   f_nan,     0.0_wp,      1.0_wp)
    ! NaN inside a bracket that has already converged: the solver reports success,
    ! but with the better endpoint and its finite residual, not with the NaN.
    call ck_root('NaN residual, converged',     f_nan_tiny, 0.0_wp,     w,           0.4_wp*w)

    ! Overflow and infinite residuals in the switching test.
    ! |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite.
    call ck_root('hump',                        f_hump,      -1.0_wp, 1.0_wp, -5.0_wp/6.0_wp)
    ! f2 - f1 overflows: switching is disabled until the residuals shrink.
    call ck_root('f2 - f1 overflows',           f_tanh,      -1.0_wp, 1.0_wp, 0.3_wp)
    ! Infinite residuals at one or both ends of the bracket.
    call ck_root('infinite left residual',      f_inf_left,  -1.0_wp, 1.0_wp, 0.1_wp)
    call ck_root('infinite residuals',          f_inf_both,  -1.0_wp, 1.0_wp, 0.1_wp)
    ! The same after the switch to A&B: the secant point falls on a plateau, where the
    ! residual is infinite, or finite but with f2 - f1 overflowing.
    call ck_root('f2 - f1 overflows in A&B',    f_plateau,     0.0_wp, 1.0_wp, 0.55_wp + 0.0065_wp/1.83_wp)
    call ck_root('infinite residual in A&B',    f_plateau_inf, 0.0_wp, 1.0_wp, 0.55_wp + 0.0065_wp/1.83_wp)
    ! Subnormal residuals: 1/(f2 - f1) overflows close to the root, so the step is that of
    ! the plain secant. Without it, the solver bisects and takes about 2 times more evaluations.
    call ck_root('subnormal residuals',         f_subnormal, -1.0_wp, 1.0_wp, 0.2_wp**(1.0_wp/3.0_wp), 16)
    ! f101, L. Tomov counterexample: A&B keeps halving the residual without shrinking
    ! the bracket; the residual test must not keep it on A&B, but fall back to bisection.
    call ck_root('residual test',               f_tomov,     -acos(-1.0_wp), 1.0_wp, 0.0_wp, 50)  ! [-pi, 1]

    ! f(ax)*f(bx) underflows to zero, so a sign check by the product would miss that both
    ! have the same sign.
    call ck_rejects('same signs, tiny residuals', f_same_sign, 0.0_wp, 1.0_wp)
    ! With an infinite end, any bracket would pass a relative x-tolerance.
    call ck_rejects('infinite interval',        f_shift, 0.0_wp, ieee_value(1.0_wp, ieee_positive_inf))
    ! Zero tolerances: the bracket must shrink to neighbouring numbers and stop there.
    call ck_narrow('zero tolerances',           f_cubic, 0.0_wp, 2.0_wp, 7.0_wp**(1.0_wp/3.0_wp), 0.0_wp, -2)
    ! The narrowest tolerance that neighbouring numbers always satisfy: now it is a success.
    call ck_narrow('one epsilon',               f_cubic, 0.0_wp, 2.0_wp, 7.0_wp**(1.0_wp/3.0_wp), epsilon(1.0_wp), 0)

    ! Flat roots, f(x) ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these in binary64.
    call ck_power('flat, m = 3',                f_flat3,     -1.0_wp,  2.0_wp, 0.3_wp, 15)
    call ck_power('flat, m = 9',                f_flat9,     -1.0_wp,  2.0_wp, 0.3_wp, 15)
    ! The power is not an odd integer, so the fitted exponent is used as it is.
    call ck_power('flat, m = 2.5',              f_flat_frac, -1.0_wp,  2.0_wp, 0.3_wp, 30)
    ! Rounding these powers to 3 loses the near-linearity of the transformed function.
    steep_m = 3.2_wp
    call ck_power('flat, unsnapped', f_signed_power, -1.0_wp, 2.0_wp, 0.3_wp, 10)
    steep_m = 1.0_wp/3.2_wp
    call ck_power('steep, unsnapped', f_signed_power, -1.0_wp, 2.0_wp, 0.3_wp, 10)
    ! These look like a pure power from far away, but the root is simple.
    call ck_power('flat from far',              f_far,       -10.0_wp, 10.0_wp, 0.1_wp, 20)
    call ck_power('nearly flat',                f_nearly_flat, -11.0_wp, 9.0_wp, 0.3_wp, 20)
    ! A flat root with infinite residuals far from it, and one with subnormal residuals.
    call ck_power('flat, infinite residuals',   f_flat_huge, -1.0_wp,  2.0_wp, 0.3_wp, 35)
    call ck_power('flat, subnormal residuals',  f_flat_tiny, -1.0_wp,  2.0_wp, 0.3_wp, 60)

    ! Steep roots, f(x) ~ c*(x - r)^m with m < 1. Without the step for them, the interpolation takes
    ! 26 to 52 evaluations for these in binary64.
    do i = 1, 8
        steep_m = steep_powers(1 + mod(i - 1, 4))
        steep_c = merge(1.0_wp, -1.0_wp, i <= 4)
        write(name,'(A,F4.2,A)') 'steep, m = ', steep_m, merge('          ', ', negative', i <= 4)
        call ck_power(trim(name),               f_steep,     -1.0_wp,  2.0_wp, 0.3_wp, 20)
    end do
    ! Residuals next to the ends of the range. The ordinates are scaled, so their powers of 1/m > 1
    ! do not overflow or underflow.
    steep_m = 1.0_wp/3.0_wp
    steep_c = small
    call ck_power('steep, tiny residuals',      f_steep,     -1.0_wp,  2.0_wp, 0.3_wp, 20)
    steep_c = 0.25_wp*big
    call ck_power('steep, huge residuals',      f_steep,     -1.0_wp,  2.0_wp, 0.3_wp, 20)
    ! These look steep from far away, but the root is simple.
    call ck_power('steep from far',             f_far_steep, -1.0_wp,  2.0_wp, 0.3_wp, 25)
    call ck_power('nearly steep',               f_nearly_steep, -1.0_wp, 2.0_wp, 0.3_wp, 25)
    ! Steep down to a tiny distance from the root, so the power found is right at first and wrong
    ! later. The solver must drop it, restore the ordinates and go on with the interpolation.
    ! Otherwise, it takes 50 evaluations or more in binary64.
    call ck_power('steep, m = 1/2, then simple', f_steep_simple2, -1.0_wp, 2.0_wp, 0.3_wp, 24)
    call ck_power('steep, m = 1/3, then simple', f_steep_simple3, -1.0_wp, 2.0_wp, 0.3_wp, 24)

    ! The start of the solver: the ends and their values.
    ! An end that is a root is returned at once. The other end is not evaluated after the first one.
    call ck_start('root at the first end',      f_line, 0.5_wp, 2.0_wp, 0.5_wp, 0, 1)
    call ck_start('root at the second end',     f_line, 0.0_wp, 0.5_wp, 0.5_wp, 0, 2)
    call ck_start('equal ends at the root',     f_line, 0.5_wp, 0.5_wp, 0.5_wp, 0, 1)
    ! Equal ends elsewhere have no sign change
    call ck_start('equal ends',                 f_line, 1.0_wp, 1.0_wp, 1.0_wp, -1, 2)
    ! Known values at the ends are not evaluated again. Wrong ones of the same sign are rejected.
    call ck_start('known end values',           f_line, 1.0_wp, 0.0_wp, 0.0_wp, -1, 0, 0.5_wp, 0.5_wp)
    ! The ends in descending order, and with their known values: the same steps and the same root.
    call ck_same_steps('order of the ends',     f_cubic, 0.0_wp, 2.0_wp)
    call ck_same_steps('order of the ends, flat root', f_flat3, -1.0_wp, 2.0_wp)
    ! Without tolerances, the defaults apply: 1e-6 relative to the root, in no more steps than that takes.
    call ck_defaults('default tolerances',      f_cubic, 0.0_wp, 2.0_wp, 7.0_wp**(1.0_wp/3.0_wp), 12)
    ! Out of iterations: three of them after the two ends, and the status says so.
    call ck_start('iteration limit',            f_cubic, 0.0_wp, 2.0_wp, 0.0_wp, -2, 5, maxiter=3)

    write(*,'(A,I0,A,I0,A)') 'Fortran edge-cases: ', passed, '/', total, &
        merge(' PASS', ' FAIL', passed == total)
    if (passed /= total) error stop 1

contains

    !! f(x) = x/big - 1.2; the root is 1.2*big and x1 + x2 overflows.
    function f_mid(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = x/big - 1.2_wp
    end function f_mid

    !! Mirror of f_mid on the negative axis; the root is -1.2*big.
    function f_mid_neg(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = x/big + 1.2_wp
    end function f_mid_neg

    !! Endpoint residuals -1.7*big and 0.5*big: finite apart, overflowing summed.
    !! Written so that no intermediate product overflows. The root is 1.7/2.2.
    function f_sym(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = 1.7_wp*big*(x - 1.0_wp) + 0.5_wp*big*x
    end function f_sym

    !! Residuals -1.572*big and 1.02*big over an asymmetric bracket.
    function f_sym2(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = 1.62_wp*big*x - 0.6_wp*big
    end function f_sym2

    !! f(x) = 1e6*(x/big - 1.2): residuals -2e5 and 5e5 at big and 1.7*big, so
    !! |x*f| exceeds huge(); the root is 1.2*big.
    function f_secant(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = 1.0e6_wp*(x/big - 1.2_wp)
    end function f_secant

    !! Mirror of f_secant on the negative axis; the root is -1.2*big.
    function f_secant_neg(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = 1.0e6_wp*(x/big + 1.2_wp)
    end function f_secant_neg

    !! Finite endpoints of opposite sign, but NaN across the middle of the
    !! bracket, so the first bisection step produces a NaN residual.
    function f_nan(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    if (x > 0.4_wp .and. x < 0.6_wp) then
        f = ieee_value(f, ieee_quiet_nan)
    else
        f = x - 0.5_wp
    end if
    end function f_nan

    !! NaN inside the bracket [0, w], which is narrower than the tolerance, so the
    !! first midpoint has a NaN residual although the bracket has already converged.
    function f_nan_tiny(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    if (x > 0.0_wp .and. x < w) then
        f = ieee_value(f, ieee_quiet_nan)
    else
        f = x - 0.4_wp*w
    end if
    end function f_nan_tiny

    !! Linear pieces up to huge(): |ym| + |y3| overflows at the first midpoint.
    function f_hump(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    if (x <= 0.0_wp) then
        f = huge(1.0_wp)*(-0.2_wp + 1.2_wp*(x + 1.0_wp))
    else
        f = huge(1.0_wp)*(1.0_wp - 0.2_wp*x)
    end if
    end function f_hump

    !! Residuals near +-1.7*big, so f2 - f1 overflows; the root is 0.3.
    function f_tanh(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = 1.7_wp*big*tanh(10.0_wp*(x - 0.3_wp))
    end function f_tanh

    !! -Inf left of -0.5; the root is 0.1.
    function f_inf_left(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    if (x < -0.5_wp) then
        f = ieee_value(f, ieee_negative_inf)
    else
        f = x - 0.1_wp
    end if
    end function f_inf_left

    !! -Inf left of -0.5 and +Inf right of 0.9; the root is 0.1.
    function f_inf_both(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    if (x < -0.5_wp) then
        f = ieee_value(f, ieee_negative_inf)
    else if (x > 0.9_wp) then
        f = ieee_value(f, ieee_positive_inf)
    else
        f = x - 0.1_wp
    end if
    end function f_inf_both

    !! Linear from -0.9*big at 0, so the first midpoint switches to A&B. Then it rises steeply
    !! to 1.7*big, so that f2 - f1 overflows. The root is 0.55 + 0.0065/1.83.
    function f_plateau(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    if (x <= 0.55_wp) then
        f = big*(1.4_wp*x - 0.9_wp)
    else if (x < 0.6_wp) then
        f = big*(36.6_wp*(x - 0.55_wp) - 0.13_wp)
    else if (x < 0.9_wp) then
        f = 1.7_wp*big
    else
        f = 0.5_wp*big
    end if
    end function f_plateau

    !! The same with +Inf on the plateau.
    function f_plateau_inf(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    if (x >= 0.6_wp .and. x < 0.9_wp) then
        f = ieee_value(f, ieee_positive_inf)
    else
        f = f_plateau(x)
    end if
    end function f_plateau_inf

    !! Residuals of order `small`, 1e8 times tiny(); the root is 0.2**(1/3).
    function f_subnormal(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = small*(x*x*x - 0.2_wp)
    end function f_subnormal

    !! f101: -x**2 for x < 0, 7x**2 otherwise; the root is 0.
    function f_tomov(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    if (x < 0.0_wp) then
        f = -x*x
    else
        f = 7.0_wp*x*x
    end if
    end function f_tomov

    !! Positive on [0, 1], and so small that the product of two values is zero.
    function f_same_sign(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = small*(x + 2.0_wp)
    end function f_same_sign

    !! f(x) = x - 0.5
    function f_shift(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = x - 0.5_wp
    end function f_shift

    !! f(x) = x - 0.5, which is exact at the root. Counts the evaluations.
    function f_line(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = x - 0.5_wp
    end function f_line

    !! f(x) = x**3 - 7; no number of the three real kinds makes it zero. Counts the evaluations.
    function f_cubic(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = x*x*x - 7.0_wp
    end function f_cubic

    !! f(x) = (x - 0.3)**3 * exp(x)
    function f_flat3(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = (x - 0.3_wp)**3*exp(x)
    end function f_flat3

    !! f(x) = -(x - 0.3)**9 * exp(x)
    function f_flat9(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = -(x - 0.3_wp)**9*exp(x)
    end function f_flat9

    !! The power is 2.5, with the sign of x - 0.3.
    function f_flat_frac(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = sign(abs(x - 0.3_wp)**2.5_wp, x - 0.3_wp)*exp(x)
    end function f_flat_frac

    function f_signed_power(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = sign(abs(x - 0.3_wp)**steep_m, x - 0.3_wp)
    end function f_signed_power

    !! f(x) = x**3 - 0.001; the root is 0.1.
    function f_far(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = x*x*x - 0.001_wp
    end function f_far

    !! The slope at the root is 0.001.
    function f_nearly_flat(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = (x - 0.3_wp)**3 + 0.001_wp*(x - 0.3_wp)
    end function f_nearly_flat

    !! Overflows on most of the bracket.
    function f_flat_huge(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = (100.0_wp*huge(1.0_wp)**(1.0_wp/3.0_wp)*(x - 0.3_wp))**3
    end function f_flat_huge

    !! Underflows to zero close to the root.
    function f_flat_tiny(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = tiny(1.0_wp)*(x - 0.3_wp)**3
    end function f_flat_tiny

    !! f(x) = c*sign(x - 0.3)*|x - 0.3|**m * exp(x), with m < 1
    function f_steep(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = steep_c*sign(abs(x - 0.3_wp)**steep_m, x - 0.3_wp)*exp(x)
    end function f_steep

    !! Steep only from far away: the slope at the root is finite.
    function f_far_steep(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = asinh(1.0e4_wp*(x - 0.3_wp))
    end function f_far_steep

    !! Like the square root, except within 0.001 of the root.
    function f_nearly_steep(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = (x - 0.3_wp)/sqrt(abs(x - 0.3_wp) + 0.001_wp)
    end function f_nearly_steep

    !! Like the square root, except within 1e-10 of the root.
    function f_steep_simple2(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = (x - 0.3_wp)/sqrt(abs(x - 0.3_wp) + 1.0e-10_wp)
    end function f_steep_simple2

    !! Like the cube root, except within 1e-12 of the root.
    function f_steep_simple3(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    evals = evals + 1
    f = (x - 0.3_wp)/(abs(x - 0.3_wp) + 1.0e-12_wp)**(2.0_wp/3.0_wp)
    end function f_steep_simple3

    !! Asserts the solver reports success with a non-NaN residual and lands on the expected root,
    !! within the given number of evaluations, if any (`fun` must count them then).
    subroutine ck_root(name, fun, ax, bx, want, budget)
    character(len=*),intent(in) :: name
    procedure(fun_if) :: fun
    real(wp),intent(in) :: ax, bx, want
    integer,intent(in),optional :: budget

    real(wp) :: root, froot, scale
    integer :: iflag
    logical :: in_budget

    total = total + 1
    evals = 0
    call rmodab(fun, ax, bx, root, froot, iflag, atol=tol, rtol=tol)
    scale = max(abs(want), 1.0_wp)
    in_budget = .true.
    if (present(budget)) in_budget = evals > 0 .and. evals <= budget
    if (iflag == 0 .and. in_budget .and. .not. ieee_is_nan(root) .and. .not. ieee_is_nan(froot) .and. &
        abs(root - want) <= chk*scale) then
        passed = passed + 1
    else
        write(*,'(A,A,A,ES24.17,A,ES24.17,A,ES24.17,A,I0)',advance='no') 'FAIL ', name, &
            ': got ', root, ' f ', froot, ' want ', want, ' iflag ', iflag
        if (present(budget)) write(*,'(A,I0)',advance='no') ' evaluations ', evals
        write(*,*)
    end if
    end subroutine ck_root

    !! Asserts success within the given number of evaluations, that `froot` is the value at the root
    !! and, unless the residual is zero, that the root is the expected one.
    subroutine ck_power(name, fun, ax, bx, want, budget)
    character(len=*),intent(in) :: name
    procedure(fun_if) :: fun
    real(wp),intent(in) :: ax, bx, want
    integer,intent(in) :: budget

    real(wp) :: root, froot
    integer :: iflag, count

    total = total + 1
    evals = 0
    call rmodab(fun, ax, bx, root, froot, iflag, atol=tol, rtol=tol, ftol=0.0_wp)
    count = evals
    if (iflag == 0 .and. count <= budget .and. abs(froot - fun(root)) <= 0.0_wp .and. &
        (abs(root - want) <= chk .or. abs(froot) <= 0.0_wp)) then
        passed = passed + 1
    else
        write(*,'(A,A,A,ES24.17,A,ES24.17,A,I0,A,I0)') 'FAIL ', name, &
            ': got ', root, ' f ', froot, ' iflag ', iflag, ' evaluations ', count
    end if
    end subroutine ck_power

    !! Asserts the solver reports failure rather than returning a bogus root.
    subroutine ck_rejects(name, fun, ax, bx)
    character(len=*),intent(in) :: name
    procedure(fun_if) :: fun
    real(wp),intent(in) :: ax, bx

    real(wp) :: root, froot
    integer :: iflag

    total = total + 1
    call rmodab(fun, ax, bx, root, froot, iflag, atol=tol, rtol=tol)
    if (iflag /= 0) then
        passed = passed + 1
    else
        write(*,'(A,A,A,ES24.17,A,ES24.17,A,I0)') 'FAIL ', name, &
            ': reported success at ', root, ' f ', froot, ' iflag ', iflag
    end if
    end subroutine ck_rejects

    !! Asserts that with so small a relative tolerance the solver ends quickly, next to the root,
    !! with the expected status.
    subroutine ck_narrow(name, fun, ax, bx, want, rtol, status)
    character(len=*),intent(in) :: name
    procedure(fun_if) :: fun
    real(wp),intent(in) :: ax, bx, want, rtol
    integer,intent(in) :: status

    real(wp) :: root, froot
    integer :: iflag

    total = total + 1
    evals = 0
    call rmodab(fun, ax, bx, root, froot, iflag, atol=0.0_wp, rtol=rtol, ftol=0.0_wp)
    if (iflag == status .and. abs(root - want) <= 4.0_wp*spacing(want) .and. evals <= 40) then
        passed = passed + 1
    else
        write(*,'(A,A,A,ES24.17,A,ES24.17,A,I0,A,I0)') 'FAIL ', name, &
            ': got ', root, ' want ', want, ' iflag ', iflag, ' evaluations ', evals
    end if
    end subroutine ck_narrow

    !! Asserts the status, the root and the exact number of evaluations. `fun` must count them.
    subroutine ck_start(name, fun, ax, bx, want, status, count, fax, fbx, maxiter)
    character(len=*),intent(in) :: name
    procedure(fun_if) :: fun
    real(wp),intent(in) :: ax, bx, want
    integer,intent(in) :: status, count
    real(wp),intent(in),optional :: fax, fbx
    integer,intent(in),optional :: maxiter

    real(wp) :: root, froot
    integer :: iflag

    total = total + 1
    evals = 0
    call rmodab(fun, ax, bx, root, froot, iflag, atol=tol, rtol=tol, maxiter=maxiter, fax=fax, fbx=fbx)
    if (iflag == status .and. evals == count .and. (status /= 0 .or. (root == want .and. froot == 0.0_wp))) then
        passed = passed + 1
    else
        write(*,'(A,A,A,ES24.17,A,ES24.17,A,I0,A,I0)') 'FAIL ', name, &
            ': got ', root, ' f ', froot, ' iflag ', iflag, ' evaluations ', evals
    end if
    end subroutine ck_start

    !! Asserts that the ends in descending order, and with their values given, lead to the same
    !! root in the same number of evaluations, less the two that are given.
    subroutine ck_same_steps(name, fun, ax, bx)
    character(len=*),intent(in) :: name
    procedure(fun_if) :: fun
    real(wp),intent(in) :: ax, bx

    real(wp) :: root(3), froot(3), fa, fb
    integer :: iflag(3), count(3)

    total = total + 1
    fa = fun(ax)
    fb = fun(bx)
    evals = 0
    call rmodab(fun, ax, bx, root(1), froot(1), iflag(1), atol=tol, rtol=tol)
    count(1) = evals
    evals = 0
    call rmodab(fun, bx, ax, root(2), froot(2), iflag(2), atol=tol, rtol=tol)
    count(2) = evals
    evals = 0
    call rmodab(fun, bx, ax, root(3), froot(3), iflag(3), atol=tol, rtol=tol, fax=fb, fbx=fa)
    count(3) = evals + 2
    if (all(iflag == 0) .and. all(root == root(1)) .and. all(froot == froot(1)) .and. &
        all(count == count(1)) .and. count(1) > 4) then
        passed = passed + 1
    else
        write(*,'(A,A,A,3ES25.17,A,3(1X,I0),A,3(1X,I0))') 'FAIL ', name, &
            ': got ', root, ' iflag', iflag, ' evaluations', count
    end if
    end subroutine ck_same_steps

    !! Asserts that the solver works without the optional arguments, to its default tolerance.
    subroutine ck_defaults(name, fun, ax, bx, want, budget)
    character(len=*),intent(in) :: name
    procedure(fun_if) :: fun
    real(wp),intent(in) :: ax, bx, want
    integer,intent(in) :: budget

    real(wp) :: root, froot
    integer :: iflag

    total = total + 1
    evals = 0
    call rmodab(fun, ax, bx, root, froot, iflag)
    if (iflag == 0 .and. evals <= budget .and. abs(root - want) <= 1.0e-6_wp*abs(want)) then
        passed = passed + 1
    else
        write(*,'(A,A,A,ES24.17,A,ES24.17,A,I0,A,I0)') 'FAIL ', name, &
            ': got ', root, ' want ', want, ' iflag ', iflag, ' evaluations ', evals
    end if
    end subroutine ck_defaults

    !! Shape of the user functions above, for the dummy-procedure declarations.
    function fun_if(x) result(f)
    real(wp),intent(in) :: x
    real(wp) :: f
    f = x
    end function fun_if

end program rmodab_edge_tests
