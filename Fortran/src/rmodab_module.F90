!*****************************************************************************************
!>
!  Rational version of the modified Anderson-Bjorck method (RModAB) for finding a root of a
!  continuous function of one real variable within an interval where it changes sign.
!  No derivatives are needed.
!
!  The module is independent: it uses no other modules or libraries besides the intrinsic
!  ones. The solver is a plain subroutine that takes the function as an argument:
!
!```fortran
!  use rmodab_module, only: rmodab, wp => rmodab_rk
!  ...
!  call rmodab(f, 0.0_wp, 2.0_wp, x, fx, iflag, rtol=1.0e-14_wp)
!```
!
!### Authors
!  * Ned Ganchovski, Proektsoft EOOD
!
!### See also
!  * https://github.com/Proektsoft-EOOD/ModAB-Root-Finding
!
!@note The default real kind (`wp`) can be
!      changed using optional preprocessor flags.
!      This library was built with real kind:
#ifdef REAL32
!      `real(kind=real32)` [4 bytes]
#elif REAL64
!      `real(kind=real64)` [8 bytes]
#elif REAL128
!      `real(kind=real128)` [16 bytes]
#else
!      `real(kind=real64)` [8 bytes]
#endif

    module rmodab_module

    use iso_fortran_env

    implicit none

    private

#ifdef REAL32
    integer,parameter,public :: rmodab_rk = real32   !! real kind used by this module [4 bytes]
#elif REAL64
    integer,parameter,public :: rmodab_rk = real64   !! real kind used by this module [8 bytes]
#elif REAL128
    integer,parameter,public :: rmodab_rk = real128  !! real kind used by this module [16 bytes]
#else
    integer,parameter,public :: rmodab_rk = real64   !! real kind used by this module [8 bytes]
#endif

    integer,parameter :: wp = rmodab_rk  !! local copy of `rmodab_rk` with a shorter name

    ! Infinity is made from its bits, since `ieee_arithmetic` slows down the procedures that use it (see [[rmodab]])
#ifdef REAL32
    real(wp),parameter,private :: infinity = transfer(int(z'7F800000',int32),1.0_wp)
#elif REAL128
    real(wp),parameter,private :: infinity = transfer(shiftl(int(z'7FFF',selected_int_kind(38)),112),1.0_wp)
#else
    real(wp),parameter,private :: infinity = transfer(int(z'7FF0000000000000',int64),1.0_wp)
#endif

    type :: flat_root_detector
        !! Checks if the root is flat, `f(x) ~ c*(x - r)^m`, by fitting this model to the bisection steps:
        !! to both ends of the bracket and its midpoint. This needs no other evaluations of `f`.
        !! It finds a steep root too, if the bisection steps get to it first.
        !! See [[flat_root_power]].
        integer  :: steps = 0          !! steps in a row that look flat
        integer  :: unsettled = 0      !! steps with exponents that did not settle. At the limit, the fits stop.
        real(wp) :: y1 = 0.0_wp        !! the first step in the row: `a`,
        real(wp) :: y2 = 0.0_wp        !! `b`
        real(wp) :: y3 = 0.0_wp        !! and the midpoint
        real(wp) :: h1 = 0.0_wp        !! exponent fitted to the step before the last one
        real(wp) :: h2 = 0.0_wp        !! exponent fitted to the last step
    end type flat_root_detector

    type :: steep_root_detector
        !! Checks if the root is steep, `f(x) ~ c*(x - r)^m` with `m < 1`, by fitting this model to the
        !! interpolation steps: to both ends of the bracket before the step, `a` and `b0`, and the point
        !! `b` inside. See [[steep_root_power]].
        integer  :: fits = 0           !! fits made. At the limit, they stop.
        real(wp) :: p = 0.0_wp         !! first candidate, fitted only if the next one succeeds
        real(wp) :: q = 0.0_wp         !! the ratios of its ordinates
        real(wp) :: c = 0.0_wp         !! ratio of distances, zero when there is no candidate
        real(wp) :: h = 0.0_wp         !! last successful fit, 0 if pending, -1 if already tried without success
    end type steep_root_detector

    real(wp),parameter,private :: max_exponent = 12.0_wp !! exponents `1/m` above this belong to jumps,
                                                         !! or to functions like a logarithm
    real(wp),parameter,private :: min_positive = tiny(1.0_wp)*epsilon(1.0_wp) !! the smallest positive (subnormal) number

    abstract interface
        function rmodab_func(x) result(f)
            !! Interface to the function to find the root of.
            !! It should evaluate f(x) for any x in the interval (ax,bx)
            import :: wp
            implicit none
            real(wp),intent(in) :: x !! independent variable
            real(wp) :: f !! f(x)
        end function rmodab_func
    end interface

    public :: rmodab_func
    public :: rmodab

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Rational version of the modified Anderson-Bjorck method (RModAB). It combines bisection,
!  Anderson-Bjorck and rational interpolation. At a flat (multiple) or a steep root,
!  `f ~ c*(x - r)^m` with `m > 1` or `m < 1`, it finds `m` and solves for `sign(f)*|f|^(1/m)`,
!  which has a simple root there.
!
!  `f(ax)` and `f(bx)` must have opposite signs, unless one of them is a root within `ftol`.
!  The ends can be given in any order.
!
!### See also
!  * N Ganchovski and A Traykov, "Modified Anderson-Bjork's method for solving
!    non-linear equations in structural mechanics", IOP Conf. Ser.: Mater. Sci. Eng. 1276,
!    Feb. 2023.
!  * Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
!    Improvements to the Modified Anderson-Björck (modAB) Root-Finding Algorithm.
!    Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
!
!### How it works
!  * The bracket is kept as `b`, the point evaluated last, and `a`, the opposite end. `a0` and
!    `b0` are the points dropped last beyond `a` and `b`. A side that has none yet takes it at
!    infinity.
!  * It starts with bisection and switches to interpolation when the midpoint is close enough to
!    the chord ([[is_near_linear]]).
!  * An interpolation step is the root of a rational model through the four points
!    ([[rational_step]]). When `a` is retained, its ordinate gets an Anderson-Bjorck weight.
!  * It returns to bisection when the bracket lags behind what bisection would have reached,
!    unless the residual drops fast. Each return makes the next switch stricter.
!  * If the bisection steps show a flat root, `f ~ c*(x - r)^m` with `m > 1`, the ordinates are
!    raised to the power of `1/m` and interpolation starts ([[flat_root_power]]). They are restored
!    on return to bisection.
!  * At a steep root, `m < 1`, the interpolation steps are slow, although the bracket does not lag
!    behind. `m` is then found from two such steps ([[steep_root_power]]) and the interpolation
!    goes on with the ordinates raised to the power of `1/m`. If that does not help, it goes on
!    without it.
!  * A step within half the x-tolerance of an end is moved inside, to get to the other side
!    of the root and close the bracket ([[closing_step]]).
!
!  This is the Fortran form of the C# reference implementation in
!  https://github.com/Proektsoft-EOOD/ModAB-Root-Finding (`C#/Root/Solvers/RModAB.cs`). Both
!  versions evaluate `f` at the same points. The differences are that the x-tolerance is
!  `max(atol, rtol*|x|)`, that there is a tolerance for `f` and that the better end of the
!  final bracket is returned, since its function value is known.
!
!@note NaN and infinity are detected with ordered comparisons rather than `ieee_arithmetic`. A
!      procedure that uses that module must save and restore the floating-point environment on
!      every call, which cost 1.3 us per solve (5x the run time) with gfortran on Windows.
!      Ordered comparisons are exact under IEEE semantics; they would only break under
!      `-ffast-math` / `-ffinite-math-only`.
!
!@note If `f` is an internal procedure, gfortran calls it through a trampoline on the stack of
!      the calling procedure. Setting it up is a system call on Windows, which takes about 3 us:
!      10 times longer than most solutions. A module procedure has no such cost.

    subroutine rmodab(f,ax,bx,xzero,fzero,iflag,ftol,rtol,atol,maxiter,fax,fbx)

    implicit none

    procedure(rmodab_func)        :: f        !! the function `f(x)` to find the root of
    real(wp),intent(in)           :: ax       !! one end of the initial interval
    real(wp),intent(in)           :: bx       !! the other end
    real(wp),intent(out)          :: xzero    !! abscissa approximating a zero of `f` in the interval `ax`,`bx`
    real(wp),intent(out)          :: fzero    !! value of `f` at the root (`f(xzero)`)
    integer,intent(out)           :: iflag    !! status flag (`0`=root found, `-1`=no sign change, infinite end
                                              !! of the interval or NaN residual, `-2`=max iterations reached
                                              !! or no numbers left inside the bracket)
    real(wp),intent(in),optional  :: ftol     !! absolute tolerance for `f=0` (default `0`)
    real(wp),intent(in),optional  :: rtol     !! relative tolerance for `x` (default `1e-6`)
    real(wp),intent(in),optional  :: atol     !! absolute tolerance for `x` (default `1e-12`)
    integer,intent(in),optional   :: maxiter  !! maximum number of iterations (default `2000`)
    real(wp),intent(in),optional  :: fax      !! if `f(ax)` is already known, it can be input here
    real(wp),intent(in),optional  :: fbx      !! if `f(bx)` is already known, it can be input here

    real(wp) :: xa,ya            !! the end of the bracket opposite to `b`
    real(wp) :: xb,yb            !! the point evaluated last
    real(wp) :: xa0,ya0,xb0,yb0  !! the points dropped last beyond `a` and `b`
    real(wp) :: x,y              !! the new point
    real(wp) :: weight           !! Anderson-Bjorck weight of `a`. The latest point `b` is never scaled.
    real(wp) :: margin           !! reduces the deviation allowed by the switching test: halved on each return to bisection
    real(wp) :: threshold        !! bracket width that bisection would have reached, times 4
    integer  :: slow_steps       !! steps in a row that lag behind, with the residual dropping 4 times
    integer  :: fast_steps       !! the same, dropping 42 times
    logical  :: is_ab            !! interpolation (true) or bisection (false)
    logical  :: switching        !! this bisection switches to interpolation
    logical  :: closing          !! this is a closing step
    logical  :: is_lagging       !! the bracket lags behind what bisection would have reached
    real(wp) :: power            !! exponent `1/m` of the ordinates. Less than 1 while solving for a flat root
                                 !! and more for a steep one.
    real(wp) :: log_scale        !! large exponents need scaling of the ordinates, against overflow
    logical  :: is_wrong_power   !! the residual does not drop as it should with the right exponent
    real(wp) :: raw              !! callback value before transforming y
    real(wp) :: fa,fb            !! the values of `f` at `a` and `b`, without this exponent
    type(flat_root_detector) :: flat_root   !! finds this exponent from the bisection steps in a row
    type(steep_root_detector) :: steep_root !! the same for `m < 1`, from the slow interpolation steps
    real(wp) :: tol_a,tol_r,tol_f !! the tolerances used: `atol`, `rtol` and `ftol`, or their defaults
    real(wp) :: xs,eps,h,width,m,y_abs,y_min
    integer  :: i                !! iteration counter
    integer  :: limit            !! maximum number of iterations

    tol_f = 0.0_wp
    tol_r = 1.0e-6_wp
    tol_a = 1.0e-12_wp
    limit = 2000
    if (present(ftol))    tol_f = max(abs(ftol), 0.0_wp)
    if (present(rtol))    tol_r = abs(rtol)
    if (present(atol))    tol_a = abs(atol)
    if (present(maxiter)) limit = abs(maxiter)

    ! An end that is a root needs no bracket
    if (present(fax)) then
        fa = fax
    else
        fa = f(ax)
    end if
    xzero = ax
    fzero = fa
    iflag = 0
    if (abs(fa) <= tol_f) return

    if (present(fbx)) then
        fb = fbx
    else
        fb = f(bx)
    end if
    if (abs(fb) <= tol_f) then
        xzero = bx
        fzero = fb
        return
    end if

    ! The ends must be finite and the residuals must have opposite signs. Written so that NaN fails too.
    if (.not. (is_finite(ax) .and. is_finite(bx) .and. &
        ((fa <= 0.0_wp .and. fb >= 0.0_wp) .or. (fa >= 0.0_wp .and. fb <= 0.0_wp)))) then
        iflag = -1
        return
    end if

    ! a is the left end
    if (ax < bx) then
        xa = ax; xb = bx
    else
        xa = bx; xb = ax
        y = fa; fa = fb; fb = y
    end if
    ya = fa; xa0 = -infinity; ya0 = fa
    yb = fb; xb0 =  infinity; yb0 = fb
    is_ab = .false.
    weight = 1.0_wp
    margin = 1.0_wp
    threshold = 0.0_wp
    slow_steps = 0
    fast_steps = 0
    power = 1.0_wp
    log_scale = 0.0_wp

    do i = 1, limit

        x = safe_midpoint(xa,xb)
        if (is_ab) then
            xs = rational_step(xa,ya,xb,yb,xa0,ya0,xb0,yb0,weight)
            if (is_inside(xs,xa,xb)) x = xs
            ! Otherwise, the step has overflowed or underflowed: keep the midpoint
        end if

        eps = max(tol_a, tol_r*abs(x))
        width = abs(xa - xb)
        if (width <= eps) exit

        h = 0.5_wp*eps
        closing = min(abs(x - xa), abs(x - xb)) <= h
        if (closing) then
            call closing_step(x,xa,ya,xb,xa0,ya0,eps,threshold)
            if (x == xa .or. x == xb) exit ! There are no numbers left inside the bracket
        end if

        y = f(x)
        y_abs = abs(y)
        if (.not. (y_abs > tol_f)) then ! A root or NaN, with a single branch on the hot path
            xzero = x
            fzero = y
            iflag = merge(0, -1, y_abs <= tol_f)
            return
        end if

        raw = y

        switching = .false.
        if (is_ab) then
            if (power /= 1.0_wp) then
                y = signed_power(y,power,log_scale)
                y_abs = abs(y)
            end if
        else if (is_near_linear(ya,yb,y,margin)) then
            switching = .true.
        else if (can_be_power(ya,yb,y)) then
            flat_root%steps = flat_root%steps + 1
            if (flat_root%steps == 1) then
                flat_root%y1 = ya
                flat_root%y2 = yb
                flat_root%y3 = y
            else if (flat_root%steps >= 3 .and. flat_root%unsettled < 12) then
                power = flat_root_power(flat_root,ya,yb,yb0,y,margin)
                switching = power /= 1.0_wp
            end if
        else
            flat_root%steps = 0
        end if

        if ((yb < 0.0_wp) .eqv. (y < 0.0_wp)) then ! The same sign: neither of them is zero or NaN
            if (is_ab) then ! a is retained once more: Anderson-Bjorck
                m = 1.0_wp - y/yb
                if (.not. (m > 0.0_wp)) m = 0.5_wp
                weight = weight*m
            end if
            xb0 = xb; yb0 = yb
        else
            xa0 = xb0; ya0 = yb0
            xb0 = xa;  yb0 = ya
            xa = xb;   ya = yb
            fa = fb
            weight = 1.0_wp
        end if
        xb = x; yb = y
        fb = raw

        if (switching) then
            is_ab = .true.
            flat_root%steps = 0
            threshold = min(width, huge(1.0_wp))
        else if (is_ab) then
            ! The smaller residual of the bracket before this step. Its ends are now a and b0.
            y_min = min(abs(ya), abs(yb0))
            is_lagging = .not. (abs(xb - xa) <= threshold)
            ! At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
            ! is not checked: a switch there would renew the limits below and weaken the worst case.
            if (power == 1.0_wp .and. 6.0_wp*y_abs > y_min .and. .not. (closing .or. is_lagging)) then
                power = steep_root_power(steep_root,xa,ya,xb,yb,xb0,yb0,margin)
                switching = power > 1.0_wp
            end if
            if (switching) then
                weight = 1.0_wp
                slow_steps = 0
                fast_steps = 0
                threshold = 0.5_wp*abs(xb0 - xa)
            else
                ! Return to bisection if the bracket lags behind, unless the residual drops 42
                ! times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
                ! behind always returns. Each return makes the next switch stricter.
                ! The limits apply to the transformed residuals at a flat root. The true ones drop m
                ! times faster in digits, so they would let the bracket lag for too long.
                ! The power is wrong if the residual does not even halve at a flat root, or drop 8
                ! times at a steep one. In the second case, the interpolation goes on without it,
                ! unless the bracket lags behind.
                is_wrong_power = power /= 1.0_wp .and. merge(2.0_wp, 8.0_wp, power < 1.0_wp)*y_abs > y_min
                if (.not. (is_lagging .or. is_wrong_power)) then
                    slow_steps = 0
                    fast_steps = 0
                else if (.not. (closing .or. is_wrong_power) .and. 42.0_wp*y_abs < y_min .and. fast_steps < 7) then
                    fast_steps = fast_steps + 1
                else if (.not. (closing .or. is_wrong_power) .and. 4.0_wp*y_abs < y_min .and. slow_steps < 3) then
                    slow_steps = slow_steps + 1
                else
                    is_ab = power > 1.0_wp .and. is_wrong_power .and. .not. (closing .or. is_lagging)
                    weight = 1.0_wp
                    margin = 0.5_wp*margin
                    slow_steps = 0
                    fast_steps = 0
                    steep_root%c = 0.0_wp
                    steep_root%h = 0.0_wp
                    if (power /= 1.0_wp) then ! Restore the ordinates
                        m = 1.0_wp/power
                        ya = inverse_power(ya,m,log_scale); ya0 = inverse_power(ya0,m,log_scale)
                        yb = inverse_power(yb,m,log_scale); yb0 = inverse_power(yb0,m,log_scale)
                        power = 1.0_wp
                    end if
                end if
                threshold = 0.5_wp*threshold
            end if
        end if

        if (switching .and. power /= 1.0_wp) then ! Transform the ordinates
            log_scale = 0.0_wp
            ! The larger finite ordinate divided by its own magnitude gives exactly +/-1.
            if (power > 1.0_wp .and. is_finite(ya) .and. is_finite(yb)) then
                if (abs(ya) >= abs(yb)) then
                    log_scale = log(abs(ya))
                    ya = sign(1.0_wp,ya)
                    yb = signed_power(yb,power,log_scale)
                else
                    log_scale = log(abs(yb))
                    yb = sign(1.0_wp,yb)
                    ya = signed_power(ya,power,log_scale)
                end if
            else
                if (power > 1.0_wp) log_scale = log(max(abs(ya),abs(yb)))
                ya = signed_power(ya,power,log_scale)
                yb = signed_power(yb,power,log_scale)
            end if
            ya0 = signed_power(ya0,power,log_scale)
            yb0 = signed_power(yb0,power,log_scale)
        end if

    end do

    ! The bracket has converged, or it is out of iterations or of numbers inside
    call choose_best(xa,xb,fa,fb,xzero,fzero)
    iflag = merge(0, -2, abs(xa - xb) <= max(tol_a, tol_r*max(abs(xa), abs(xb))))

    end subroutine rmodab
!*****************************************************************************************

!*****************************************************************************************
!>
!  Root of `f(x) = (x - r)/(p*x^2 + q*x + s)` through `a`, `b` (with the weight of `a`) and the
!  dropped points `a0`, `b0`. A point at infinity turns it into the 3-point model with `p = 0`.
!  Distances are relative to the bracket width and ordinates to `fa - fb`, so the scale does
!  not matter. The step is kept within 0.3 and 1.7 of the secant step. When the curvature
!  changes sign within the bracket, it is the secant step.
!
!  The result can be outside the bracket or NaN after overflow or underflow, so the caller
!  must check it with [[is_inside]].

    pure function rational_step(x1,y1,x2,y2,x10,y10,x20,y20,weight) result(x)

    implicit none

    real(wp),intent(in) :: x1,y1    !! `a`
    real(wp),intent(in) :: x2,y2    !! `b`
    real(wp),intent(in) :: x10,y10  !! `a0`
    real(wp),intent(in) :: x20,y20  !! `b0`
    real(wp),intent(in) :: weight   !! Anderson-Bjorck weight of `a`
    real(wp) :: x

    real(wp) :: xa,ya,fa,xb,yb,fb,xa0,ya0,xb0,yb0
    real(wp) :: w,k,step,t,u,v,dy,da,db,ra,rb,ra0,rb0,dra,ca,cb,s

    fa = y1*weight
    if (abs(fa) < abs(y2)) then ! Measure from the end with the smaller ordinate
        xa = x2; ya = y2; xa0 = x20; ya0 = y20
        xb = x1; yb = y1; xb0 = x10; yb0 = y10
        fb = fa
        fa = y2
    else
        xa = x1; ya = y1; xa0 = x10; ya0 = y10
        xb = x2; yb = y2; xb0 = x20; yb0 = y20
        fb = y2
    end if

    w = xa - xb
    k = 1.0_wp/(fa - fb)
    rb = fb*k      ! Within [-1/2, 0)
    step = w*rb    ! The secant step. It cannot overflow.
    if (.not. (abs(rb) >= tiny(1.0_wp) .and. is_finite(rb))) then ! fa - fb or fb*k is out of range
        if (k == 0.0_wp) then ! fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
            if (is_finite(fa)) then
                x = xb - w*(0.5_wp*fb/(0.5_wp*fa - 0.5_wp*fb))
            else
                x = safe_midpoint(xa,xb)
            end if
            return
        end if
        if (.not. is_finite(k)) then ! fa - fb is subnormal: plain secant
            x = xb - w*(fb/(fa - fb))
            return
        end if
        t = w*k ! fb*k has underflowed: multiply by the width first
        if (is_finite(t)) step = t*fb
    end if

    u = w/(xb - xb0)
    v = w/(xa0 - xa) ! 0 for a point at infinity
    dy = ya - yb
    db = dy - (yb - yb0)*u
    da = (ya0 - ya)*v - dy
    ! The curvature does not change sign: da and db have the same sign
    if (u == 0.0_wp .or. v == 0.0_wp .or. same_sign(da,db)) then
        ra = fa*k
        ra0 = ya0*k
        rb0 = yb0*k
        ca = ra0*u*(1.0_wp + v)
        cb = rb0*v*(1.0_wp + u)
        dra = ra - ra0
        ! The step in units of the secant step
        s = -(cb*dra*(1.0_wp + v) + ca*(ra - rb0)) / &
             (cb*(rb*dra*v + ra0) + ca*(ra*(rb0 - rb)*u + rb0))
        if (is_finite(s)) then
            if (s < 0.3_wp) then
                s = 0.3_wp
            else if (s > 1.7_wp) then
                s = 1.7_wp
            end if
            step = step*s
        end if
    end if
    x = xb - step

    end function rational_step
!*****************************************************************************************

!*****************************************************************************************
!>
!  Closing step: `x` falls within `eps/2` of an end of the bracket. Step inside from that end,
!  to get to the other side of the root. At `b`, the step is `eps/2`. Returns an end of the
!  bracket if there are no numbers inside.

    pure subroutine closing_step(x,xa,ya,xb,xa0,ya0,eps,threshold)

    implicit none

    real(wp),intent(inout) :: x          !! the step to move
    real(wp),intent(in)    :: xa,ya      !! the retained end
    real(wp),intent(in)    :: xb         !! the latest point
    real(wp),intent(in)    :: xa0,ya0    !! the point dropped beyond `a`
    real(wp),intent(in)    :: eps        !! x-tolerance
    real(wp),intent(inout) :: threshold  !! of the bracket width

    real(wp) :: h,dx,u,dy
    logical :: is_longer

    h = 0.5_wp*eps
    dx = xa - xb
    if (abs(x - xa) <= h) then
        ! At the retained end a, it is the step of the secant through a and the point dropped
        ! beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
        ! that falls on a itself is moved.
        is_longer = .false.
        u = h
        dy = abs(ya0) - abs(ya)
        if (dy > 0.0_wp) then ! No division by zero while there is no such point
            u = abs(xa - xa0)*(abs(ya)/dy)
            is_longer = u > h .and. u < abs(dx) - h
        end if
        if (.not. is_longer) then
            if (x /= xa) return
            u = h
        end if
        x = xa - sign(u,dx)
        if (eps < threshold) threshold = eps ! If a is just flat: bisect
    else
        x = xb + sign(h,dx)
    end if
    if (x /= xa .and. x /= xb) return

    ! eps/2 is lost to rounding: take the next number inside
    if (x == xa) then
        x = nearest(x, -dx)
    else
        x = nearest(x, dx)
    end if

    end subroutine closing_step
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compares the midpoint value `y3` with that of the chord. The more symmetric the bracket, the
!  larger the allowed deviation. Infinite values fail the test.

    pure function is_near_linear(y1,y2,y3,margin) result(near)

    implicit none

    real(wp),intent(in) :: y1
    real(wp),intent(in) :: y2
    real(wp),intent(in) :: y3
    real(wp),intent(in) :: margin !! `1`, halved on each return to bisection
    logical :: near

    real(wp) :: dy,ym,r,k

    dy = y2 - y1
    ym = 0.5_wp*(y1 + y2)
    r = 1.0_wp - abs(ym/dy)
    k = margin*r*r
    near = is_finite(dy) .and. abs(ym - y3) < k*abs(ym) + k*abs(y3)

    end function is_near_linear
!*****************************************************************************************

!*****************************************************************************************
!>
!  Checks if `c*(x - r)^m`, with any `m > 0`, can pass through the ends of the bracket and its
!  midpoint `y3`. Then, the end on the side of `y3` exceeds both `y3` and the opposite end.

    pure function can_be_power(y1,y2,y3) result(can_be)

    implicit none

    real(wp),intent(in) :: y1
    real(wp),intent(in) :: y2
    real(wp),intent(in) :: y3
    logical :: can_be

    if (y3 > 0.0_wp) then
        can_be = y1 + y2 > 0.0_wp .and. (y1 > y3 .or. y2 > y3)
    else
        can_be = y1 + y2 < 0.0_wp .and. (y1 < y3 .or. y2 < y3)
    end if

    end function can_be_power
!*****************************************************************************************

!*****************************************************************************************
!>
!  Returns `sign(y)*|y/scale|^p` for `y /= 0`. It is faster than `**` and exact enough here.
!  The result is never 0, so it keeps its sign.

    pure function signed_power(y,p,log_scale) result(z)

    implicit none

    real(wp),intent(in) :: y
    real(wp),intent(in) :: p
    real(wp),intent(in) :: log_scale !! logarithm of the scale
    real(wp) :: z

    z = exp(p*(log(abs(y)) - log_scale))
    if (z < min_positive) z = min_positive
    z = sign(z,y)

    end function signed_power
!*****************************************************************************************

!*****************************************************************************************
!>
!  The opposite of [[signed_power]], with `p = 1/power`.

    pure function inverse_power(y,p,log_scale) result(z)

    implicit none

    real(wp),intent(in) :: y
    real(wp),intent(in) :: p
    real(wp),intent(in) :: log_scale !! logarithm of the scale
    real(wp) :: z

    z = exp(p*log(abs(y)) + log_scale)
    if (z < min_positive) z = min_positive
    z = sign(z,y)

    end function inverse_power
!*****************************************************************************************

!*****************************************************************************************
!>
!  Returns an odd exponent within 10 % of `m`, or a multiple of 1/2, if `m` is that close to it.
!  Otherwise 0. A smooth function that changes its sign has an odd `m`, and its inverse an odd `1/m`.

    pure function snap_exponent(m,error,margin) result(snapped)

    implicit none

    real(wp),intent(in) :: m
    real(wp),intent(in) :: error   !! relative error of `m`
    real(wp),intent(in) :: margin  !! `1`, halved on each return to bisection
    real(wp) :: snapped

    real(wp) :: odd,halves

    odd = 2.0_wp*round_even(0.5_wp*(m - 1.0_wp)) + 1.0_wp
    halves = round_even(2.0_wp*m)
    if (abs(m - odd) <= 0.1_wp*margin*odd) then
        snapped = odd
    else if (abs(2.0_wp*m - halves) <= (error + 2.0e-3_wp)*halves) then
        snapped = 0.5_wp*halves
    else
        snapped = 0.0_wp
    end if

    contains

        pure function round_even(x) result(r)
        !! the nearest whole number, with a tie going to the even one, as `nearbyint` in C
        implicit none
        real(wp),intent(in) :: x
        real(wp) :: r
        r = anint(x)
        if (abs(r - x) == 0.5_wp) r = 2.0_wp*anint(0.5_wp*x)
        end function round_even

    end function snap_exponent
!*****************************************************************************************

!*****************************************************************************************
!>
!  Fits `h = 1/m > 1` to `(p^h + q^h)/(1 + q^h) = c`: the power function then passes through both
!  ends of the bracket and the point `b` between them. Returns 0 if no such `h` up to
!  `max_exponent` is found.
!
!  Write the equation as `p**h = c + (c-1)*q**h`. Divide by `q**h` when `q > 1`.
!  The residual `F(h) = a*h - log(s + v*exp(-b*h))` is concave in both cases.
!  Seek its first crossing on the increasing branch. This estimate is used only
!  if it agrees with another step. A near miss at the maximum may also give a fit.

    pure function fit_steep_exponent(p,q,c) result(fit)

    implicit none

    real(wp),intent(in) :: p !! the ordinate at the end on the side of `b`, relative to that of `b`
    real(wp),intent(in) :: q !! the same for the opposite end
    real(wp),intent(in) :: c !! the width of the bracket relative to the distance from `b` to the opposite end
    real(wp) :: fit

    real(wp) :: a,b,s,v,t,u,h,dh,g,d,k,d2,h4
    integer :: i

    fit = 0.0_wp
    if (.not. (p > 1.0_wp .and. q > 0.0_wp .and. c > 1.0_wp .and. &
        is_finite(p) .and. is_finite(q) .and. is_finite(c))) return
    if (q >= p) then
        if (c >= 1.0_wp + p/q) return ! L(h) < 1 + (p/q)**h <= 1 + p/q
    else if (p < 2.0_wp) then
        if (p**int(max_exponent) < c) return ! L(h) <= p**h <= p**max_exponent
    end if

    ! t = exp(-b*h) is at most 1 and is known at h = 1.
    if (q > 1.0_wp) then
        a = log(p/q)
        b = log(q)
        s = c-1.0_wp
        v = c
        t = 1.0_wp/q
    else
        a = log(p)
        b = -log(q)
        s = c
        v = c-1.0_wp
        t = q
    end if
    h = 1.0_wp
    do i = 1, 8
        u = v*t
        if (.not. is_finite(s+u)) return
        d = a + b*(u/(s+u))                   ! F'
        if (d <= 0.0_wp) return
        g = log(s+u) - a*h                    ! -F
        if (i == 1 .and. g <= 0.0_wp) return

        ! Limit Halley's correction to twice Newton's and the next h to four times h.
        k = b*b*(u/(s+u))*(s/(s+u))           ! -F''
        d2 = d*d
        if (d2 == 0.0_wp) return
        dh = g*d/max(d2 - 0.5_wp*g*k, 0.5_wp*d2)
        h4 = 4.0_wp*h
        h = h + dh
        if (h4 < h) h = h4
        if (.not. (h >= 1.0_wp .and. h <= max_exponent)) return
        if (abs(dh) < 0.02_wp*h) then
            fit = h
            return
        end if
        t = exp(-b*h)
    end do

    end function fit_steep_exponent
!*****************************************************************************************

!*****************************************************************************************
!>
!  Called after an interpolation step that is slow, although the bracket does not lag behind. The
!  step is from the bracket `a`, `b0` to the point `b` inside. Returns the exponent `1/m > 1` that
!  makes the function linear at the root, or 1 if it is not certain: the exponents of two such
!  steps must agree within 5 % (less after each return to bisection).

    function steep_root_power(s,xa,ya,xb,yb,xb0,yb0,margin) result(power)

    implicit none

    !GCC$ ATTRIBUTES NOINLINE :: steep_root_power

    type(steep_root_detector),intent(inout) :: s
    real(wp),intent(in) :: xa,ya    !! the retained end of the bracket
    real(wp),intent(in) :: xb,yb    !! the new point
    real(wp),intent(in) :: xb0,yb0  !! the end dropped by this step
    real(wp),intent(in) :: margin   !! `1`, halved on each return to bisection
    real(wp) :: power

    integer,parameter :: max_fits = 12
    real(wp) :: p,q,c,h,error

    power = 1.0_wp
    if (s%fits >= max_fits) return

    c = (xb0 - xa)/(xb - xa)
    if (.not. ((yb0 - ya)/(yb - ya) < 0.97_wp*c)) then ! f does not grow less than linearly from b to b0
        s%c = 0.0_wp
        s%h = 0.0_wp
        return
    end if

    p = yb0/yb
    q = -ya/yb
    if (s%c /= 0.0_wp) then ! Not the first such step. Fast and closing steps between them are skipped.
        s%fits = s%fits + 1
        h = fit_steep_exponent(p,q,c)
        if (h > 0.0_wp) then
            if (s%h == 0.0_wp) s%h = fit_steep_exponent(s%p,s%q,s%c)
            error = abs(h - s%h)
            s%h = h
            if (error <= 0.05_wp*margin*h) then
                power = snap_exponent(h,error/h,margin)
                ! Keep a reproducible fractional exponent when rounding would move it
                ! by more than twice the agreement tolerance.
                if (power == 0.0_wp .or. (error < 0.001_wp*h .and. abs(power-h) > 0.002_wp*h)) power = h
            end if
        else if (s%h == 0.0_wp) then
            ! A failed fit cannot help the next pair. Remember it instead of fitting twice.
            s%h = -1.0_wp
        end if
    else
        s%p = p
        s%q = q
    end if
    s%c = c

    end function steep_root_power
!*****************************************************************************************

!*****************************************************************************************
!>
!  Called for the third step in a row that looks flat and the next ones, from `a` and `b` to `y`.
!  The end dropped by the previous step is `b0`. Returns the exponent `1/m` that makes the function
!  linear at the root, or 1 if it is not certain: the last three exponents must settle within 5 %
!  (less after each return to bisection). Those of a function like `x^3 - c`, which looks flat only
!  from far away, drift.

    function flat_root_power(s,ya,yb,yb0,y,margin) result(power)

    implicit none

    !GCC$ ATTRIBUTES NOINLINE :: flat_root_power

    type(flat_root_detector),intent(inout) :: s
    real(wp),intent(in) :: ya,yb   !! the ends of the bracket
    real(wp),intent(in) :: yb0     !! the end dropped by the previous step
    real(wp),intent(in) :: y       !! the midpoint
    real(wp),intent(in) :: margin  !! `1`, halved on each return to bisection
    real(wp) :: power

    real(wp) :: p,q,h,limit,d1,d2,m,p1,q1,lnp,lnq,estimate

    power = 1.0_wp
    call get_ratios(ya,yb,y,p,q)
    if (.not. (p > q .and. q > 0.0_wp .and. p > 1.0_wp .and. is_finite(p))) return ! Out of range

    if (s%steps == 3) then
        s%h1 = 0.0_wp ! Fitted only if the next two agree
        s%h2 = fit_exponent(log(yb0/yb),log(-ya/yb))
    end if
    lnp = log(p)
    lnq = log(q)
    h = fit_exponent(lnp,lnq)
    limit = 0.05_wp*margin*h
    d2 = abs(h - s%h2)
    if (s%h1 == 0.0_wp .and. d2 <= limit) then
        call get_ratios(s%y1,s%y2,s%y3,p1,q1)
        s%h1 = fit_exponent(log(p1),log(q1))
    end if
    d1 = abs(s%h2 - s%h1)
    s%h1 = s%h2
    s%h2 = h
    ! For a pure power, both differences are just errors of the fit
    if (.not. (d2 <= limit .and. d2 <= d1 + 3.0e-3_wp*h)) then ! Not settled. Also for NaN, if the ratios overflow.
        s%unsettled = s%unsettled + 1
        return
    end if
    if (.not. (h > 0.0_wp .and. h <= max_exponent)) return

    ! Prefer odd or half-integer powers for drifting fits. If three estimates
    ! agree within 0.3%, refine a fractional power before rounding it away. It is
    ! kept if it is more than 1% away: closer estimates may only be biased, as at
    ! a root with different constants on its two sides.
    estimate = merge(h,1.0_wp/h,h > 1.0_wp)
    m = snap_exponent(estimate,d2/h,margin)
    if (m == 0.0_wp) then
        estimate = refine_exponent(lnp,lnq,h)
        if (estimate > 0.0_wp .and. estimate <= max_exponent) power = estimate
        return
    end if
    power = merge(m,1.0_wp/m,h > 1.0_wp)
    if (max(d1,d2) < 0.003_wp*h .and. abs(m-estimate) > 0.01_wp*m) then
        estimate = refine_exponent(lnp,lnq,h)
        if (estimate > 0.0_wp .and. estimate <= max_exponent .and. abs(estimate-power) > 0.01_wp*power) power = estimate
    end if

    contains

        pure subroutine get_ratios(y1,y2,y3,p,q)
        !! ratios of the ends to the midpoint `y3`: `p` for the end on its side, `q` for the opposite one
        implicit none
        real(wp),intent(in)  :: y1,y2,y3
        real(wp),intent(out) :: p,q
        if ((y1 < 0.0_wp) .eqv. (y3 < 0.0_wp)) then
            p = y1/y3
            q = -y2/y3
        else
            p = y2/y3
            q = -y1/y3
        end if
        end subroutine get_ratios

    end function flat_root_power
!*****************************************************************************************

!*****************************************************************************************
!>
!  Solves `p^h - q^h = 2` for `h = 1/m`, which places the root of the power function in the bracket.
!  The product `h*ln(p)` depends only on `r = ln(q)/ln(p)`, so a rational function of r replaces the
!  iterations. Its error is below 0.12 % for `r <= 0.98`. For larger `r`, the root is within 3.5 % of the half
!  width from the midpoint. The error grows there, but the result remains positive and finite.

    pure function fit_exponent(lnp,lnq) result(h)

    implicit none

    real(wp),intent(in) :: lnp,lnq
    real(wp) :: h,r

    r = lnq/lnp
    h = (1.09811_wp + r*(-1.562382_wp + r*(0.553924_wp + r*(-0.09719_wp + r*0.03509_wp)))) / &
        (lnp*(1.0_wp + r*(-1.752531_wp + r*(0.849116_wp + r*(-0.141262_wp + r*0.050565_wp)))))

    end function fit_exponent
!*****************************************************************************************

!*****************************************************************************************
!>
!  Makes the exponent from [[fit_exponent]] more exact, with one step of Halley's method for
!  `ln(2 + q^h) - h*ln(p) = 0`. The step is limited to 10 times that of Newton's method.

    pure function refine_exponent(lnp,lnq,h0) result(h)

    implicit none

    real(wp),intent(in) :: lnp
    real(wp),intent(in) :: lnq
    real(wp),intent(in) :: h0
    real(wp) :: h

    real(wp) :: qh,t,g,d,d2,k

    qh = exp(lnq*h0)
    t = 2.0_wp + qh
    g = log(t) - lnp*h0
    d = lnp*t - lnq*qh ! The first derivative times -t
    d2 = d*d
    k = g*lnq*lnq*qh ! From the second derivative
    if (.not. (k < 0.9_wp*d2)) k = 0.9_wp*d2
    h = h0 + g*t*d/(d2 - k)

    end function refine_exponent
!*****************************************************************************************

!*****************************************************************************************
!>
!  Checks if `x` is within the bracket, ends included. The order of `a` and `b` does not
!  matter. False for NaN.

    pure function is_inside(x,a,b) result(inside)

    implicit none

    real(wp),intent(in) :: x
    real(wp),intent(in) :: a
    real(wp),intent(in) :: b
    logical :: inside

    if (a < b) then
        inside = a <= x .and. x <= b
    else
        inside = b <= x .and. x <= a
    end if

    end function is_inside
!*****************************************************************************************

!*****************************************************************************************
!>
!  Returns true only when `x` is neither infinite nor NaN.

    elemental function is_finite(x) result(finite)

    implicit none

    real(wp),intent(in) :: x
    logical :: finite

    finite = abs(x) <= huge(x)

    end function is_finite
!*****************************************************************************************

!*****************************************************************************************
!>
!  Returns true only when both values have the same non-zero sign. False for NaN.

    pure function same_sign(x,y) result(same)

    implicit none

    real(wp),intent(in) :: x
    real(wp),intent(in) :: y
    logical :: same

    same = (x < 0.0_wp .and. y < 0.0_wp) .or. (x > 0.0_wp .and. y > 0.0_wp)

    end function same_sign
!*****************************************************************************************

!*****************************************************************************************
!>
!  Midpoint without first forming `x1 + x2`, which can overflow for finite endpoints of the
!  same sign.

    pure function safe_midpoint(x1,x2) result(xm)

    implicit none

    real(wp),intent(in) :: x1
    real(wp),intent(in) :: x2
    real(wp) :: xm

    xm = 0.5_wp*x1 + 0.5_wp*x2

    end function safe_midpoint
!*****************************************************************************************

!*****************************************************************************************
!>
!  Given two points with two function evaluations, choose the best one
!  (the one closest to the root).

    pure subroutine choose_best(x1,x2,f1,f2,xbest,fbest)

    implicit none

    real(wp),intent(in) :: x1,x2
    real(wp),intent(in) :: f1,f2
    real(wp),intent(out) :: xbest
    real(wp),intent(out) :: fbest

    if (abs(f1)<abs(f2)) then
        xbest = x1
        fbest = f1
    else
        xbest = x2
        fbest = f2
    end if

    end subroutine choose_best
!*****************************************************************************************

!*****************************************************************************************
    end module rmodab_module
!*****************************************************************************************
