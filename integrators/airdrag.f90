PROGRAM verlet_airdrag
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    IMPLICIT NONE

    REAL(real64) :: pi = ACOS(-1.0)
    REAL(real64) :: g  = -9.81_real64

    REAL(real64) :: m      = 0.009_real64
    REAL(real64) :: r_ball = 0.01272_real64
    REAL(real64) :: C_D    = 0.47_real64
    REAL(real64) :: rho    = 1.225_real64
    REAL(real64) :: A, kdrag

    INTEGER(int32) :: myunit  = 10
    INTEGER(int32) :: n_steps = 1000

    REAL(real64) :: delta_t, t_total, t
    REAL(real64) :: h = 1.00_real64, v_naut = 6.73_real64
    REAL(real64) :: theta = 30.0_real64, theta_rad
    REAL(real64) :: v_xnaut, v_ynaut
    REAL(real64) :: v_x, v_y, speed
    REAL(real64) :: F_Dx, F_Dy
    REAL(real64) :: a_x0, a_y0
    REAL(real64) :: a_x, a_y
    REAL(real64) :: x_old, y_old, x_now, y_now, x_new, y_new

    A     = pi * r_ball**2
    kdrag = 0.5_real64 * rho * C_D * A

    theta_rad = theta * pi / 180.0_real64

    v_xnaut = v_naut * COS(theta_rad)
    v_ynaut = v_naut * SIN(theta_rad)

    t_total = (v_ynaut + SQRT(v_ynaut**2 + 4.0_real64*4.905_real64*h)) / 9.81_real64
    delta_t = t_total / REAL(n_steps, real64)

    OPEN(myunit, file='verlet_airdrag.txt', STATUS='replace', ACTION='WRITE')
    WRITE(myunit,'(3(A15))') 't', 'x', 'y'

    x_old = 0.0_real64
    y_old = 0.0_real64
    WRITE(myunit,'(3(F15.6))') 0.0_real64, x_old, y_old

    speed = SQRT(v_xnaut**2 + v_ynaut**2)
    F_Dx  = -kdrag * speed * v_xnaut
    F_Dy  = -kdrag * speed * v_ynaut
    a_x0  = F_Dx / m
    a_y0  = g + F_Dy / m

    x_now = x_old + v_xnaut*delta_t + 0.5_real64*a_x0*delta_t**2
    y_now = y_old + v_ynaut*delta_t + 0.5_real64*a_y0*delta_t**2
    t = delta_t
    WRITE(myunit,'(3(F15.6))') t, x_now, y_now

    DO WHILE (y_now > -h)
        v_x = (x_now - x_old) / delta_t
        v_y = (y_now - y_old) / delta_t
        speed = SQRT(v_x**2 + v_y**2)
        F_Dx  = -kdrag * speed * v_x
        F_Dy  = -kdrag * speed * v_y
        a_x = F_Dx / m
        a_y = g + F_Dy / m
        x_new = 2.0_real64*x_now - x_old + a_x*delta_t**2
        y_new = 2.0_real64*y_now - y_old + a_y*delta_t**2
        t = t + delta_t
        WRITE(myunit,'(3(F15.6))') t, x_new, y_new
        x_old = x_now;  y_old = y_now
        x_now = x_new;  y_now = y_new
    END DO

    CLOSE(myunit)
END PROGRAM verlet_airdrag
