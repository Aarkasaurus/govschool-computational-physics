PROGRAM verlet_projectile
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    IMPLICIT NONE

    REAL(real64), PARAMETER :: pi = ACOS(-1.0)
    REAL(real64), PARAMETER :: g  = -9.81_real64

    INTEGER(int32) :: myunit  = 10
    INTEGER(int32) :: n_steps = 1000

    REAL(real64) :: delta_t, t_total, t
    REAL(real64) :: h = 1.00_real64, v_naut = 2.5_real64
    REAL(real64) :: theta = 30.0_real64, theta_rad
    REAL(real64) :: v_xnaut, v_ynaut
    REAL(real64) :: x_old, y_old, x_now, y_now, x_new, y_new

    theta_rad = theta * pi / 180.0_real64

    v_xnaut = v_naut * COS(theta_rad)
    v_ynaut = v_naut * SIN(theta_rad)

    t_total = (v_ynaut + SQRT(v_ynaut**2 + 4.0_real64*4.905_real64*h))/ 9.81_real64
    delta_t = t_total / REAL(n_steps, real64)
    OPEN(myunit, file='verlet_projectile.txt', STATUS='replace', ACTION='WRITE')
    WRITE(myunit,'(3(A15))') 't', 'x', 'y'
    x_old = 0.0_real64
    y_old = 0.0_real64
    WRITE(myunit,'(3(F15.6))') 0.0_real64, x_old, y_old
    x_now = x_old + v_xnaut*delta_t
    y_now = y_old + v_ynaut*delta_t + 0.5_real64*g*delta_t**2
    t = delta_t
    WRITE(myunit,'(3(F15.6))') t, x_now, y_now
    DO WHILE (y_now > -h)
        x_new = 2.0_real64*x_now - x_old           
        y_new = 2.0_real64*y_now - y_old + g*delta_t**2
        t = t + delta_t
        WRITE(myunit,'(3(F15.6))') t, x_new, y_new
        x_old = x_now;  y_old = y_now
        x_now = x_new;  y_now = y_new
    END DO
    CLOSE(myunit)
END PROGRAM verlet_projectile
