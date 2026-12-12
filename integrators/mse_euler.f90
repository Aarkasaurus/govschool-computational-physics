program mse_euler
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    IMPLICIT NONE

    ! --- Parameters (new fitted RC model) ---
    REAL(real64), PARAMETER :: q0 = 344.326433674e-6_real64
    REAL(real64), PARAMETER :: RC1 = 125.0248781337635_real64
    REAL(real64), PARAMETER :: t_final = 420.0_real64
    INTEGER, PARAMETER :: n_h = 4
    REAL(real64) :: h_arr(n_h) = (/0.01_real64, 0.1_real64, 0.25_real64, 0.6_real64/)

    ! --- Experimental data (29 points) ---
    INTEGER, PARAMETER :: n_exp = 29
    REAL(real64) :: time_exp(n_exp), voltage_exp(n_exp), q_exp(n_exp)
    REAL(real64), PARAMETER :: capacitance = 220.0e-6_real64

    INTEGER :: i, j, m, myunit
    REAL(real64) :: h, mse
    REAL(real64), ALLOCATABLE :: A(:,:)
    REAL(real64), ALLOCATABLE :: q_interp(:)
    CHARACTER(len=64) :: fname

    ! --- Fill experimental data ---
    time_exp = (/0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0, 105.0, 120.0, 135.0, &
                  150.0, 165.0, 180.0, 195.0, 210.0, 225.0, 240.0, 255.0, 270.0, &
                  285.0, 300.0, 315.0, 330.0, 345.0, 360.0, 375.0, 390.0, 405.0, 420.0/)

    voltage_exp = (/1.583, 1.402, 1.238, 1.098, 0.971, 0.859, 0.762, 0.675, 0.597, &
                     0.525, 0.470, 0.416, 0.369, 0.325, 0.289, 0.257, 0.228, 0.203, &
                     0.180, 0.160, 0.142, 0.126, 0.112, 0.100, 0.088, 0.078, 0.069, &
                     0.062, 0.055/)

    q_exp = voltage_exp * capacitance

    ! --- Summary file ---
    open(unit=20, file='mse_summary_euler.txt', status='replace')
    write(20,'(A)') '   h        MSE_Euler'

    do j = 1, n_h
        h = h_arr(j)
        m = int(t_final/h) + 1
        allocate(A(m,2))
        allocate(q_interp(n_exp))

        ! ===== Euler =====
        A(1,1) = 0.0_real64
        A(1,2) = q0
        do i = 1, m-1
            A(i+1,1) = i*h
            A(i+1,2) = A(i,2) + h*(-A(i,2)/RC1)
        end do

        call interpolate(A, m, time_exp, n_exp, q_interp)
        call compute_mse(q_interp, q_exp, n_exp, mse)

        write(fname, '(A,I0,A)') 'euler_h', j, '.txt'
        myunit = 30 + j
        open(unit=myunit, file=trim(fname), status='replace')
        write(myunit,'(A)') '   time_s         q_sim          q_exp'
        do i = 1, n_exp
            write(myunit,'(3E15.6)') time_exp(i), q_interp(i), q_exp(i)
        end do
        close(myunit)

        write(20,'(F8.4,E18.8)') h, mse

        deallocate(A)
        deallocate(q_interp)
    end do

    close(20)

contains

    ! Linear interpolation of A(:,2) at query points t_query, using A(:,1) as the grid
    subroutine interpolate(A, m, t_query, n, q_out)
        REAL(real64), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: m, n
        REAL(real64), INTENT(IN) :: t_query(n)
        REAL(real64), INTENT(OUT) :: q_out(n)
        INTEGER :: ii, k, lo, hi
        REAL(real64) :: t0, t1, q0v, q1v, frac

        do ii = 1, n
            k = int(t_query(ii)/(A(2,1)-A(1,1))) + 1
            if (k < 1) k = 1
            if (k >= m) k = m - 1
            lo = k
            hi = k + 1
            t0 = A(lo,1)
            t1 = A(hi,1)
            q0v = A(lo,2)
            q1v = A(hi,2)
            if (t1 == t0) then
                q_out(ii) = q0v
            else
                frac = (t_query(ii) - t0) / (t1 - t0)
                q_out(ii) = q0v + frac*(q1v - q0v)
            end if
        end do
    end subroutine interpolate

    subroutine compute_mse(sim, exp_data, n, mse)
        REAL(real64), INTENT(IN) :: sim(n), exp_data(n)
        INTEGER, INTENT(IN) :: n
        REAL(real64), INTENT(OUT) :: mse
        INTEGER :: ii
        mse = 0.0_real64
        do ii = 1, n
            mse = mse + (sim(ii) - exp_data(ii))**2
        end do
        mse = mse / real(n, real64)
    end subroutine compute_mse

end program mse_euler
