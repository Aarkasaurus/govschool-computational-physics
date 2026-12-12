program runtime_mse_euler
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    IMPLICIT NONE

    ! --- Parameters (new fitted RC model) ---
    REAL(real64), PARAMETER :: q0 = 344.326433674e-6_real64
    REAL(real64), PARAMETER :: RC1 = 125.0248781337635_real64
    REAL(real64), PARAMETER :: t_final = 420.0_real64
    INTEGER, PARAMETER :: n_h = 5
    REAL(real64) :: h_arr(n_h) = (/0.825_real64, 0.6_real64, 0.35_real64, 0.1_real64, 0.01_real64/)

    ! --- Experimental data (29 points) ---
    INTEGER, PARAMETER :: n_exp = 29
    REAL(real64) :: time_exp(n_exp), voltage_exp(n_exp), q_exp(n_exp)
    REAL(real64), PARAMETER :: capacitance = 220.0e-6_real64

    INTEGER :: i, j, m, myunit, k_next
    REAL(real64) :: h, t, q, q_prev, mse, t0_cpu, t1_cpu
    REAL(real64), ALLOCATABLE :: q_sim_exp(:)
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

    do j = 1, n_h
        h = h_arr(j)
        m = int(t_final/h) + 1
        allocate(q_sim_exp(n_exp))

        write(fname, '(A,I0,A)') 'euler_runtime_mse_h', j, '.txt'
        myunit = 30 + j
        open(unit=myunit, file=trim(fname), status='replace')
        write(myunit,'(A)') '       runtime_s              MSE'

        call cpu_time(t0_cpu)

        ! Initial condition: t=0 is always the first experimental point
        q = q0
        t = 0.0_real64
        k_next = 1

        ! Record crossing at t=0 (k=1)
        q_sim_exp(1) = q
        call compute_mse(q_sim_exp, q_exp, 1, mse)
        call cpu_time(t1_cpu)
        write(myunit,'(2E18.8)') t1_cpu - t0_cpu, mse
        k_next = 2

        do i = 1, m-1
            q_prev = q
            t = i*h
            q = q_prev + h*(-q_prev/RC1)

            ! Check if we've crossed (or hit) the next experimental time point(s)
            do while (k_next <= n_exp .and. t >= time_exp(k_next))
                ! linear interpolation between (t-h, q_prev) and (t, q)
                if (t == (t-h)) then
                    q_sim_exp(k_next) = q
                else
                    q_sim_exp(k_next) = q_prev + (q - q_prev) * &
                        (time_exp(k_next) - (t-h)) / h
                end if
                call compute_mse(q_sim_exp, q_exp, k_next, mse)
                call cpu_time(t1_cpu)
                write(myunit,'(2E18.8)') t1_cpu - t0_cpu, mse
                k_next = k_next + 1
            end do
        end do

        close(myunit)
        deallocate(q_sim_exp)
    end do

contains

    subroutine compute_mse(sim, exp_data, n, mse)
        REAL(real64), INTENT(IN) :: sim(:), exp_data(:)
        INTEGER, INTENT(IN) :: n
        REAL(real64), INTENT(OUT) :: mse
        INTEGER :: ii
        mse = 0.0_real64
        do ii = 1, n
            mse = mse + (sim(ii) - exp_data(ii))**2
        end do
        mse = mse / real(n, real64)
    end subroutine compute_mse

end program runtime_mse_euler
