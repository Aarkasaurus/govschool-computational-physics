PROGRAM rk4_runtime_error
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    IMPLICIT NONE
    INTEGER, PARAMETER :: n_cases = 8
    REAL(real64) :: t_end = 420.0D0
    REAL(real64) :: RC_adjusted = 125.0248781337635D0
    REAL(real64) :: q0_adjusted = 344.326433674D-6

    INTEGER, DIMENSION(n_cases) :: n_list
    INTEGER :: i_case, n, i
    REAL(real64) :: h, t, q, k1, k2, k3, k4
    REAL(real64) :: start_time, end_time, elapsed_time, cumulative_runtime
    REAL(real64) :: theoretical_q, point_error
    CHARACTER(LEN=80) :: runtime_file

    n_list = (/10, 20, 30, 50, 100, 200, 400, 800/)

    DO i_case = 1, n_cases
        n = n_list(i_case)
        h = t_end / DBLE(n)
        t = 0.0D0
        q = q0_adjusted
        cumulative_runtime = 0.0D0

        WRITE(runtime_file,'(A,I0,A)') 'RK4Runtime_n', n, '.txt'

        OPEN(20, FILE=runtime_file, STATUS='replace', ACTION='write')
        WRITE(20,'(A20,1X,A20)') 'runtime', 'point_error'

        DO i = 1, n
            CALL cpu_time(start_time)
            k1 = -q/RC_adjusted
            k2 = -(q + 0.5D0*h*k1)/RC_adjusted
            k3 = -(q + 0.5D0*h*k2)/RC_adjusted
            k4 = -(q + h*k3)/RC_adjusted
            q = q + (h/6.0D0) * (k1 + 2.0D0*k2 + 2.0D0*k3 + k4)
            CALL cpu_time(end_time)
            elapsed_time = end_time - start_time
            cumulative_runtime = cumulative_runtime + elapsed_time

            t = t + h
            theoretical_q = q0_adjusted * EXP(-t/RC_adjusted)
            point_error = (q - theoretical_q)**2

            WRITE(20,'(2ES20.10)') cumulative_runtime, point_error
        END DO

        CLOSE(20)
    END DO

    PRINT *, 'Finished generating RK4 runtime-error files.'
END PROGRAM rk4_runtime_error
