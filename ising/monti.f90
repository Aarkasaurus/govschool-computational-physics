program monti
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    IMPLICIT NONE
    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: L = 100
    integer, parameter :: N = L * L * L
    integer, parameter :: nT = 50
    integer, parameter :: n_eq_sweeps = 200
    integer, parameter :: n_meas_sweeps = 800
    real(dp), parameter :: coupling = 1.0_dp
    real(dp), parameter :: Tmin = 2.0_dp
    real(dp), parameter :: Tmax = 7.0_dp
    integer :: spin(L, L, L)
    integer :: it, sweep, attempt, measure_count
    integer :: i, j, k, ip, im, jp, jm, kp, km
    integer :: oldspin, neighbor_sum, Mtot
    real(dp) :: T, E, dE, E_sum, E2_sum, M_sum, Mabs_sum
    real(dp) :: E_avg, E2_avg, M_avg, Mabs_avg, Cv
    real(dp) :: r1, r2, r3
    integer :: seed_size, clock_val, si, myunit=10
    integer, allocatable :: seed_array(:)
    call random_seed(size=seed_size)
    allocate(seed_array(seed_size))
    call system_clock(count=clock_val)
    do si = 1, seed_size
        seed_array(si) = clock_val + 37 * (si - 1)
    end do
    call random_seed(put=seed_array)
    deallocate(seed_array)
    do i = 1, L
        do j = 1, L
            do k = 1, L
                spin(i, j, k) = 1
            end do
        end do
    end do
    E = 0.0_dp
    do i = 1, L
        ip = mod(i, L) + 1
        do j = 1, L
            jp = mod(j, L) + 1
            do k = 1, L
                kp = mod(k, L) + 1
                E = E - coupling * real(spin(i,j,k) * (spin(ip,j,k) + spin(i,jp,k) + spin(i,j,kp)), dp)
            end do
        end do
    end do
    Mtot = sum(spin)
    open(myunit, file='monti.txt', status='replace', action='write')
    write(10, '(5A20)') 'T', 'E_per_spin', 'M_signed', 'M_abs', 'Cv_per_spin'
    do it = 1, nT
        T = Tmin + (Tmax - Tmin) * real(it - 1, dp) / real(nT - 1, dp)
        do sweep = 1, n_eq_sweeps
            do attempt = 1, N
                call random_number(r1)
                call random_number(r2)
                call random_number(r3)
                i = int(r1 * L) + 1
                j = int(r2 * L) + 1
                k = int(r3 * L) + 1
                ip = mod(i, L) + 1
                im = mod(i + L - 2, L) + 1
                jp = mod(j, L) + 1
                jm = mod(j + L - 2, L) + 1
                kp = mod(k, L) + 1
                km = mod(k + L - 2, L) + 1
                oldspin = spin(i, j, k)
                neighbor_sum = spin(ip,j,k) + spin(im,j,k) + &
                               spin(i,jp,k) + spin(i,jm,k) + &
                               spin(i,j,kp) + spin(i,j,km)
                dE = 2.0_dp * coupling * real(oldspin * neighbor_sum, dp)
                if (dE <= 0.0_dp) then
                    spin(i, j, k) = -oldspin
                    E = E + dE
                    Mtot = Mtot - 2 * oldspin
                else
                    call random_number(r1)
                    if (r1 < exp(-dE / T)) then
                        spin(i, j, k) = -oldspin
                        E = E + dE
                        Mtot = Mtot - 2 * oldspin
                    end if
                end if
            end do
        end do
        E_sum = 0.0_dp
        E2_sum = 0.0_dp
        M_sum = 0.0_dp
        Mabs_sum = 0.0_dp
        measure_count = 0
        do sweep = 1, n_meas_sweeps
            do attempt = 1, N
                call random_number(r1)
                call random_number(r2)
                call random_number(r3)
                i = int(r1 * L) + 1
                j = int(r2 * L) + 1
                k = int(r3 * L) + 1
                ip = mod(i, L) + 1
                im = mod(i + L - 2, L) + 1
                jp = mod(j, L) + 1
                jm = mod(j + L - 2, L) + 1
                kp = mod(k, L) + 1
                km = mod(k + L - 2, L) + 1
                oldspin = spin(i, j, k)
                neighbor_sum = spin(ip,j,k) + spin(im,j,k) + &
                               spin(i,jp,k) + spin(i,jm,k) + &
                               spin(i,j,kp) + spin(i,j,km)
                dE = 2.0_dp * coupling * real(oldspin * neighbor_sum, dp)
                if (dE <= 0.0_dp) then
                    spin(i, j, k) = -oldspin
                    E = E + dE
                    Mtot = Mtot - 2 * oldspin
                else
                    call random_number(r1)
                    if (r1 < exp(-dE / T)) then
                        spin(i, j, k) = -oldspin
                        E = E + dE
                        Mtot = Mtot - 2 * oldspin
                    end if
                end if
            end do
            E_sum = E_sum + E
            E2_sum = E2_sum + E * E
            M_sum = M_sum + real(Mtot, dp) / real(N, dp)
            Mabs_sum = Mabs_sum + abs(real(Mtot, dp)) / real(N, dp)
            measure_count = measure_count + 1
        end do
        E_avg = E_sum / real(measure_count, dp)
        E2_avg = E2_sum / real(measure_count, dp)
        M_avg = M_sum / real(measure_count, dp)
        Mabs_avg = Mabs_sum / real(measure_count, dp)
        Cv = (E2_avg - E_avg * E_avg) / (real(N, dp) * T * T)
        write(10, '(5F20.8)') T, E_avg / real(N, dp), M_avg, Mabs_avg, Cv
    end do
    close(myunit)
end program monti
