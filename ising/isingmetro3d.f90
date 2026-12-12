program ising_metropolis_3d
    use, intrinsic :: iso_fortran_env
    implicit none
    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: L = 30
    integer, parameter :: N = L * L * L
    integer, parameter :: nT = 1000
    integer, parameter :: n_eq_sweeps = 600
    integer, parameter :: n_meas_sweeps = 2500
    real(dp), parameter :: TC_NICKEL = 627.0_dp
    real(dp), parameter :: TC_3D_ISING = 4.51153_dp
    real(dp), parameter :: J_OVER_KB = TC_NICKEL / TC_3D_ISING
    real(dp), parameter :: Tmin = 350.0_dp
    real(dp), parameter :: Tmax = 850.0_dp
    real(dp) :: res_T(nT), res_E(nT), res_Ms(nT), res_Ma(nT), res_Cv(nT)
    integer :: it, file_unit
    !$OMP PARALLEL DO PRIVATE(it) SCHEDULE(dynamic)
    do it = 1, nT
        block
            integer :: spin(L, L, L)
            integer :: sweep, attempt, measure_count
            integer :: i, j, k, ip, im, jp, jm, kp, km
            integer :: oldspin, neighbor_sum, Mtot
            real(dp) :: T_phys, T_dim, E, dE, E_sum, E2_sum, M_sum, Mabs_sum
            real(dp) :: E_avg, E2_avg, M_avg, Mabs_avg, Cv
            real(dp) :: e_per_spin, r1
            integer :: seed_size
            integer, allocatable :: seed_array(:)
            T_phys = Tmin + (Tmax - Tmin) * real(it - 1, dp) / real(nT - 1, dp)
            T_dim = T_phys / J_OVER_KB
            call random_seed(size=seed_size)
            allocate(seed_array(seed_size))
            seed_array = it * 1337 + 42
            call random_seed(put=seed_array)
            deallocate(seed_array)
            spin = 1
            Mtot = N
            E = 0.0_dp
            do k = 1, L
                kp = merge(1, k + 1, k == L)
                do j = 1, L
                    jp = merge(1, j + 1, j == L)
                    do i = 1, L
                        ip = merge(1, i + 1, i == L)
                        E = E - real(spin(i,j,k) * (spin(ip,j,k) + spin(i,jp,k) + spin(i,j,kp)), dp)
                    end do
                end do
            end do
            do sweep = 1, n_eq_sweeps
                do k = 1, L
                    kp = merge(1, k + 1, k == L)
                    km = merge(L, k - 1, k == 1)
                    do j = 1, L
                        jp = merge(1, j + 1, j == L)
                        jm = merge(L, j - 1, j == 1)
                        do i = 1, L
                            ip = merge(1, i + 1, i == L)
                            im = merge(L, i - 1, i == 1)
                            oldspin = spin(i, j, k)
                            neighbor_sum = spin(ip,j,k) + spin(im,j,k) + &
                                           spin(i,jp,k) + spin(i,jm,k) + &
                                           spin(i,j,kp) + spin(i,j,km)
                            dE = 2.0_dp * real(oldspin * neighbor_sum, dp)
                            if (dE <= 0.0_dp) then
                                spin(i, j, k) = -oldspin
                                E = E + dE
                                Mtot = Mtot - 2 * oldspin
                            else
                                call random_number(r1)
                                if (r1 < exp(-dE / T_dim)) then
                                    spin(i, j, k) = -oldspin
                                    E = E + dE
                                    Mtot = Mtot - 2 * oldspin
                                end if
                            end if
                        end do
                    end do
                end do
            end do
            E_sum = 0.0_dp; E2_sum = 0.0_dp
            M_sum = 0.0_dp; Mabs_sum = 0.0_dp
            measure_count = 0
            do sweep = 1, n_meas_sweeps
                do k = 1, L
                    kp = merge(1, k + 1, k == L)
                    km = merge(L, k - 1, k == 1)
                    do j = 1, L
                        jp = merge(1, j + 1, j == L)
                        jm = merge(L, j - 1, j == 1)
                        do i = 1, L
                            ip = merge(1, i + 1, i == L)
                            im = merge(L, i - 1, i == 1)
                            oldspin = spin(i, j, k)
                            neighbor_sum = spin(ip,j,k) + spin(im,j,k) + &
                                           spin(i,jp,k) + spin(i,jm,k) + &
                                           spin(i,j,kp) + spin(i,j,km)
                            dE = 2.0_dp * real(oldspin * neighbor_sum, dp)
                            if (dE <= 0.0_dp) then
                                spin(i, j, k) = -oldspin
                                E = E + dE
                                Mtot = Mtot - 2 * oldspin
                            else
                                call random_number(r1)
                                if (r1 < exp(-dE / T_dim)) then
                                    spin(i, j, k) = -oldspin
                                    E = E + dE
                                    Mtot = Mtot - 2 * oldspin
                                end if
                            end if
                        end do
                    end do
                end do
                e_per_spin = E / real(N, dp)
                E_sum = E_sum + e_per_spin
                E2_sum = E2_sum + (e_per_spin * e_per_spin)
                M_sum = M_sum + real(Mtot, dp) / real(N, dp)
                Mabs_sum = Mabs_sum + abs(real(Mtot, dp)) / real(N, dp)
                measure_count = measure_count + 1
            end do
            E_avg = E_sum / real(measure_count, dp)
            E2_avg = E2_sum / real(measure_count, dp)
            M_avg = M_sum / real(measure_count, dp)
            Mabs_avg = Mabs_sum / real(measure_count, dp)
            Cv = real(N, dp) * (E2_avg - (E_avg * E_avg)) / (T_dim * T_dim)
            res_T(it)  = T_phys
            res_E(it)  = E_avg
            res_Ms(it) = M_avg
            res_Ma(it) = Mabs_avg
            res_Cv(it) = Cv
        end block
    end do
    !$OMP END PARALLEL DO
    open(newunit=file_unit, file="ising_results.txt", status="replace")
    write(file_unit, '(A)') "Temperature Energy Magnetization AbsMagnetization SpecificHeat"
    do it = 1, nT
        write(file_unit, '(5F14.5)') res_T(it), res_E(it), res_Ms(it), res_Ma(it), res_Cv(it)
    end do
    close(file_unit)
    write(*, '(A)') "Simulation finished successfully. Records saved to 'ising_results.txt'."
end program ising_metropolis_3d
