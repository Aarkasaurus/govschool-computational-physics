program main
	USE, INTRINSIC::ISO_FORTRAN_ENV
	IMPLICIT NONE
	REAL(real64), ALLOCATABLE :: data(:,:), sindata(:,:)
	REAL(real64) :: pi, h, y, x, mse
	REAL(real64) :: h_values(10)
	INTEGER(int32) :: i, j, N, M, myunit, ierr
	CHARACTER(len=20) :: a, b

	pi = acos(-1.0)
	M = 1000
	h_values = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 0.1, 0.05, 0.01, 0.001]

	do j = 1, 10
		h = h_values(j)
		N = INT(4.0 * pi / h)

		ALLOCATE(data(0:N, 4), stat=ierr)
		if (ierr /= 0) ERROR STOP 1
		ALLOCATE(sindata(0:M, 2), stat=ierr)
		if (ierr /= 0) ERROR STOP 1

		y = 0.0
		do i = 0, N
			x = i * h
			data(i,1) = x
			data(i,2) = sin(x)
			data(i,3) = y
			data(i,4) = (y - sin(x))**2
			y = y + h * cos(x)
		end do

		do i = 0, M
			sindata(i,1) = i * (4.0 * pi / M)
			sindata(i,2) = sin(sindata(i,1))
		end do

		write(a,'(A,I0,A)') 'data', j, '.txt'
		write(b,'(A,I0,A)') 'sin', j, '.txt'

		myunit = 10
		open(unit=myunit, file=(a), status='replace')
		do i = 0, N
			write(myunit,'(4E15.6)') data(i,1), data(i,2), data(i,3), data(i,4)
		end do
		close(myunit)

		myunit = 11
		open(unit=myunit, file=(b), status='replace')
		do i = 0, M
			write(myunit,'(2E15.6)') sindata(i,1), sindata(i,2)
		end do
		close(myunit)

		mse = sum(data(0:N,4)) / real(N+1)
		write(output_unit,'(A,I0,A,E15.6)') 'h(', j, ') Mean squared error = ', mse

		DEALLOCATE(data, sindata)
	end do

end program
