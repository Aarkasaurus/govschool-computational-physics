program main
	USE, INTRINSIC::ISO_FORTRAN_ENV
	IMPLICIT NONE
	REAL(real64) :: q=344.326433674e-6, RC1=125.0248781337635, h=0.0001, t
	REAL(real64) :: k1, k2, k3, k4
	Real(real64), allocatable :: A(:,:)
	Integer(int32) :: i, myunit, m
	myunit = 10
	open(unit=myunit, file='circuitrk4+newRC.txt', status='replace')
	
	m = int(420.0/h)+1
	allocate(A(m,2))
	
	A(1,1)=0.0
	A(1,2)=q
	
	do i = 1, m-1
		t=i*h
		A(i+1, 1) = t
		k1 = -A(i,2)/RC1
		k2 = -(A(i,2) + 0.5*h*k1)/RC1
		k3 = -(A(i,2) + 0.5*h*k2)/RC1
		k4 = -(A(i,2) + h*k3)/RC1
		A(i+1, 2) = A(i,2) + (h/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4)
	end do
	
	do i = 1, m
        	WRITE(myunit, '(2E15.5)') A(i, 1), A(i, 2)
    	end do
	
end program
