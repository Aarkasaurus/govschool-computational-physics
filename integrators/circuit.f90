program main
	USE, INTRINSIC::ISO_FORTRAN_ENV
	IMPLICIT NONE
	REAL(real64) :: q=348.26e-6, RC1=470000*220e-6, h=0.01, t
	Real(real64), allocatable :: A(:,:)
	Integer(int32) :: i, myunit, m
	myunit = 10
	open(unit=myunit, file='circuit.txt', status='replace')
	
	m = int(420.0/h)+1
	allocate(A(m,2))
	
	A(1,1)=0.0
	A(1,2)=q
	
	do i = 1, m-1
		t=i*h
		A(i+1, 1) = t
		A(i+1, 2) = A(i,2)+h*(-A(i,2)/RC1)
	end do
	
	do i = 1, m
        	WRITE(myunit, '(2E15.5)') A(i, 1), A(i, 2)
    	end do
	
end program


