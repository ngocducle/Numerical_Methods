! Evaluate the square root using the Heron rule
program square_root_Heron

implicit none 

integer(8) :: n 
real(8) :: c
real(8) :: x0,xold,xnew
real(8) :: tol,epsilon 

! The number to take square root 
c = 10.0d0 
write(*,'(A,f16.12)') 'The number to take square root c = ',c

! Tolerance
tol = 1e-10
write(*,'(A,f16.12)') 'Tolerance tol = ',tol 

! Initial guess 
n = 0
x0 = 2.0
write(*,'(A,f16.12)') 'Initial guess x0 = ',x0

! Initialize epsilon = 1 
epsilon = 1.0d0 

! Start the iteration 
xold = x0 
n = 0 

! The main loop 
do while (epsilon > tol)

   ! Heron formula
   xnew = (xold + c/xold)/2 

   ! Error
   epsilon = abs(xnew-xold)

   ! Update the results 
   n = n+1 
   xold = xnew 

   ! Print the result 
   write(*,'(A,i4,A,i4,A,f16.12,A,f16.12)') 'Iteration ',n,': x(',n,') = ',xnew,'     epsilon = ',epsilon

end do 

! Print the final result 
write(*,'(A,f16.12)') 'Final result = ',xnew

print*,'# normal exit'

end program square_root_Heron 
