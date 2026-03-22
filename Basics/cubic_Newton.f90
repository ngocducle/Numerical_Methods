program cubic_Newton 

implicit none 

integer(4) :: n 
real(8) :: a,b,c,d 
real(8) :: x0,xold,xnew  
real(8) :: epsilon,tol 

! Newton method to solve for the cubic equation 
! ax^3 + bx^2 + cx + d = 0 

! The initial guess 
x0 = 2.0d0 

! The coefficients 
a = 1.0d0 
b = 0.0d0 
c = -2.0d0 
d = -5.0d0 

write(*,'(A)') 'The coefficients are:' 
write(*,'(A,f16.12)') 'a = ',a 
write(*,'(A,f16.12)') 'b = ',b 
write(*,'(A,f16.12)') 'c = ',c 
write(*,'(A,f16.12)') 'd = ',d 

write(*,'(A,f16.12)') 'The initial guess is: x0 = ',x0

! Tolerance 
tol = 1.0e-10 

! Start the iteration 
xold = x0
epsilon = 1.0d0  
n = 0 

do while (epsilon > tol)
    ! Index of x 
    n = n + 1 

    ! Newton formula 
    xnew = xold - (a*xold**3+b*xold**2+c*xold+d)/(3.0d0*a*xold**2+2.0d0*b*xold+c)

    ! The error 
    epsilon = abs(xnew-xold)

    ! Update the results 
    xold = xnew 

    ! Print the result 
    write(*,'(A,i4,A,i4,A,f16.12,A,f16.12)') 'Iteration ',n,': x(',n,') = ',xnew,'     epsilon = ',epsilon
end do ! WHILE-loop 

! Print the final result 
write(*,'(A,f16.12)') 'The solution is x = ',xnew

print*,'# normal exit' 

end program cubic_Newton  