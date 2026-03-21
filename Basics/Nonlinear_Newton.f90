program Nonlinear_Newton

implicit none

integer(4) :: n 
real(8) :: x0,y0
real(8) :: det 
real(8),dimension(2) :: Xold,Xnew,F 
real(8),dimension(2,2) :: J

! Newton method to solve for the nonlinear system of equations
! x**2 + y**2 - 4x = 0 
! y**2 + 2x - 2 = 0 
! 
! with initial guess: x0 = 0.5d0, y0 = 1.0d0 

! The inital values 
x0 = 0.5d0 
y0 = 1.0d0 

! Initialize the array Xold 
Xold(1) = x0 
Xold(2) = y0

! The Newton iteration 
do n = 1,4
    ! The function value 
    F(1) = Xold(1)**2 + Xold(2)**2 - 4.0d0*Xold(1)
    F(2) = Xold(2)**2 + 2.0d0*Xold(1) - 2.0d0 

    ! The Jacobian 
    J(1,1) = 2.0d0*Xold(1) - 4.0d0
    J(1,2) = 2.0d0*Xold(2)
    J(2,1) = 2.0d0
    J(2,2) = 2.0d0*Xold(2)

    ! The determinant of J 
    det = J(1,1)*J(2,2) - J(1,2)*J(2,1)

    ! Evaluate Xnew 
    ! Note: use the LAPACK routine DGESV to calculate J^{-1}*F will be faster than calculating J^{-1} directly and applies for the general case
    Xnew(1) = Xold(1) - (J(2,2)*F(1) - J(1,2)*F(2))/det
    Xnew(2) = Xold(2) - (-J(2,1)*F(1) + J(1,1)*F(2))/det

    ! Update the values 
    Xold = Xnew 

    ! Print the result 
    write(*,'(A,i4,A,i4,A,f18.14,A,i4,A,f18.14)') 'Iteration ',n,': x(',n,') = ',Xnew(1),'     y(',n,') = ',Xnew(2)
    
end do ! n-loop 

end program Nonlinear_Newton