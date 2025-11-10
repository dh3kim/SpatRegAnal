MODULE DataPaths
IMPLICIT none
CHARACTER(100)::                 saepath = "./"
CHARACTER(100)::                 country = "Malawi\"
CHARACTER(200)::                 yx_input, wt_input, eig_input
CHARACTER(200)::                 input
END MODULE DataPaths

MODULE DataParameters
USE LA_PRECISION, ONLY:          WP => SP
USE F95_LAPACK, ONLY:            LA_POSV, LA_SYSV
USE F77_LAPACK, ONLY:            LA_GETRF
IMPLICIT none
INTEGER, PARAMETER ::            nobs = 49  ! Number of polygons in dataset
INTEGER, DIMENSION(nobs) ::      id

INTEGER, PARAMETER ::            n_neighbors = 8 ! Maximum number of neighbors
INTEGER ::                       weight_index(n_neighbors,nobs)
REAL, DIMENSION(nobs) ::         eigs

REAL, DIMENSION(nobs) ::         Y, WY
REAL, DIMENSION(nobs) ::         YTilde, etilde
REAL, DIMENSION(nobs,nobs) ::    W, ITilde

INTEGER, PARAMETER ::            KVars = 3   ! number of explanatory vars
REAL, DIMENSION(nobs,KVars) ::   X, WX, XTilde
REAL(wp), DIMENSION(KVars) ::        XTY
REAL(wp), DIMENSION(KVars,KVars) ::  XTX, identity_beta
REAL, DIMENSION(KVars) ::        beta
REAL, DIMENSION(KVars,KVars) ::  var_beta
REAL ::                          sigma_sq, rho
!REAL ::                          logdet
!REAL ::                          constants, likelihood
!REAL ::                          rho_max, rho_limit
!REAL ::                          likelihood_OLS, maxlikelihood
!REAL ::                          step1, step2, step

INTEGER, PARAMETER ::            n_moments = 3
INTEGER, PARAMETER ::            n_param = 2
REAL, DIMENSION(nobs) ::         e, We, WWe
REAL ::                          trWTW
INTEGER ::                       num_neighbor
REAL, DIMENSION(n_moments, n_moments)  ::    Gn
REAL, DIMENSION(n_moments)    ::         small_gn
REAL, DIMENSION(n_param) :: delta, delta0
!REAL ::                          SSE, newSSE
REAL, DIMENSION(n_param) ::   ddelta
REAL, DIMENSION(n_moments) :: Error, SE
REAL, DIMENSION(n_param) ::  g
REAL(wp), DIMENSION(n_param, n_param) :: H
REAL(wp), DIMENSION(n_param, n_param) :: Hinverse
REAL(wp), DIMENSION(n_param, n_param) :: identity_H
END MODULE DataParameters

PROGRAM GMM
USE DataPaths
USE DataParameters
IMPLICIT none
INTEGER ::                                 i, ios, j
INTEGER ::                                 iter
INTEGER, ALLOCATABLE, DIMENSION(:) ::      iwt
REAL ::                                    SSE, newSSE

!**********************************************************
! This version assumes a SYMMETRIC BINARY weight matrix   *
! It is easily edited for a row-standardized version of   *
! such a weight matrix.                                   *
!                                                         *
! The key to the coding below is the iwt vector. This is  *
! a vector of indices, such that for each observation i,  *
! iwt holds the indices of all neighbors j whose spatial  *
! weights are non-zero. There are at most n_neighbors of  *
! of these, as caculated in the weight matrix program.    *
! The number of neighbors varies depending on i, and in   *
! the weight matrix data for i (the i-th column of the    *
! weight_index matrix) positive indices are associated    *
! with actual neighbors and the remainder of the column   *
! is padded with zeroes. This is why we use the COUNT()   *
! and PACK() commands below, to isolate actual neighbors. *
!                                                         *
! We do not require i to have any neighbors at all.       *
!**********************************************************

!yx_input = adjustl(trim(saepath))//&
!        adjustl(trim(country))//&
!        "Spatial\"//"Rural_YXData.raw"
!wt_input = adjustl(trim(saepath))//&
!        adjustl(trim(country))//&
!        "Spatial\"//"Rural_Weights.raw"
!eig_input = adjustl(trim(saepath))//&
!        adjustl(trim(country))//&
!        "Spatial\"//"Rural_Eigenvalues.raw"

input = adjustl(trim(saepath))//"Crime_anselin.raw"
eig_input = adjustl(trim(saepath))//"Wmatrix_anselin.raw"

! Note that X is read in row-by-row, which is not efficient
OPEN (Unit = 8, File = input, ACTION="READ")
DO i = 1, nobs
READ (Unit = 8, Fmt = *, IOSTAT=ios)  Y(i), X(i,:)
                                      
ENDDO
CLOSE (Unit = 8)
print *, "IO status for Y, X data is ",ios

OPEN(Unit = 8, File=eig_input, ACTION="READ")
DO i = 1, nobs
READ(Unit = 8, Fmt = *, IOSTAT=ios) W(i,:)
END DO
CLOSE(Unit = 8)
print *, "IO status for weight matrix is", ios

! I include the id variable here for safety's sake in case
!  the data have somehow gotten out of order
!OPEN (Unit = 8, File = wt_input, ACTION="READ")
!DO i = 1, nobs
! READ (Unit = 8, Fmt = *, IOSTAT=ios) id(i), weight_index(:,i)
!ENDDO
!CLOSE (Unit = 8)
!print *, "IO status for weight data is ",ios

!OPEN (Unit = 8, File = eig_input, ACTION="READ")
!READ (Unit = 8, Fmt = *, IOSTAT=ios) eigs
!CLOSE (Unit = 8)
!print *, "IO status for eigenvalues is ",ios


call setup

!*****************************************************************
! Get OLS  results                      *
!*****************************************************************
call ols

!*****************************************************************
! Get GM estimators of rho and sigma_sq
!*****************************************************************

! Calculate weight matrix W as well as WY and WX.

!W = 0.0; We = 0.0 ; WWe = 0.0 ; trWTW = 0.0

!do i = 1, nobs

! num_neighbor =  COUNT(weight_index(:,i) > 0 )
! if ( num_neighbor > 0 ) then
!  allocate ( iwt( num_neighbor ) )
!  iwt = PACK(weight_index(:,i), weight_index(:,i) > 0)

!  W(iwt,i) = 1.0         ! exploit symmetry of weights
!  WY(i) = sum( Y(iwt) )  ! exploit binary nature of weights
!  do j = 1,KVars
!   WX(i,j) = sum( X(iwt,j) )
!  end do
 
!  We(i) = sum ( e(iwt) )
!  WWe(i) = sum (We(iwt) ) 
  
  ! trace(WTW) when a symmetrix binary weight matrix
!  trWTW = trWTW + num_neighbor 

!  deallocate (iwt)
! end if
!end do

WY = matmul(W, Y)
WX = matmul(W, X)
We = matmul(W, e)
WWe = matmul(W, We)
trWTW = 0.0
do i = 1, nobs
  do j = 1, nobs
    trWTW = trWTW + W(i,j)**2.0
  end do
end do

! Elements of samples moments
Gn = 0.0
Gn(1,1) = (2.0/real(nobs))*dot_product(e, We) 
Gn(1,2) = -(1.0/real(nobs))*dot_product(We, We)
Gn(1,3) = 1.0
Gn(2,1) = (2.0/real(nobs))*dot_product(We, WWe)
Gn(2,2) = -(1.0/real(nobs))*dot_product(WWe, WWe)
! calculate trace(WTW)
Gn(2,3) = (1.0/real(nobs))*trWTW
Gn(3,1) = (1.0/real(nobs))*(dot_product(e, WWe) + dot_product(We, We))
Gn(3,2) = -(1.0/real(nobs))*dot_product(We, WWe)

print *, "Gn is"
do i = 1, 3
  print *, Gn(i, :)
end do

small_gn = 0.0
small_gn(1) = (1.0/real(nobs))*dot_product(e, e)
small_gn(2) = (1.0/real(nobs))*dot_product(We, We)
small_gn(3) = (1.0/real(nobs))*dot_product(e, We)
print *, "gn is"
do i = 1,3 
 print *, small_gn(i)
end do

! initial guesses
delta(1) = 0.1
delta(2) = sigma_sq

delta0 = delta

 call SSEfunc(SSE)

iter = 12 

DO i = 1, iter
  print *, 'iteration', i
  call direction 

   delta0 = delta + ddelta
   call SSEfunc(newSSE)
   if (newSSE.lt.SSE) then
     delta = delta + ddelta
     print *, 'newSSE = ', newSSE 
     SSE = newSSE
   else
     print *, 'adjusting step length'
     call step(SSE, newSSE)
     delta = delta + ddelta
     SSE = newSSE
   endif

END DO
!***************************************************************
! Get GLS
!**************************************************************
rho = delta(1)
print *, 'GM estimator of rho', rho
print *, 'GM estimator of sigma_sq', delta(2)
call gls
 
END PROGRAM GMM

SUBROUTINE SETUP
USE DataParameters
IMPLICIT none
INTEGER ::          i

! Add a ones column to the X matrix and create an identity matrix
!  to be used in finding the variance of beta
!X(:,1) = 1.0

identity_H = 0.0_wp
do i = 1, n_param
  identity_H(i,i) = 1.0_wp
end do

identity_beta = 0.0_wp
do i = 1, KVars
 identity_beta(i,i) = 1.0_wp
enddo

! Create constants to aid in comparing log-likelihood values
!constants = -(real(nobs)/2.0)* log(2.0*3.1415927) - real(nobs)/2.0

RETURN
END SUBROUTINE SETUP

SUBROUTINE OLS
USE DataParameters
IMPLICIT none
INTEGER::          i, j
!*****************************************************************
! Solve for OLS estimator of beta, using the LU decomposition of
! X'X and right-hand side vector X'Y. Make use of the columns of
! the X matrix and dot-products for efficiency.
!*****************************************************************
  do i = 1, KVars
    do j = 1, KVars
      XTX(i,j) = dot_product(X(:,i),X(:,j))
    enddo
    XTY(i) = dot_product(X(:,i),Y)
  enddo

  call la_posv(XTX,XTY)
  beta = XTY
  print *, "OLS estimators for beta is", beta
  
  e = Y - matmul(X, beta)
  sigma_sq = dot_product(e, e)/real(nobs)
  print *, "OLS sigma squared is ", sigma_sq

 ! likelihood_OLS = constants - (real(nobs)/2.0)*log(sigma_sq)
RETURN
END SUBROUTINE OLS

SUBROUTINE SSEfunc(SSE)
USE DataParameters 
IMPLICIT none
INTEGER ::  i
REAL, INTENT(OUT) ::     SSE

 do i = 1, n_moments 
    Error(i) =Gn(i,1)*delta0(1) + Gn(i,2)*delta0(1)**2.0 +&
                          Gn(i,3)*delta0(2)-small_gn(i)
    print *, "Error", i, "is", Error(i)
    SE(i) = Error(i)**2.0
 end do

 SSE = sum(SE)
 print *, "sse is", SSE

RETURN
END SUBROUTINE SSEfunc

SUBROUTINE direction 
USE DataParameters
IMPLICIT none
INTEGER ::  i

 ! gradient g
   g = 0.0
   do i = 1, n_moments 
     g(1) = g(1) + 2.0*Error(i)*(Gn(i,1)+2.0*delta0(1)*Gn(i,2))
     print *, "g(1)",i," is", g(1)
     g(2) = g(2) + 2.0*Error(i)*Gn(i,3)
     print *, "g(2)", i, "is", g(2)
   
   end do
   print *, "gradient is", g(1), g(2)
   g(1) = 0.0
   g(1) = 2.0*Error(1)*(Gn(1,1)+2.0*delta0(1)*Gn(1,2)) &
           + 2.0*Error(2)*(Gn(2,1)+2.0*delta0(1)*Gn(2,2)) &
           + 2.0*Error(3)*(Gn(3,1)+2.0*delta0(1)*Gn(3,2))
   print *, "new g(1) is", g(1)
   g(2) = 0.0
   g(2) = 2.0*Error(1)*Gn(1,3) + 2.0*Error(2)*Gn(2,3) &
             + 2.0*Error(3)*Gn(3,3)
   print *, "new g(2) is", g(2)

 ! hessian H
   H = 0.0
   do i = 1, n_moments 
     H(1,1) = H(1,1) + 2.0*(Gn(i,1)+2.0*delta0(1)*Gn(i,2))**2.0 &
                 + 4.0*Error(i)*Gn(i,2)
     H(1,2) = H(1,2) + 2.0*(Gn(i,1)+2.0*delta0(1)*Gn(i,2))*Gn(i,3)
     H(2,1) = H(2,1) + 2.0*(Gn(i,1)+2.0*delta0(1)*Gn(i,2))*Gn(i,3)
     H(2,2) = H(2,2) + 2.0*Gn(i,3)**2.0
   end do
  
   print *, "hessian is"
  do i = 1, 2
   print *, H(i,:)
  end do

  Hinverse = identity_H
  call la_sysv(H, Hinverse)

  ddelta =-matmul(Hinverse, g)

END SUBROUTINE direction 

SUBROUTINE step(SSE, newSSE)
USE DataParameters
IMPLICIT none
REAL, INTENT(IN)    :: SSE
REAL, INTENT(INOUT) :: newSSE

DO WHILE(newSSE < SSE-1d-8)
   print *, 'SSE and last newSSE', SSE, newSSE

   ddelta = 0.8d0*ddelta
   delta0 = delta + ddelta
   call SSEfunc(newSSE)
END DO

RETURN
END SUBROUTINE step

SUBROUTINE GLS
USE DataParameters
IMPLICIT none
INTEGER::          i, j
REAL(wp), DIMENSION(KVars,KVars):: XX
!*****************************************************************
! Solve for GLS estimator of beta, using final rho value
!*****************************************************************

YTilde = Y - rho*WY
XTilde = X - rho*WX

  do i = 1, KVars
    do j = 1, KVars
      XTX(i,j) = dot_product(XTilde(:,i),XTilde(:,j))
    enddo
    XTY(i) = dot_product(XTilde(:,i),YTilde)
  enddo

  XX = XTX

  call la_posv(XTX,XTY)
  beta = XTY
  print *, "Final beta is ", beta

  etilde = YTilde - matmul(XTilde,beta)
  sigma_sq = dot_product(etilde,etilde)/real(nobs)
  print *, "Final sigma squared is ", sigma_sq

  ! Invert XTX
  call la_posv(XX,identity_beta)

  ! Multiply the inverse by sigma-squared to obtain
  !  the variance matrix for beta
  var_beta = sigma_sq*identity_beta

  do i = 1, KVars
   print *, beta(i), sqrt(var_beta(i,i)), beta(i)/sqrt(var_beta(i,i))
  enddo


RETURN
END SUBROUTINE GLS

