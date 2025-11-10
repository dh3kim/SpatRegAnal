MODULE DataPaths
IMPLICIT none
CHARACTER(100)::                 saepath = "./" 
CHARACTER(100)::                 country = "Malawi\"
CHARACTER(200)::                 yx_input, wt_input, eig_input
CHARACTER(200)::                 input 
END MODULE DataPaths

MODULE DataParameters
USE LA_PRECISION, ONLY:          WP => SP
USE F95_LAPACK, ONLY:            LA_POSV
USE F77_LAPACK, ONLY:            LA_GETRF
IMPLICIT none
INTEGER, PARAMETER ::            nobs = 51  ! Number of polygons in dataset
INTEGER, DIMENSION(nobs) ::      id

INTEGER, PARAMETER ::            n_neighbors = 8 ! Maximum number of neighbors
INTEGER ::                       weight_index(n_neighbors,nobs)
REAL, DIMENSION(nobs) ::         eigs

REAL, DIMENSION(nobs) ::         Y, WY
REAL, DIMENSION(nobs) ::         YTilde, etilde
REAL, DIMENSION(nobs,nobs) ::    W, ITilde

INTEGER, PARAMETER ::            KVars = 2   ! number of explanatory vars 
REAL, DIMENSION(nobs,KVars) ::   X, WX, XTilde
REAL(wp), DIMENSION(KVars) ::        XTY
REAL(wp), DIMENSION(KVars,KVars) ::  XTX, identity_beta
REAL, DIMENSION(KVars) ::        beta
REAL, DIMENSION(KVars,KVars) ::  var_beta
REAL ::                          sigma_sq, rho
REAL ::                          logdet
REAL ::                          constants, likelihood
REAL ::                          rho_max, rho_limit
REAL ::                          likelihood_OLS, maxlikelihood
REAL ::                          step1, step2, step

END MODULE DataParameters


PROGRAM SEMLULA
USE DataPaths
USE DataParameters
IMPLICIT none
INTEGER ::                                 i, ios, j
INTEGER, ALLOCATABLE, DIMENSION(:) ::      iwt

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

input = adjustl(trim(saepath))//"SEMTestFile.raw"
eig_input = adjustl(trim(saepath))//"eigen_Wmatrix.raw"

! Note that X is read in row-by-row, which is not efficient
OPEN (Unit = 8, File = input, ACTION="READ")
DO i = 1, nobs
READ (Unit = 8, Fmt = *, IOSTAT=ios) id(i), Y(i), X(i,2:KVars), &
                                      weight_index(:,i)
ENDDO
CLOSE (Unit = 8)
print *, "IO status for Y, X data is ",ios


! I include the id variable here for safety's sake in case
!  the data have somehow gotten out of order
!OPEN (Unit = 8, File = wt_input, ACTION="READ")
!DO i = 1, nobs
! READ (Unit = 8, Fmt = *, IOSTAT=ios) id(i), weight_index(:,i)
!ENDDO
!CLOSE (Unit = 8)
!print *, "IO status for weight data is ",ios

OPEN (Unit = 8, File = eig_input, ACTION="READ")
READ (Unit = 8, Fmt = *, IOSTAT=ios) eigs
CLOSE (Unit = 8)
print *, "IO status for eigenvalues is ",ios

call setup

! Calculate weight matrix W as well as WY and WX.

W = 0.0; WY = 0.0 ; WX = 0.0

do i = 1, nobs
 if ( COUNT(weight_index(:,i) > 0) > 0 ) then
  allocate ( iwt( COUNT(weight_index(:,i) > 0)) )
  iwt = PACK(weight_index(:,i), weight_index(:,i) > 0)

  W(iwt,i) = 1.0         ! exploit symmetry of weights
  WY(i) = sum( Y(iwt) )  ! exploit binary nature of weights
  do j = 1,KVars
   WX(i,j) = sum( X(iwt,j) )
  end do
  
  deallocate (iwt)
 end if
end do


!*****************************************************************
! Get OLS (same as ML with rho = 0) results                      *
!*****************************************************************
call ols

!*****************************************************************
! Begin SEM grid search over rho using the concentrated likelihood
!*****************************************************************
step1 = 0.005   ! crude grid step
step2 = 0.001   ! more refined grid step
maxlikelihood = likelihood_OLS
rho_max = 0.0

rho = step1     ! assuming rho is positive, start grid here

step = step1
rho_limit = 1.0/maxval(eigs) ! This is the upper bound on rho
print *, "Upper bound on rho is ", rho_limit

call search
print *, "The best initial rho value is ", rho_max, " giving ", maxlikelihood
print *, "versus the OLS likelihood ", likelihood_OLS

rho = rho_max - step1 + epsilon(1.0)
step = step2
rho_limit = rho_max + step1
call search
print *, "Final estimate of rho is ", rho_max, "giving ", maxlikelihood

rho = rho_max
call gls

STOP
END PROGRAM SEMLULA

SUBROUTINE SETUP
USE DataParameters
IMPLICIT none
INTEGER ::          i

! Add a ones column to the X matrix and create an identity matrix
!  to be used in finding the variance of beta
X(:,1) = 1.0

identity_beta = 0.0_wp
do i = 1, KVars
 identity_beta(i,i) = 1.0_wp
enddo

! Create constants to aid in comparing log-likelihood values
constants = -(real(nobs)/2.0)* log(2.0*3.1415927) - real(nobs)/2.0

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

  sigma_sq = dot_product(Y - matmul(X,beta), Y - matmul(X,beta))/real(nobs)
  print *, "OLS sigma squared is ", sigma_sq

  likelihood_OLS = constants - (real(nobs)/2.0)*log(sigma_sq)
RETURN
END SUBROUTINE OLS



SUBROUTINE SEARCH
USE DataParameters
IMPLICIT none
INTEGER ::                 i, j
INTEGER, DIMENSION(nobs):: ipivot
INTEGER ::                 infor          

OUTER: DO WHILE (rho < rho_limit)

  YTilde = Y - rho*WY
  XTilde = X - rho*WX
  ITilde = 0.0_wp
  do i=1, nobs; ITilde(i,i) = 1.0_wp; enddo
  WHERE (W /= 0)                   ! Exploit sparse, binary W
   ITilde = ITilde - rho
  END WHERE

!*****************************************************************
! Get the log of the Jacobian for this value of rho
!*****************************************************************  
  
  call LA_GETRF(nobs, nobs, ITilde, nobs, ipivot, infor)

  logdet = 0.0
  do i = 1, nobs
     logdet = logdet + log(abs(ITilde(i,i)))
  enddo


!*****************************************************************
! Solve for beta, given rho,  using the LU decomposition of 
! XTilde'XTilde and XTilde'YTilde. Use the columns of XTilde 
! and dot products for greater efficiency
!*****************************************************************
  do i = 1, KVars
    do j = 1, KVars
      XTX(i,j) = dot_product(XTilde(:,i),XTilde(:,j))
    enddo
    XTY(i) = dot_product(XTilde(:,i),YTilde)
  enddo

  call la_posv(XTX,XTY)
  beta = XTY
  
  etilde = YTilde - matmul(XTilde,beta)
  sigma_sq = dot_product(etilde,etilde)/real(nobs)

  likelihood = constants -(real(nobs)/2.0)*log(sigma_sq) + logdet 

  print *, rho, likelihood

  if (likelihood > maxlikelihood) then
   maxlikelihood = likelihood
   rho_max = rho
  endif

  rho = rho + step
ENDDO OUTER

RETURN
END SUBROUTINE SEARCH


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



