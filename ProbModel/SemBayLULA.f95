MODULE DataPaths
IMPLICIT none
CHARACTER(100)::                 saepath = "./" 
CHARACTER(100)::                 country = "Malawi\"
CHARACTER(200)::                 input, eig_input, output 
END MODULE DataPaths

MODULE DataParameters
USE LA_PRECISION, ONLY:         WP => SP
USE F95_LAPACK, ONLY:           LA_POSV, LA_POTRF
USE F77_LAPACK, ONLY:           LA_GETRF
IMPLICIT none
INTEGER, PARAMETER ::            nobs = 51  ! Number of polygons in dataset
INTEGER, PARAMETER ::            n_neighbors = 8 ! Maximum number of neighbors
INTEGER ::                       id(nobs)
INTEGER ::                       weight_index(n_neighbors,nobs)
REAL, DIMENSION(nobs) ::         eigs

REAL, DIMENSION(nobs) ::         Y, WY
REAL, DIMENSION(nobs) ::         YTilde, etilde
REAL, DIMENSION(nobs,nobs) ::    W, ITilde

INTEGER, PARAMETER ::            KVars = 2   ! number of explanatory vars 
REAL, DIMENSION(nobs,KVars) ::   X, WX, XTilde
REAL(wp), DIMENSION(KVars) ::        XTY
REAL(wp), DIMENSION(KVars,KVars) ::  XTX
REAL, DIMENSION(KVars) ::        beta
REAL ::                          sigma_sq, rho
REAL ::                          logdet, logdetx

! Used to check CPU time
REAL ::                          start, finish

! Used in Random Sample From Gamma dist.
LOGICAL ::                       First

!Bayesian
INTEGER, PARAMETER ::                  ndraw = 500  ! number of draw
INTEGER, PARAMETER ::                  nburn = 100  ! number of burn-in
REAL, DIMENSION(ndraw-nburn, KVars) :: betasave
REAL, DIMENSION(ndraw-nburn)        :: sigma_sqsave , rhosave
REAL, DIMENSION(KVars, KVars)       :: M0, M1
REAL(wp), DIMENSION(KVars, KVars)       :: identity_M1, inverseM1
REAL, DIMENSION(KVars) ::              beta_part
REAL, DIMENSION(KVars) ::              beta0, beta1, XTb
REAL, DIMENSION(KVars) ::              StandNormal

REAL ::                                rho_min, rho_max
REAL ::                                S0, S1, v0, v1
REAL, DIMENSION(nobs)  ::              epsilon

REAL    ::                             rhostar, rhotemp
INTEGER ::                             accept
REAL    ::                             lnp, lnpstar, lnconditionalrho
REAL    ::                             ratio, u, lnratio
REAL    ::                             cc
INTEGER ::                             acc
REAL, DIMENSION(ndraw) ::              acc_rate
REAL    ::                             prob 

REAL, DIMENSION(KVars) ::   sum_beta, postmean_beta
REAL, DIMENSION(KVars) ::   sum_sq_beta, postvar_beta
REAL ::                     sum_sigma, postmean_sigma
REAL ::                     sum_sq_sigma, postvar_sigma
REAL ::                     sum_rho, postmean_rho
REAL ::                     sum_sq_rho, postvar_rho

END MODULE DataParameters

MODULE Random
CONTAINS

FUNCTION rnorm() RESULT( fn_val )

!   Generate a random normal deviate using the polar method.
!   Reference: Marsaglia,G. & Bray,T.A. 'A convenient method for generating
!              normal variables', Siam Rev., vol.6, 260-264, 1964.

IMPLICIT NONE
REAL  :: fn_val

! Local variables

REAL            :: u, sum
REAL, SAVE      :: v, sln
LOGICAL, SAVE   :: second = .FALSE.
REAL, PARAMETER :: one = 1.0, vsmall = TINY( one )

IF (second) THEN
! If second, use the second random number generated on last call

  second = .false.
  fn_val = v*sln

ELSE
! First call; generate a pair of random normals

  second = .true.
  DO
    CALL RANDOM_NUMBER( u )
    CALL RANDOM_NUMBER( v )
    u = SCALE( u, 1 ) - one
    v = SCALE( v, 1 ) - one
    sum = u*u + v*v + vsmall         ! vsmall added to prevent LOG(zero) / zero
    IF(sum < one) EXIT
  END DO
  sln = SQRT(- SCALE( LOG(sum), 1 ) / sum)
  fn_val = u*sln
END IF

RETURN
END FUNCTION rnorm

FUNCTION random_gamma1(s, first) RESULT(fn_val)
!************************************************************
! I change random Normal generator
! x = rnorm() instead of x = random_normal()
!***********************************************************

! Uses the algorithm in
! Marsaglia, G. and Tsang, W.W. (2000) `A simple method for generating
! gamma variables', Trans. om Math. Software (TOMS), vol.26(3), pp.363-372.

! Generates a random gamma deviate for shape parameter s >= 1.

REAL, INTENT(IN)    :: s
LOGICAL, INTENT(IN) :: first
REAL                :: fn_val

! Local variables
REAL, SAVE  :: c, d
REAL        :: u, v, x

IF (first) THEN
  d = s -1.0/3.0
  c = 1.0/SQRT(9.0*d)
END IF

! Start of main loop
DO

! Generate v = (1+cx)^3 where x is random normal; repeat if v <= 0.

  DO
    x = rnorm()
    v = (1.0 + c*x)**3.0
    IF (v > 0.0) EXIT

  END DO

! Generate uniform variable U

  CALL RANDOM_NUMBER(u)
  IF (u < 1.0 - 0.0331*x**4) THEN
    fn_val = d*v
    EXIT
  ELSE IF (LOG(u) < half*x**2 + d*(1.0 - v + LOG(v))) THEN
    fn_val = d*v
    EXIT
  END IF
END DO

RETURN
END FUNCTION random_gamma1

END MODULE Random

PROGRAM BAYSEMLULA
USE DataPaths
USE DataParameters
USE Random 
IMPLICIT none
INTEGER ::                                 i, ios, j
INTEGER, ALLOCATABLE, DIMENSION(:) ::      iwt
INTEGER ::                                 iter
CHARACTER :: UPLO

!**********************************************************
! It is Bayesian estimation of Spatial Error Model with   *
! independent Normal-Gamma prior and uniform prior for    *
! for rho and it uses Metroplis-within-Gibbs algorithm    * 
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
input = adjustl(trim(saepath))//"SEMTestFile.raw"

output = &
 adjustl(trim(saepath))//"postsamples.raw"

!OPEN (Unit=8, File=input, ACTION="READ")
OPEN (Unit=10, File=output, ACTION="WRITE")

! Note that X is read in row-by-row, which is not efficient
!DO i = 1, nobs
! READ (Unit = 8, Fmt = *, IOSTAT=ios) id(i), Y(i),&
!                           X(i,2:KVars), weight_index(:,i)
!ENDDO
!CLOSE (Unit = 8)
!print *, "IO status is ",ios

CALL SETUP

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

!****************************************************************
! Metroplis-with-Gibbs algorithm 
!****************************************************************
  ! Storage for Samples
     betasave = 0.0
     sigma_sqsave = 0.0
     rhosave = 0.0

  ! initial value
    call ols
    rho = 0.10 

    iter = 1

 CALL CPU_TIME(start)

GIBBS: DO WHILE ( iter <= ndraw)
 
  !**************************
  ! Sample a vector of beta
  !*************************
    XTilde=X-rho*WX
    YTilde=Y-rho*WY
    do i=1, KVars
       do j=1, KVars
         XTX(i,j)=dot_product(XTilde(:,i), XTilde(:,j))
       end do
       XTY(i)=dot_product(XTilde(:,i),YTilde)
    end do
 
    M1 = M0 + (1.0/sigma_sq) * XTX 
    beta_part = matmul(M0, beta0) + (1.0/sigma_sq) * XTY

    !invert M1
      inverseM1 = identity_M1
      call la_posv(M1, inverseM1)

      beta1 = matmul(inverseM1, beta_part)

    ! generate random sample from N(0,1) 
       do i=1, KVars
          StandNormal(i) = rnorm()
       end do
 
    ! cholesky decomposiiton of inverseM1 
      call la_potrf(inverseM1, UPLO = 'L')

      beta = matmul(inverseM1, StandNormal) +  beta1

   !******************
   ! Sample sigma_sq
   !******************
     v1 = nobs + v0 
     epsilon = YTilde - matmul(XTilde,beta)

     S1 = dot_product(epsilon, epsilon) + S0  
     
     if (iter ==1) then 
       First=.true. 
     end if
     sigma_sq = S1/(2.0 * random_gamma1(v1/2.0, First))
     First = .false.
 
   !************************************ 
   ! Sample rho
   ! Metropolis-Hastings algorithm
   !***********************************
     rhostar = rho + cc * rnorm()
     accept = 0
     do while (accept == 0)
       if (( rhostar > rho_min).and.(rhostar < rho_max)) then
          accept = 1
       else
          rhostar = rho + cc * rnorm()
       end if
     end do

    ! Calculate log of ratio
       rhotemp = rho
       call WEIGHT 
       lnp = lnconditionalrho
       rhotemp = rhostar
       call WEIGHT 
       lnpstar = lnconditionalrho

   ! accept rhostar with prob. of ratio
      call random_number(u)

      if ((lnpstar - lnp) > exp(1.0)) then  ! double-check the condition
         prob = 1.0
      else
         ratio = exp(lnpstar - lnp)
         if (ratio < 1.0) then
           prob = ratio
         else
           prob = 1.0
         end if
     end if

     if (u < prob) then
        rho = rhostar
        acc = acc + 1
     end if 
     
     acc_rate(iter) = real(acc)/real(iter)

    ! update cc based on std of rho draws
       if (acc_rate(iter) < 0.4) then
          cc = cc/1.1
       else if (acc_rate(iter) > 0.6) then
          cc = cc*1.1
       end if
  
    ! save samples 
    if (iter > nburn) then
       betasave(iter-nburn, 1:KVars) = beta
       sigma_sqsave(iter-nburn) = sigma_sq
       rhosave(iter-nburn) = rho
    end if

   iter = iter + 1
 END DO GIBBS
   
  CALL CPU_TIME(finish)
  print *, "time", finish-start, "sec."

  ! posterior means, standard deviations,
     sum_beta = 0.0
     sum_sigma = 0.0
     sum_rho = 0.0

     do i = 1, ndraw-nburn
      do j = 1, KVars
       sum_beta(j) = sum_beta(j) + betasave(i,j)
      end do
       sum_sigma = sum_sigma + sqrt(sigma_sqsave(i))
       sum_rho = sum_rho + rhosave(i)
     end do

     do i = 1, KVars
       postmean_beta(i) = sum_beta(i)/real(ndraw-nburn)
     end do
     postmean_sigma = sum_sigma/real(ndraw-nburn)
     postmean_rho = sum_rho/real(ndraw-nburn)

     sum_sq_beta = 0.0
     sum_sq_sigma = 0.0
     sum_sq_rho = 0.0

     do i = 1, ndraw-nburn
       do j = 1, KVars
         sum_sq_beta(j) = sum_sq_beta(j) + &
                      (betasave(i,j) - postmean_beta(j))**2
       end do
         sum_sq_sigma = sum_sq_sigma + &
                      (sqrt(sigma_sqsave(i)) - postmean_sigma)**2
         sum_sq_rho = sum_sq_rho + (rhosave(i) - postmean_rho)**2
      end do

        do i = 1, KVars
          postvar_beta(i) = sum_sq_beta(i)/real(ndraw-nburn-1)
       end do
          postvar_sigma = sum_sq_sigma/real(ndraw-nburn-1)
          postvar_rho = sum_sq_rho/real(ndraw-nburn-1)

   ! print
      print *, "posterior mean and std of beta"
      do i = 1, KVars
      print *, postmean_beta(i), sqrt(postvar_beta(i))
      end do
      print *, "posterior mean and std of sigma"
      print *, postmean_sigma, sqrt(postvar_sigma)
      print *, "posterior mean and std of rho"
      print *, postmean_rho, sqrt(postvar_rho)
      print *, "acceptance rate of MH algorithm:", acc_rate(iter-1)
     ! print
     do i = 1, ndraw-nburn
     write(10, *) betasave(i,1:KVars), sigma_sqsave(i), rhosave(i)
     end do

END PROGRAM BAYSEMLULA

SUBROUTINE SETUP
USE DataParameters
IMPLICIT none
INTEGER ::          i

! Add a ones column to the X matrix and create an identity matrix
!  to be used in finding the variance of beta
X(:,1) = 1.0

identity_M1 = 0.0_wp
do i = 1, KVars
 identity_M1(i,i) = 1.0_wp
enddo

! hyperparamers of prior distributions
do i =1, KVars
beta0(i) = 0.0
end do

M0 = 0.0
do i=1, KVars
 M0(i,i) = 0.001
end do

v0 = 0.0
S0 = 0.0

! Used in Metropolis-Hastings algorithm
rho_min = -1.0   ! explore minimum value of rho 
!rho_max = 1.0/maxval(eigs)
rho_max = 1.0

cc = 0.2
acc = 0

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
   print *, "OLS beta is ", beta

  sigma_sq = dot_product(Y - matmul(X,beta), Y - matmul(X,beta))/real(nobs)
   print *, "OLS sigma squared is ", sigma_sq

RETURN
END SUBROUTINE OLS

SUBROUTINE WEIGHT 
USE DataParameters
IMPLICIT none
INTEGER ::           i, j
INTEGER, DIMENSION(nobs) ::  ipivot
INTEGER, DIMENSION(KVars) :: ipiv
INTEGER ::                   infor

  YTilde = Y - rhotemp*WY
  XTilde = X - rhotemp*WX
  ITilde = 0.0_wp
  do i=1, nobs; ITilde(i,i) = 1.0_wp ; enddo
  WHERE (W /= 0)                   ! Exploit sparse, binary W
   ITilde = ITilde - rhotemp
  END WHERE

!*****************************************************************
! Get the log of the Jacobian for this value of rho
!*****************************************************************  
  
  call LA_GETRF(nobs, nobs, ITilde, nobs, ipivot, infor) 
   logdet = 0.0
   do i = 1, nobs
     logdet = logdet + log(abs(ITilde(i,i)))
   enddo

 ! Calculate log of determinant of XTilde'XTilde
  do i = 1, KVars
   do j = 1, KVars
     XTX(i, j) = dot_product(XTilde(:,i), XTilde(:,j))
   end do
 end do

  call LA_GETRF(KVars, KVars, XTX, KVars, ipiv, infor) 

    logdetx = 0.0
    do i = 1, KVars 
      logdetx = logdetx + log(abs(XTX(i,i)))
    end do

!*****************************************************************
! value of log of the full conditional distribution of rho 
! under noninformative prior
! It is used to calculate acceptance probability
! double-check the use of this function 
!*****************************************************************
 epsilon = YTilde - matmul(XTilde, beta)
 lnconditionalrho = logdet - (real(nobs-KVars)/2.0) * & 
             log(dot_product(epsilon, epsilon)) - 0.5*logdetx
RETURN
END SUBROUTINE WEIGHT
