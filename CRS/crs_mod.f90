!==============================================================================
! Modules for the CRS investment/cash model.
!
!   datatype    : working precision and derived types
!   sizes       : grid sizes, simulation sizes, and run-time switches
!   globals     : simulated panel, random draws, counters, fixed parameters
!   pickmoments : which moments are used, and the moment and parameter names
!   myseed      : fixed seed for the random number generator
!==============================================================================
module datatype
   use iso_fortran_env, only: real32, real64
   implicit none

   integer, parameter :: sp = real32
   integer, parameter :: dp = real64

   ! One firm-year of simulated data
   type :: simulated
      sequence
      real(dp) :: v     ! value
      real(dp) :: c     ! cash to capital
      real(dp) :: d     ! distributions
      real(dp) :: i     ! investment rate
      real(dp) :: z     ! profitability
   end type simulated

   ! Linear interpolation of one point: f = wgt*f(iup) + (1-wgt)*f(idw)
   type :: interp_map
      integer  :: idw   ! lower bracket index
      integer  :: iup   ! upper bracket index
      real(dp) :: wgt   ! weight on the upper point
   end type interp_map

end module datatype


module sizes
   use datatype
   implicit none

   ! Value of the objective function when the model does not solve
   real(dp), parameter :: maxfunc = 100000.0

   ! Grid sizes
   integer, parameter :: nz  = 41        ! profitability shock
   integer, parameter :: nc  = 81        ! cash to capital (state)
   integer, parameter :: ncp = 301       ! cash to capital (choice)
   integer, parameter :: ni  = 301       ! investment rate (choice)
   integer, parameter :: nhoward = 20    ! Howard policy steps per iteration

   ! Number of parameters and moments
   integer, parameter :: nop = 5
   integer, parameter :: allnmom = 7, nmom = 7, numinfl = 7

   ! Simulated panel
   integer, parameter :: nFirms  = 1000
   integer, parameter :: nYears  = 110
   integer, parameter :: sim_ind = 100   ! first year kept for the moments

   ! Fortran unit numbers
   integer, parameter :: sout = 53
   integer, parameter :: lout = 12
   integer, parameter :: simannout = 200

   ! Output switches
   integer, parameter :: printfiles = 0  ! 1 = write grids, policies and simulated data to Outputcomp/
   integer, parameter :: verbose = 0  ! 1 = report every value function iteration

   ! Weight matrix and standard errors
   !   complicated = 0 : clustered weight matrix throughout. Puts very little weight on the means. Bad.
   !   complicated = 1 : (nonoptimal) within weight matrix to minimize the GMM objective,
   !                     clustered covariance matrix for the standard errors.
   !   complicated = 2 : as 1, but with only the diagonal of the within weight matrix.
   integer, parameter :: complicated = 1

end module sizes


module globals
   use datatype
   use sizes
   implicit none

   type(simulated), allocatable :: simdata(:,:)   ! simulated panel (year, firm)
   real(dp), allocatable :: draws(:,:)            ! uniform draws for the shocks (year, firm)
   real(dp), allocatable :: start_i(:)            ! not used; drawn so the random number stream stays the same
   real(dp), allocatable :: start_c(:)            ! uniform draws for the starting cash state
   integer  :: nfcnev = 0                         ! number of simulated annealing function evaluations
   integer  :: errcode                            ! 0 = solved, 2 = diverged or NaN, 5 = too many iterations
   real(dp) :: lambda = 0.0542355_dp              ! equity issuance cost. From GWZ (2021) RFS

end module globals


module pickmoments
   use datatype
   use sizes
   implicit none

   ! The moments used in the estimation, as positions in the list below
   integer, parameter, dimension(nmom)    :: pickout = (/ 1, 2, 3, 4, 5, 6, 7 /)

   ! 1 = report the square root of this moment in the results table
   integer, parameter, dimension(numinfl) :: isvar = 0

   character(len=11), parameter, dimension(allnmom) :: amomname = (/ &
      'mu___cash  ',   &       ! allmoms(1)
      'v____cash  ',   &       ! allmoms(2)
      'mu___invest',   &       ! allmoms(3)
      'v____invest',   &       ! allmoms(4)
      'mu___profit',   &       ! allmoms(5)
      'v____profit',   &       ! allmoms(6)
      'rho__profit'    /)      ! allmoms(7)

   character(len=11), parameter, dimension(nop) :: pname = (/ &
      'psi        ',   &       ! params(1)  investment adjustment cost
      'delta      ',   &       ! params(2)  depreciation rate
      'mu         ',   &       ! params(3)  mean of log profitability
      'rho        ',   &       ! params(4)  autocorrelation of log profitability
      'sigma      '    /)      ! params(5)  std. dev. of the profitability innovation

end module pickmoments


module myseed
   implicit none
   integer, allocatable :: iiseed(:)

contains

   subroutine init_seed()
      ! Same seed every run, so every model solution sees the same shocks.
      integer :: n, ii
      call random_seed(size=n)
      allocate(iiseed(n))
      iiseed(1) = 987654321
      do ii = 2, n
         iiseed(ii) = iiseed(ii-1) + 1
      enddo
      call random_seed(put=iiseed)
   end subroutine init_seed

end module myseed
