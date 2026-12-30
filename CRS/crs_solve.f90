subroutine valfun(params, momvector)
   !------------------------------------------------------------------------------
   ! Solves the model at one parameter vector and returns the simulated moments.
   !
   ! The state is cash to capital, c, and the profitability shock, z. The firm
   ! chooses the investment rate, i, and next period's cash to capital, c'. With
   ! constant returns, everything is per unit of capital:
   !
   !    v(c,z) = max  d + beta*(1 - delta + i)*E[v(c',z') | z]
   !
   !    d = z - i - 0.5*psi*i^2 + c*(1 + rf) - c'*(1 - delta + i),
   !
   ! and negative d (equity issuance) costs an extra lambda per unit.
   !
   ! The solution is value function iteration with Howard policy steps. On exit
   ! errcode (in globals) is 0 if the model solved, and the moments are then in
   ! momvector. Otherwise momvector is -10.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   implicit none

   real(dp), intent(in)  :: params(nop)
   real(dp), intent(out) :: momvector(nmom)

   ! Stopping rule: the value function must change by less than toler AND the policy
   ! indices must be unchanged, for nstable consecutive iterations.
   real(dp), parameter :: toler   = 1.0e-6_dp
   integer,  parameter :: nstable = 3
   integer,  parameter :: capt    = 3000        ! maximum number of iterations

   real(dp), parameter :: rf    = 0.02_dp       ! risk-free rate
   real(dp), parameter :: tau_c = 0.10_dp       ! tax wedge that makes cash costly to hold
   real(dp), parameter :: str   = 2.5_dp        ! half-width of the shock grid, in std. devs.

   real(dp) :: psi, delta, mu, rho, sig_z       ! parameters
   real(dp) :: beeta, sig2z, diff, x
   integer  :: pdiff, counter, nconv
   integer  :: ic, icp, ii, iz, ih

   real(dp), allocatable :: zg(:), tmat(:,:)           ! shock grid and transition matrix
   real(dp), allocatable :: ig(:), cg(:), cpg(:)       ! investment, cash state and cash choice grids
   real(dp), allocatable :: growth(:)                  ! capital growth, 1 - delta + i
   real(dp), allocatable :: payoff(:,:,:,:)            ! distributions at (i, c, c', z)
   real(dp), allocatable :: v(:,:), vnew(:,:), ev(:,:) ! value function and its expectation
   real(dp), allocatable :: cpol(:,:), ipol(:,:), dpol(:,:)
   integer,  allocatable :: gidx_c(:,:), gidx_i(:,:)   ! policy indices
   integer,  allocatable :: oidx_c(:,:), oidx_i(:,:)   ! policy indices from the last iteration
   type(interp_map), allocatable :: cmap(:)            ! interpolation from cg to cpg

   allocate(zg(nz), tmat(nz,nz))
   allocate(ig(ni), cg(nc), cpg(ncp), growth(ni))
   allocate(payoff(ni,nc,ncp,nz))
   allocate(v(nc,nz), vnew(nc,nz), ev(ncp,nz))
   allocate(cpol(nc,nz), ipol(nc,nz), dpol(nc,nz))
   allocate(gidx_c(nc,nz), gidx_i(nc,nz), oidx_c(nc,nz), oidx_i(nc,nz))
   allocate(cmap(ncp))

   !===========================================================================
   ! Parameters
   !===========================================================================
   psi   = params(1)       ! adjustment cost of investment
   delta = params(2)       ! depreciation rate
   mu    = params(3)       ! mean of log profitability
   rho   = params(4)       ! autocorrelation of log profitability
   sig_z = params(5)       ! std. dev. of the profitability innovation
   beeta = 1.0_dp/(1.0_dp + rf*(1.0_dp + tau_c))

   !===========================================================================
   ! Grids
   !===========================================================================
   sig2z = sig_z**2.0_dp
   call tauchen(rho, sig2z, mu, nz, str, zg, tmat)
   tmat = transpose(tmat)          ! now tmat(j,i) = Prob(z' = j | z = i)
   zg   = exp(zg)

   call makegrids(params, rf, zg, ig, cg, cpg)
   call build_interp_map(cg, nc, cpg, ncp, cmap)
   growth = 1.0_dp - delta + ig

   if (verbose == 1) write(*,*) 'Finished making grids.'
   if (printfiles == 1) call printstatespaces(cg, ig, cpg, zg)

   !===========================================================================
   ! Distributions for every state and choice (sources and uses of funds)
   !===========================================================================
   ! The order of these loops is not the order of the array, on purpose: it is the
   ! order of the original code, and it reproduces the original numbers to the last digit.
   !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iz,ii,icp,ic,x) SCHEDULE(static)
   do iz = 1, nz
      do ii = 1, ni
         do icp = 1, ncp
            do ic = 1, nc
               x = zg(iz) - ig(ii) - 0.5_dp*psi*(ig(ii)**2.0_dp) + cg(ic)*(1.0_dp + rf) - cpg(icp)*(1.0_dp - delta + ig(ii))
               if (x < 0.0_dp) x = x*(1.0_dp + lambda)
               payoff(ii,ic,icp,iz) = x
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO
   if (verbose == 1) write(*,*) 'Finished making profit.'

   !===========================================================================
   ! Value function iteration
   !===========================================================================
   v       = 0.0_dp
   gidx_c  = 1
   gidx_i  = 1
   errcode = 0
   counter = 0
   nconv   = 0

   convergeloop: do

      oidx_c = gidx_c
      oidx_i = gidx_i

      call expected_value(v, tmat, cmap, ev)
      call bellman_maximize(beeta, payoff, ev, growth, vnew, gidx_c, gidx_i)

      do ih = 1, nhoward
         call expected_value(vnew, tmat, cmap, ev)
         call howard_improve(beeta, payoff, ev, growth, gidx_c, gidx_i, vnew)
      enddo

      diff  = maxval(abs(v - vnew))
      pdiff = sum(abs(oidx_i - gidx_i)) + sum(abs(oidx_c - gidx_c))
      if (verbose == 1) write(*,"('Iteration: ',i6,'  Value Function Diff: 'f12.9,'  Policy Index Diff: ',i6)") counter, diff, pdiff

      v = vnew
      counter = counter + 1

      if (diff > 1.0e16 .or. diff /= diff) errcode = 2    ! diverged or NaN
      if (counter > capt) errcode = 5

      if (diff < toler .and. pdiff < 1) then
         nconv = nconv + 1
      else
         nconv = 0
      endif

      if (nconv >= nstable .or. errcode > 0) exit convergeloop

   enddo convergeloop

   if (mod(nfcnev,100) == 0) then
      write(*,"('Error Code = ',i4,3x,'Iterations = ',i4,3x,'SA iteration = ',i8)") errcode, counter, nfcnev
   endif

   !===========================================================================
   ! Policies, simulation and moments
   !===========================================================================
   if (errcode == 0) then

      do iz = 1, nz
         do ic = 1, nc
            cpol(ic,iz) = cpg(gidx_c(ic,iz))
            ipol(ic,iz) = ig(gidx_i(ic,iz))
            dpol(ic,iz) = payoff(gidx_i(ic,iz),ic,gidx_c(ic,iz),iz)
         enddo
      enddo

      if (printfiles == 1) call printpolicies(v, cpol, ipol, dpol, cg, zg)

      call simpanel(v, cpol, ipol, dpol, cg, zg, tmat)
      call makemoments(momvector)

   else
      momvector = -10.0_dp
   endif

   deallocate(zg, tmat)
   deallocate(ig, cg, cpg, growth)
   deallocate(payoff)
   deallocate(v, vnew, ev)
   deallocate(cpol, ipol, dpol)
   deallocate(gidx_c, gidx_i, oidx_c, oidx_i)
   deallocate(cmap)

end subroutine valfun
