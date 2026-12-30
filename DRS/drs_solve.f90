subroutine valfun(params, momvector)
   !------------------------------------------------------------------------------
   ! Solves the model at one parameter vector and returns the simulated moments.
   !
   ! The state is capital, k, cash as a fraction of capital, b, and the
   ! profitability shock, z. The firm chooses next period's capital, k', and cash, b':
   !
   !    v(z,k,b) = max  d + beta*E[v(z',k',b') | z]
   !
   !    d = skale*z*k^alpha + b*k*(1 + rf) - b'*k' - I - 0.5*psi*I^2/k,
   !    I = k' - (1 - delta)*k,
   !
   ! and negative d (equity issuance) costs an extra lambda per unit.
   !
   ! The solution is value function iteration with Howard policy steps. The value
   ! function lives on the coarse (nk x nb) grid and the choices on the fine
   ! (npk x npb) grid. On exit errcode (in globals) is 0 if the model solved, and the
   ! moments are then in momvector. Otherwise momvector is -10.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   implicit none

   real(dp), intent(in)  :: params(nop)
   real(dp), intent(out) :: momvector(nmom)

   real(dp), parameter :: toler = 0.0001_dp     ! stopping rule for the value function
   integer,  parameter :: capt  = 1000          ! maximum number of iterations

   real(dp), parameter :: rf  = 0.02_dp         ! risk-free rate
   real(dp), parameter :: tau = 0.10_dp         ! tax wedge that makes cash costly to hold

   real(dp) :: psi, delta, alpha, rho, sigma    ! parameters
   real(dp) :: skale, beeta, diff, invest, x
   integer  :: iz, ik, ib, iik, iib, ih, counter

   real(dp), allocatable :: zg(:), tmat(:,:)                 ! shock grid and transition matrix
   real(dp), allocatable :: kg(:), kpg(:), bg(:), bpg(:)     ! capital and cash, state and choice grids
   real(dp), allocatable :: profit(:,:,:,:,:)                ! distributions at (z, k, b, k', b')
   real(dp), allocatable :: v(:,:,:), vnew(:,:,:), ev(:,:,:) ! value function and its expectation
   real(dp), allocatable :: kpol(:,:,:), bpol(:,:,:), dpol(:,:,:)
   integer,  allocatable :: gidx_k(:,:,:), gidx_b(:,:,:)     ! policy indices
   type(interp_map), allocatable :: kmap(:), bmap(:)         ! interpolation from state to choice grids

   allocate(zg(nz), tmat(nz,nz))
   allocate(kg(nk), kpg(npk), bg(nb), bpg(npb))
   allocate(profit(nz,nk,nb,npk,npb))
   allocate(v(nz,nk,nb), vnew(nz,nk,nb), ev(nz,npk,npb))
   allocate(kpol(nz,nk,nb), bpol(nz,nk,nb), dpol(nz,nk,nb))
   allocate(gidx_k(nz,nk,nb), gidx_b(nz,nk,nb))
   allocate(kmap(npk), bmap(npb))

   !===========================================================================
   ! Parameters
   !===========================================================================
   psi   = params(1)       ! adjustment cost of investment
   delta = params(2)       ! depreciation rate
   alpha = params(3)       ! curvature of the profit function
   rho   = params(4)       ! autocorrelation of log profitability
   sigma = params(5)       ! std. dev. of the profitability innovation
   beeta = 1.0_dp/(1.0_dp + rf*(1.0_dp + tau))

   !===========================================================================
   ! Grids
   !===========================================================================
   call make_scaling_constant(alpha, skale)
   call makegrids(params, rf, beeta, skale, zg, tmat, kg, bg, kpg, bpg)

   ! Capital is interpolated in logs, cash in levels.
   call build_interp_map(log(kg), nk, log(kpg), npk, kmap)
   call build_interp_map(bg, nb, bpg, npb, bmap)

   if (verbose == 1) write(*,*) 'Finished making grids.'
   if (printfiles == 1) call printstatespaces(zg, tmat, kg, bg, kpg, bpg)

   !===========================================================================
   ! Distributions for every state and choice (sources and uses of funds)
   !===========================================================================
   ! Pure cash model: the firm starts with b*k (plus interest) and carries b'*k' out.
   !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iz,ik,ib,iik,iib,invest,x) SCHEDULE(static)
   do iz = 1, nz
      do ik = 1, nk
         do ib = 1, nb
            do iik = 1, npk
               do iib = 1, npb
                  invest = kpg(iik) - kg(ik)*(1.0_dp - delta)
                  x = skale*zg(iz)*kg(ik)**alpha &
                     + bg(ib)*kg(ik)*(1.0_dp + rf) - bpg(iib)*kpg(iik) - invest &
                     - 0.5_dp*psi*(invest**2.0_dp)/kg(ik)
                  if (x < 0.0_dp) x = (1.0_dp + lambda)*x
                  profit(iz,ik,ib,iik,iib) = x
               enddo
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
   gidx_k  = 1
   gidx_b  = 1
   errcode = 0
   counter = 0

   convergeloop: do

      call expected_value(v, tmat, kmap, bmap, ev)
      call bellman_maximize(beeta, profit, ev, vnew, gidx_k, gidx_b)

      do ih = 1, nhoward
         call expected_value(vnew, tmat, kmap, bmap, ev)
         call howard_improve(beeta, profit, ev, gidx_k, gidx_b, vnew)
      enddo

      diff = maxval(abs(v - vnew))
      if (verbose == 1) write(*,"('Iteration: ',i6,'  Diff: ',f12.9)") counter, diff

      v = vnew
      counter = counter + 1

      if (diff > 1.0e16 .or. diff /= diff) errcode = 2    ! diverged or NaN
      if (counter > capt) errcode = 5

      if (diff < toler .or. errcode > 0) exit convergeloop

   enddo convergeloop

   ! The policy that goes with the final value function
   if (errcode == 0) then
      call expected_value(v, tmat, kmap, bmap, ev)
      call bellman_maximize(beeta, profit, ev, vnew, gidx_k, gidx_b)
   endif

   if (mod(nfcnev,100) == 0) then
      write(*,"('Error Code = ',i4,3x,'Iterations = ',i4,3x,'SA iteration = ',i8)") errcode, counter, nfcnev
   endif

   !===========================================================================
   ! Policies, simulation and moments
   !===========================================================================
   if (errcode == 0) then

      do ib = 1, nb
         do ik = 1, nk
            do iz = 1, nz
               kpol(iz,ik,ib) = kpg(gidx_k(iz,ik,ib))
               bpol(iz,ik,ib) = bpg(gidx_b(iz,ik,ib))
               dpol(iz,ik,ib) = profit(iz,ik,ib,gidx_k(iz,ik,ib),gidx_b(iz,ik,ib))
            enddo
         enddo
      enddo

      if (printfiles == 1) call printpolicies(v, kpol, bpol, dpol, kg, bg)

      ! Stationary distribution (evaluation only, never in the estimation)
      if (dodist == 1) call statdist(kpol, bpol, tmat, kg, bg, kpg, bpg)

      call simpanel(v, kpol, bpol, dpol, zg, kg, bg, tmat)
      call makemoments(params, momvector)

   else
      momvector = -10.0_dp
   endif

   deallocate(zg, tmat)
   deallocate(kg, kpg, bg, bpg)
   deallocate(profit)
   deallocate(v, vnew, ev)
   deallocate(kpol, bpol, dpol)
   deallocate(gidx_k, gidx_b)
   deallocate(kmap, bmap)

end subroutine valfun
