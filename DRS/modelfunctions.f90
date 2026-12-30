!==============================================================================
! Pieces of the model solution:
!
!   makegrids             : shock, capital and cash grids
!   make_scaling_constant : scale of the profit function
!   linspace              : evenly spaced grid
!   markov                : shock grid and transition matrix
!   build_interp_map      : brackets and weights for interpolating between two grids
!   expected_value        : expected value next period, on the choice grids
!   bellman_maximize      : one full maximization step
!   howard_improve        : one value update holding the policy fixed
!   statdist              : stationary distribution (evaluation only)
!   printstatespaces      : writes the grids to Outputcomp/
!   printpolicies         : writes the value function and policies to Outputcomp/
!==============================================================================

subroutine makegrids(params, rf, beeta, skale, zg, tmat, kg, bg, kpg, bpg)
   !------------------------------------------------------------------------------
   ! Shock grid and transition matrix, capital grids and cash grids.
   !
   ! Capital: evenly spaced in logs, on nk points for the state and npk points for
   !    the choice. The grid is centered on the steady-state capital stock, kbar,
   !    and its ends are where capital would settle if the shock stayed at its
   !    lowest or highest state forever, in the log-linearized model:
   !
   !       log k = log kbar + squish * log(E[z'|z]/E[z]) / (1 - alpha)
   !
   !    Without adjustment costs squish is 1 and these are the frictionless capital
   !    stocks at the expected shock. With adjustment costs the firm closes only a
   !    fraction 1 - phi of the gap to its target each period, and
   !
   !       squish = (1 - beta*phi)/(1 - beta*rho*phi),
   !
   !    where phi is the stable root of the linearized investment Euler equation,
   !
   !       beta*phi^2 - (1 + beta + beta*ucost*(1-alpha)/psi)*phi + 1 = 0,
   !
   !    and ucost is the steady-state marginal product of capital. squish falls as
   !    psi rises. The ends are widened by the factor margin, because the true
   !    policy is not linear, and are never wider than the frictionless ones.
   !
   ! Cash to capital: evenly spaced from 0 to xi, on nb points for the state and
   !    npb points for the choice. No debt.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   implicit none

   real(dp), intent(in)  :: params(nop), rf, beeta, skale
   real(dp), intent(out) :: zg(nz), tmat(nz,nz)
   real(dp), intent(out) :: kg(nk), bg(nb), kpg(npk), bpg(npb)

   real(dp), parameter :: str    = 2.0_dp    ! half-width of the shock grid, in std. devs.
   real(dp), parameter :: margin = 1.5_dp    ! safety factor on the width of the capital grid

   real(dp) :: psi, delta, alpha, rho, sigma
   real(dp) :: ve, zbar, ezmin, ezmax, kmin, kmax
   real(dp) :: ucost, kbar, aa, phi, squish, erg(nz,nz)
   integer  :: ii

   psi   = params(1)
   delta = params(2)
   alpha = params(3)
   rho   = params(4)
   sigma = params(5)

   ! Shock grid and transition matrix
   ve = sigma**2.0_dp
   call markov(rho, ve, nz, str, tmat, zg)
   zg = exp(zg)

   ! Expected shock next period at the lowest and highest shock states.
   ! tmat(i,j) is the probability of moving from state i to state j.
   ezmin = sum(tmat(1,:)*zg)
   ezmax = sum(tmat(nz,:)*zg)

   ! Unconditional mean of the shock, from the ergodic distribution
   erg = tmat
   do ii = 1, 100
      erg = matmul(erg, tmat)
   enddo
   zbar = sum(erg(1,:)*zg)

   ! Steady-state capital. ucost is the marginal product of capital that makes the
   ! firm willing to hold capital constant, with investment at delta every period.
   ucost = (1.0_dp + psi*delta)*(1.0_dp/beeta - 1.0_dp + delta) - 0.5_dp*psi*delta**2
   kbar  = log((ucost/(alpha*skale*zbar))**(1.0_dp/(alpha - 1.0_dp)))

   ! Speed of adjustment and the resulting squish factor
   aa     = 1.0_dp + beeta + beeta*ucost*(1.0_dp - alpha)/psi
   phi    = (aa - sqrt(aa**2 - 4.0_dp*beeta))/(2.0_dp*beeta)
   squish = min(1.0_dp, margin*(1.0_dp - beeta*phi)/(1.0_dp - beeta*rho*phi))

   ! Capital grids
   kmax = kbar + squish*log(ezmax/zbar)/(1.0_dp - alpha)
   kmin = kbar + squish*log(ezmin/zbar)/(1.0_dp - alpha)

   ! The bounds before the squish: frictionless capital stocks at the expected shock.
   !kmax = log(((rf + delta)/(alpha*skale*ezmax))**(1.0_dp/(alpha - 1.0_dp)))
   !kmin = log(((rf + delta)/(alpha*skale*ezmin))**(1.0_dp/(alpha - 1.0_dp)))

   call linspace(kmin, kmax, nk,  kg)
   call linspace(kmin, kmax, npk, kpg)
   kg  = exp(kg)
   kpg = exp(kpg)

   ! Cash grids
   call linspace(0.0_dp, xi, nb,  bg)
   call linspace(0.0_dp, xi, npb, bpg)

end subroutine makegrids


subroutine make_scaling_constant(alpha, skale)
   !------------------------------------------------------------------------------
   ! Scale of the profit function, skale*z*k^alpha.
   !
   ! Labor is hired at the wage and optimized out of y = z*(k^share * l^(1-share))^theta.
   ! alpha is the curvature of the resulting profit function, so theta is backed out
   ! from alpha = share*theta/(1 - (1-share)*theta).
   !------------------------------------------------------------------------------
   use datatype
   use globals
   implicit none

   real(dp), intent(in)  :: alpha
   real(dp), intent(out) :: skale

   real(dp) :: theta, const

   theta = alpha/(share + (1.0_dp - share)*alpha)
   const = ((1.0_dp-share)*theta/wage)**(1.0_dp/(1.0_dp-(1.0_dp-share)*theta))
   skale = const**((1.0_dp-share)*theta) - const*wage

end subroutine make_scaling_constant


subroutine linspace(xmin, xmax, n, x)
   !------------------------------------------------------------------------------
   ! n evenly spaced points from xmin to xmax.
   !------------------------------------------------------------------------------
   use datatype
   implicit none

   real(dp), intent(in)  :: xmin, xmax
   integer,  intent(in)  :: n
   real(dp), intent(out) :: x(n)

   integer :: ii

   do ii = 1, n
      x(ii) = xmin + real(ii-1, dp)*(xmax - xmin)/real(n-1, dp)
   enddo

end subroutine linspace


subroutine markov(a, s2, nn, m, trans, z)
   !------------------------------------------------------------------------------
   ! Tauchen's method for the AR(1) process
   !
   !    z = a*z(-1) + eps,     eps ~ N(0, s2)
   !
   ! The grid spans m unconditional standard deviations on each side of zero.
   ! trans(i,j) is the probability of moving from z(i) to z(j).
   !------------------------------------------------------------------------------
   use datatype
   implicit none

   real(dp), intent(in)  :: a, s2, m
   integer,  intent(in)  :: nn
   real(dp), intent(out) :: trans(nn,nn), z(nn)

   real(dp) :: sy, s, w                     ! unconditional and innovation std. devs., grid step
   real(dp) :: cdf, cdflo(nn,nn), cdfhi(nn,nn)   ! normal cdf at the bottom and top of each bin
   integer  :: ii, jj

   sy = sqrt(s2/(1.0_dp - a**2))
   do ii = 1, nn
      z(ii) = -m*sy + (2.0_dp*m*sy/(real(nn, dp) - 1.0_dp))*(real(ii, dp) - 1.0_dp)
   enddo

   s = sqrt(s2)
   w = z(2) - z(1)

   ! The edge between the bins for z(ii-1) and z(ii) is z(ii) - w/2. The end bins are open.
   cdflo = 0.0_dp
   cdfhi = 1.0_dp
   do jj = 1, nn
      do ii = 2, nn
         cdf = 0.5_dp*(1.0_dp + erf(((z(ii) - a*z(jj) - w/2.0_dp)/s)/sqrt(2.0_dp)))
         cdflo(jj,ii)   = cdf
         cdfhi(jj,ii-1) = cdf
      enddo
   enddo

   trans = cdfhi - cdflo

end subroutine markov


subroutine build_interp_map(src_grid, nsrc, tgt_grid, ntgt, imap)
   !------------------------------------------------------------------------------
   ! For each point of tgt_grid, the bracketing interval of src_grid and the weight
   ! on its upper point. Both grids must be evenly spaced with the same end points,
   ! so the bracket comes straight from the index. At the last point both brackets
   ! are the top of src_grid.
   !------------------------------------------------------------------------------
   use datatype
   implicit none

   integer,  intent(in)  :: nsrc, ntgt
   real(dp), intent(in)  :: src_grid(nsrc), tgt_grid(ntgt)
   type(interp_map), intent(out) :: imap(ntgt)

   integer :: it, idw

   do it = 1, ntgt
      ! NOTE: single precision on purpose. It is how the brackets have always been found.
      idw = floor(real(nsrc-1)*(real(it-1)/real(ntgt-1))) + 1
      imap(it)%idw = idw
      if (it == ntgt) then
         imap(it)%iup = idw
         imap(it)%wgt = 1.0_dp
      else
         imap(it)%iup = idw + 1
         imap(it)%wgt = (tgt_grid(it) - src_grid(idw))/(src_grid(idw+1) - src_grid(idw))
      endif
   enddo

end subroutine build_interp_map


subroutine expected_value(v, tmat, kmap, bmap, ev)
   !------------------------------------------------------------------------------
   ! Expected value next period, E[v(z',k',b') | z], interpolated from the state
   ! grids to the choice grids. tmat(i,j) = Prob(z' = j | z = i).
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in)  :: v(nz,nk,nb), tmat(nz,nz)
   type(interp_map), intent(in) :: kmap(npk), bmap(npb)
   real(dp), intent(out) :: ev(nz,npk,npb)

   real(dp) :: queue(nz,nk,nb), kfrac, bfrac, obb1, obb2
   integer  :: iz, ib, iik, iib, kdw, kup, bdw, bup

   do ib = 1, nb
      queue(:,:,ib) = matmul(tmat, v(:,:,ib))
   enddo

   !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iib,iik,iz,kdw,kup,bdw,bup,kfrac,bfrac,obb1,obb2) SCHEDULE(static)
   do iib = 1, npb
      bdw   = bmap(iib)%idw
      bup   = bmap(iib)%iup
      bfrac = bmap(iib)%wgt
      do iik = 1, npk
         kdw   = kmap(iik)%idw
         kup   = kmap(iik)%iup
         kfrac = kmap(iik)%wgt
         do iz = 1, nz
            obb1 = bfrac*queue(iz,kup,bup) + (1.0_dp - bfrac)*queue(iz,kup,bdw)
            obb2 = bfrac*queue(iz,kdw,bup) + (1.0_dp - bfrac)*queue(iz,kdw,bdw)
            ev(iz,iik,iib) = kfrac*obb1 + (1.0_dp - kfrac)*obb2
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO

end subroutine expected_value


subroutine bellman_maximize(beeta, profit, ev, vnew, gidx_k, gidx_b)
   !------------------------------------------------------------------------------
   ! Full maximization over next period's capital and cash at every state.
   !
   ! The choices are searched with cash in the outer loop and capital in the inner
   ! loop, and only a strict improvement replaces the incumbent.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in)  :: beeta
   real(dp), intent(in)  :: profit(nz,nk,nb,npk,npb)
   real(dp), intent(in)  :: ev(nz,npk,npb)
   real(dp), intent(out) :: vnew(nz,nk,nb)
   integer,  intent(out) :: gidx_k(nz,nk,nb), gidx_b(nz,nk,nb)

   real(dp) :: x
   integer  :: iz, ik, ib, iik, iib

   !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ib,iib,iik,ik,iz,x) SCHEDULE(static)
   do ib = 1, nb
      vnew(:,:,ib)   = -huge(0.0_dp)
      gidx_k(:,:,ib) = 1
      gidx_b(:,:,ib) = 1
      do iib = 1, npb
         do iik = 1, npk
            do ik = 1, nk
               do iz = 1, nz
                  x = beeta*ev(iz,iik,iib) + profit(iz,ik,ib,iik,iib)
                  if (x > vnew(iz,ik,ib)) then
                     vnew(iz,ik,ib)   = x
                     gidx_k(iz,ik,ib) = iik
                     gidx_b(iz,ik,ib) = iib
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO

end subroutine bellman_maximize


subroutine howard_improve(beeta, profit, ev, gidx_k, gidx_b, vnew)
   !------------------------------------------------------------------------------
   ! One value update holding the policy fixed at (gidx_k, gidx_b).
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in)  :: beeta
   real(dp), intent(in)  :: profit(nz,nk,nb,npk,npb)
   real(dp), intent(in)  :: ev(nz,npk,npb)
   integer,  intent(in)  :: gidx_k(nz,nk,nb), gidx_b(nz,nk,nb)
   real(dp), intent(out) :: vnew(nz,nk,nb)

   integer :: iz, ik, ib

   do ib = 1, nb
      do ik = 1, nk
         do iz = 1, nz
            vnew(iz,ik,ib) = beeta*ev(iz,gidx_k(iz,ik,ib),gidx_b(iz,ik,ib)) &
                           + profit(iz,ik,ib,gidx_k(iz,ik,ib),gidx_b(iz,ik,ib))
         enddo
      enddo
   enddo

end subroutine howard_improve


subroutine statdist(kpol, bpol, tmat, kg, bg, kpg, bpg)
   !------------------------------------------------------------------------------
   ! Stationary distribution of firms over (z, k, b). Called only when dodist == 1.
   !
   ! The distribution lives on the fine (npk x npb) grid. Firms move exactly as they
   ! do in the simulation: the policies are interpolated between the points of the
   ! coarse state grid. The resulting (k', b') is then split between the neighboring
   ! points of the fine grid, with weights that preserve its mean. The distribution
   ! is iterated forward with tmat until it stops moving.
   !
   ! Writes Outputcomp/dist.asc: k, b, then one column per shock state.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   implicit none

   real(dp), intent(in) :: kpol(nz,nk,nb), bpol(nz,nk,nb), tmat(nz,nz)
   real(dp), intent(in) :: kg(nk), bg(nb), kpg(npk), bpg(npb)

   integer,  parameter :: distmax = 20000
   real(dp), parameter :: disttol = 1.0e-10_dp

   real(dp), external :: bilinear

   real(dp), allocatable :: mew(:,:,:), mew_new(:,:,:)
   real(dp), allocatable :: wk(:,:,:), wb(:,:,:)             ! weight on the upper fine grid point
   integer,  allocatable :: k1(:,:,:), k2(:,:,:)             ! fine grid points around k'
   integer,  allocatable :: b1(:,:,:), b2(:,:,:)             ! fine grid points around b'
   real(dp) :: kfrac, bfrac, kprime, bprime, disterr, mass, w, mu_b
   real(dp) :: margb(npb), margk(npk)
   integer  :: iz, ik, ib, ize, id, idklo, idkhi, idblo, idbhi
   character(len=100) :: fmt

   allocate(mew(nz,npk,npb), mew_new(nz,npk,npb))
   allocate(wk(nz,npk,npb), wb(nz,npk,npb))
   allocate(k1(nz,npk,npb), k2(nz,npk,npb), b1(nz,npk,npb), b2(nz,npk,npb))

   ! Where a firm at each point of the fine grid goes
   do ib = 1, npb
      call pick(bpg(ib), bg, idblo, idbhi, nb, bfrac)
      do ik = 1, npk
         call pick(kpg(ik), kg, idklo, idkhi, nk, kfrac)
         do iz = 1, nz
            kprime = bilinear(kpol, iz, idklo, idkhi, kfrac, idblo, idbhi, bfrac)
            bprime = bilinear(bpol, iz, idklo, idkhi, kfrac, idblo, idbhi, bfrac)
            call pick(kprime, kpg, k1(iz,ik,ib), k2(iz,ik,ib), npk, wk(iz,ik,ib))
            call pick(bprime, bpg, b1(iz,ik,ib), b2(iz,ik,ib), npb, wb(iz,ik,ib))
         enddo
      enddo
   enddo

   mew = 1.0_dp/real(size(mew), dp)
   disterr = 1.0_dp

   do id = 1, distmax
      mew_new = 0.0_dp
      do ib = 1, npb
         do ik = 1, npk
            do iz = 1, nz
               mass = mew(iz,ik,ib)
               if (mass > 0.0_dp) then
                  kfrac = wk(iz,ik,ib)
                  bfrac = wb(iz,ik,ib)
                  idklo = k1(iz,ik,ib);  idkhi = k2(iz,ik,ib)
                  idblo = b1(iz,ik,ib);  idbhi = b2(iz,ik,ib)
                  do ize = 1, nz
                     w = tmat(iz,ize)*mass
                     mew_new(ize,idklo,idblo) = mew_new(ize,idklo,idblo) + w*(1.0_dp-kfrac)*(1.0_dp-bfrac)
                     mew_new(ize,idkhi,idblo) = mew_new(ize,idkhi,idblo) + w*kfrac*(1.0_dp-bfrac)
                     mew_new(ize,idklo,idbhi) = mew_new(ize,idklo,idbhi) + w*(1.0_dp-kfrac)*bfrac
                     mew_new(ize,idkhi,idbhi) = mew_new(ize,idkhi,idbhi) + w*kfrac*bfrac
                  enddo
               endif
            enddo
         enddo
      enddo
      disterr = sum(abs(mew - mew_new))
      mew = mew_new
      if (disterr < disttol) exit
   enddo

   where (mew < 1.0e-20_dp) mew = 0.0_dp
   mew = mew/sum(mew)     ! get rid of rounding error

   if (disterr < disttol) then
      write(*,"(' Stationary distribution converged in ',i6,' iterations.')") id
   else
      write(*,"(' WARNING: stationary distribution did NOT converge. Error = ',es12.4)") disterr
   endif

   ! A few summary numbers, to compare with the simulated moments
   margb = sum(sum(mew,1),1)
   margk = sum(sum(mew,3),1)
   mu_b  = sum(margb*bpg)
   write(*,"(' Stationary distribution: mean cash/k        = ',f12.6)") mu_b
   write(*,"(' Stationary distribution: variance of cash/k = ',f12.6)") sum(margb*bpg**2.0_dp) - mu_b**2.0_dp
   write(*,"(' Stationary distribution: mean capital       = ',f12.6)") sum(margk*kpg)
   write(*,"(' Stationary distribution: mass at b = 0      = ',f12.6)") margb(1)
   write(*,"(' Stationary distribution: mass at b = xi     = ',f12.6)") margb(npb)
   write(*,"(' Stationary distribution: mass at lowest k   = ',f12.6)") margk(1)
   write(*,"(' Stationary distribution: mass at highest k  = ',f12.6)") margk(npk)

   ! Same layout as the policy files: k, b, then one column per shock state
   write(fmt,'(A,I0,A)') '(1x,2f12.4,1x,', nz, 'es18.8)'
   open(19, file='Outputcomp/dist.asc', status='replace')
   do ik = 1, npk
      do ib = 1, npb
         write(19, fmt) kpg(ik), bpg(ib), mew(:,ik,ib)
      enddo
   enddo
   close(19)

   deallocate(mew, mew_new)
   deallocate(wk, wb)
   deallocate(k1, k2, b1, b2)

end subroutine statdist


subroutine printstatespaces(zg, tmat, kg, bg, kpg, bpg)
   !------------------------------------------------------------------------------
   ! Writes the grids and the transition matrix to Outputcomp/statespaces.txt.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in) :: zg(nz), tmat(nz,nz), kg(nk), bg(nb), kpg(npk), bpg(npb)

   integer, parameter :: iunit = 77
   integer :: iz

   open(iunit, file='Outputcomp/statespaces.txt', status='replace')
   write(iunit,*) '======================== profit shock grid =============================='
   write(iunit,"(f20.14)") zg
   write(iunit,*) '============ transition matrix (row = from, column = to) ================'
   do iz = 1, nz
      write(iunit,"(50f10.6)") tmat(iz,:)
   enddo
   write(iunit,*) ' capital state space'
   write(iunit,"(1x,f20.4)") kg
   write(iunit,*) ' capital policy space'
   write(iunit,"(1x,f20.4)") kpg
   write(iunit,*) ' cash state space'
   write(iunit,"(1x,f20.4)") bg
   write(iunit,*) ' cash policy space'
   write(iunit,"(1x,f20.4)") bpg
   close(iunit)

end subroutine printstatespaces


subroutine printpolicies(v, kpol, bpol, dpol, kg, bg)
   !------------------------------------------------------------------------------
   ! Writes the value function and the policies to Outputcomp/. Each row is a
   ! (k, b) state: k, b, then one column per shock state.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in) :: v(nz,nk,nb), kpol(nz,nk,nb), bpol(nz,nk,nb), dpol(nz,nk,nb)
   real(dp), intent(in) :: kg(nk), bg(nb)

   character(len=100) :: fmt

   write(fmt,'(A,I0,A)') '(1x,2f12.2,1x,', nz, 'f18.4)'

   call writeblock('Outputcomp/v.asc', v)
   call writeblock('Outputcomp/k.asc', kpol)
   call writeblock('Outputcomp/b.asc', bpol)
   call writeblock('Outputcomp/d.asc', dpol)

contains

   subroutine writeblock(filename, f)
      character(len=*), intent(in) :: filename
      real(dp), intent(in) :: f(nz,nk,nb)
      integer :: ik, ib

      open(14, file=filename, status='replace')
      do ik = 1, nk
         do ib = 1, nb
            write(14, fmt) kg(ik), bg(ib), f(:,ik,ib)
         enddo
      enddo
      close(14)
   end subroutine writeblock

end subroutine printpolicies
