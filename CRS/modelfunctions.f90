!==============================================================================
! Pieces of the model solution:
!
!   tauchen          : shock grid and transition matrix
!   makegrids        : investment and cash grids
!   build_interp_map : brackets and weights for interpolating between two grids
!   expected_value   : expected value next period, on the cash choice grid
!   bellman_maximize : one full maximization step
!   howard_improve   : one value update holding the policy fixed
!   printstatespaces : writes the grids to Outputcomp/
!   printpolicies    : writes the value function and policies to Outputcomp/
!==============================================================================

subroutine tauchen(rho_z, sigma2_z, mu, ennz, m, z, trans)
   !------------------------------------------------------------------------------
   ! Tauchen's method for the AR(1) process
   !
   !    z - mu = rho_z*(z(-1) - mu) + eps,     eps ~ N(0, sigma2_z)
   !
   ! The grid spans m unconditional standard deviations on each side of mu.
   ! trans(i,j) is the probability of moving from z(i) to z(j).
   !
   ! AUTHOR: Toni Whited, 2004. Modified 2022.
   !------------------------------------------------------------------------------
   use datatype
   implicit none

   real(dp), intent(in)  :: rho_z, sigma2_z, mu, m
   integer,  intent(in)  :: ennz
   real(dp), intent(out) :: z(ennz), trans(ennz,ennz)

   real(dp) :: sig_z, sig_eps      ! unconditional and innovation standard deviations
   real(dp) :: w, binhi, binlo     ! grid step and bin endpoints
   integer  :: iz, izz

   sig_eps = sqrt(sigma2_z)
   sig_z   = sqrt(sigma2_z/(1.0_dp - rho_z**2.0_dp))

   ! The grid is built centered at zero and shifted by mu at the end.
   do iz = 1, ennz
      z(iz) = -m*sig_z + (2.0_dp*m*sig_z*real(iz-1, dp))/real(ennz-1, dp)
   enddo
   w = z(2) - z(1)

   do iz = 1, ennz
      do izz = 1, ennz
         binhi = (z(izz) - rho_z*z(iz) + w/2.0_dp)/sig_eps
         binlo = (z(izz) - rho_z*z(iz) - w/2.0_dp)/sig_eps
         if (izz == 1) then
            trans(iz,izz) = 0.5_dp*(1.0_dp + erf(binhi/sqrt(2.0_dp)))
         else if (izz == ennz) then
            trans(iz,izz) = 1.0_dp - (0.5_dp*(1.0_dp + erf(binlo/sqrt(2.0_dp))))
         else
            trans(iz,izz) = 0.5_dp*(1.0_dp + erf(binhi/sqrt(2.0_dp))) - (0.5_dp*(1.0_dp + erf(binlo/sqrt(2.0_dp))))
         endif
      enddo
   enddo

   z = z + mu

end subroutine tauchen


subroutine makegrids(params, rf, zg, ig, cg, cpg)
   !------------------------------------------------------------------------------
   ! Investment and cash grids.
   !
   ! Investment: ni evenly spaced points centered on delta, the rate that holds
   !    capital constant. The half-width is 1.25 times the response of investment
   !    to the highest shock implied by the first-order condition, so the grid
   !    moves with the parameters. The bottom is never above zero.
   !
   ! Cash to capital: evenly spaced from 0 to cmax, on nc points for the state
   !    and ncp points for the choice.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in)  :: params(nop), rf, zg(nz)
   real(dp), intent(out) :: ig(ni), cg(nc), cpg(ncp)

   real(dp), parameter :: cmax = 0.7_dp      ! top of the cash grid
   real(dp) :: psi, delta, rho, zbar, up, down, i_max, i_min
   integer  :: ii, ic

   psi   = params(1)
   delta = params(2)
   rho   = params(4)

   ! Unconditional mean of z in levels: log z has mean mu and variance sigma^2/(1-rho^2).
   zbar  = exp(params(3) + 0.5_dp*params(5)**2/(1.0_dp - rho**2))

   up    = 1.25_dp*rho*(zg(nz) - zbar)/(psi*(1.0_dp + rf - rho))
   i_max = delta + up
   i_min = min(0.0_dp, delta - up)

   do ii = 1, ni
      ig(ii) = i_min + (i_max - i_min)*real(ii-1, dp)/real(ni-1, dp)
   enddo

   up   = 5.0_dp*delta
   down = 4.0_dp*delta   
   i_max = delta + up                                    
   i_min = delta - up                                    
   do ii = 1, ni                                                    
      ig(ii) = i_min + (i_max - i_min)*real(ii-1, dp)/real(ni-1, dp)
   enddo                                                             

   do ic = 1, nc
      cg(ic) = real(ic-1, dp)*cmax/real(nc-1, dp)
   enddo

   do ic = 1, ncp
      cpg(ic) = real(ic-1, dp)*cmax/real(ncp-1, dp)
   enddo

end subroutine makegrids


subroutine build_interp_map(src_grid, nsrc, tgt_grid, ntgt, imap)
   !------------------------------------------------------------------------------
   ! For each point of tgt_grid, finds the bracketing interval of src_grid and the
   ! weight on its upper point. Works for any increasing grid, uniform or not.
   !------------------------------------------------------------------------------
   use datatype
   implicit none

   integer,  intent(in)  :: nsrc, ntgt
   real(dp), intent(in)  :: src_grid(nsrc), tgt_grid(ntgt)
   type(interp_map), intent(out) :: imap(ntgt)

   integer  :: it, is, idw
   real(dp) :: x

   do it = 1, ntgt
      x = tgt_grid(it)

      ! Search from the top for the bracketing interval
      idw = 1
      do is = nsrc, 1, -1
         if (x >= src_grid(is)) then
            idw = is
            exit
         endif
      enddo
      idw = min(idw, nsrc - 1)

      imap(it)%idw = idw
      imap(it)%iup = idw + 1
      imap(it)%wgt = (x - src_grid(idw))/(src_grid(idw+1) - src_grid(idw))
   enddo

end subroutine build_interp_map


subroutine expected_value(v, tmat, cmap, ev)
   !------------------------------------------------------------------------------
   ! Expected value next period, E[v(c',z') | z], interpolated from the cash state
   ! grid to the cash choice grid. tmat(j,i) = Prob(z' = j | z = i).
   !
   ! This is per unit of next period's capital. The Bellman equation multiplies it
   ! by capital growth, (1 - delta + i).
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in)  :: v(nc,nz), tmat(nz,nz)
   type(interp_map), intent(in) :: cmap(ncp)
   real(dp), intent(out) :: ev(ncp,nz)

   real(dp) :: queue(nc,nz), wgt
   integer  :: iz, icp, idw, iup

   queue = matmul(v, tmat)

   if (nc == ncp) then
      ev(1:nc,:) = queue
   else
      do iz = 1, nz
         do icp = 1, ncp
            idw = cmap(icp)%idw
            iup = cmap(icp)%iup
            wgt = cmap(icp)%wgt
            ev(icp,iz) = (1.0_dp - wgt)*queue(idw,iz) + wgt*queue(iup,iz)
         enddo
      enddo
   endif

end subroutine expected_value


subroutine bellman_maximize(beeta, payoff, ev, growth, vnew, gidx_c, gidx_i)
   !------------------------------------------------------------------------------
   ! Full maximization over next period's cash and investment at every state.
   !
   ! The choices are searched with cash in the outer loop and investment in the
   ! inner loop, and only a strict improvement replaces the incumbent. That order
   ! settles ties, so it is part of the answer.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in)    :: beeta
   real(dp), intent(in)    :: payoff(ni,nc,ncp,nz)
   real(dp), intent(in)    :: ev(ncp,nz), growth(ni)
   real(dp), intent(out)   :: vnew(nc,nz)
   integer,  intent(inout) :: gidx_c(nc,nz), gidx_i(nc,nz)

   integer  :: ic, icp, ii, iz, bestc, besti
   real(dp) :: x, best

   !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iz,icp,ic,ii,x,best,bestc,besti) SCHEDULE(static)
   do iz = 1, nz
      vnew(:,iz) = -huge(0.0_dp)
      do icp = 1, ncp
         do ic = 1, nc
            best  = vnew(ic,iz)
            bestc = gidx_c(ic,iz)
            besti = gidx_i(ic,iz)
            do ii = 1, ni
               x = beeta*(ev(icp,iz)*growth(ii)) + payoff(ii,ic,icp,iz)
               if (x > best) then
                  best  = x
                  bestc = icp
                  besti = ii
               endif
            enddo
            vnew(ic,iz)   = best
            gidx_c(ic,iz) = bestc
            gidx_i(ic,iz) = besti
         enddo
      enddo
   enddo
   !$OMP END PARALLEL DO

end subroutine bellman_maximize


subroutine howard_improve(beeta, payoff, ev, growth, gidx_c, gidx_i, vnew)
   !------------------------------------------------------------------------------
   ! One Howard step: updates the value function holding the policy fixed.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in)  :: beeta
   real(dp), intent(in)  :: payoff(ni,nc,ncp,nz)
   real(dp), intent(in)  :: ev(ncp,nz), growth(ni)
   integer,  intent(in)  :: gidx_c(nc,nz), gidx_i(nc,nz)
   real(dp), intent(out) :: vnew(nc,nz)

   integer :: ic, iz, icp, ii

   do iz = 1, nz
      do ic = 1, nc
         icp = gidx_c(ic,iz)
         ii  = gidx_i(ic,iz)
         vnew(ic,iz) = beeta*(ev(icp,iz)*growth(ii)) + payoff(ii,ic,icp,iz)
      enddo
   enddo

end subroutine howard_improve


subroutine printstatespaces(cg, ig, cpg, zg)
   !------------------------------------------------------------------------------
   ! Writes the grids to Outputcomp/statespaces.txt, cg.txt and zg.txt.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in) :: cg(nc), ig(ni), cpg(ncp), zg(nz)

   integer, parameter :: iunit = 77

   open(iunit, file='Outputcomp/statespaces.txt', status='replace')
   write(iunit,*) '============================================='
   write(iunit,*) '           State Space Grids'
   write(iunit,*) '============================================='
   write(iunit,*) ''
   write(iunit,*) 'Cash grid (cg), size =', nc
   write(iunit,'(f12.4)') cg
   write(iunit,*) ''
   write(iunit,*) 'Investment grid (ig), size =', ni
   write(iunit,'(f12.4)') ig
   write(iunit,*) ''
   write(iunit,*) 'Cash policy grid (cpg), size =', ncp
   write(iunit,'(f12.4)') cpg
   write(iunit,*) ''
   write(iunit,*) 'Shock grid (zg), size =', nz
   write(iunit,'(f12.4)') zg
   write(iunit,*) ''
   write(iunit,*) '============================================='
   close(iunit)

   open(iunit, file='Outputcomp/cg.txt', status='replace')
   write(iunit,'(f12.4)') cg
   close(iunit)

   open(iunit, file='Outputcomp/zg.txt', status='replace')
   write(iunit,'(f12.4)') zg
   close(iunit)

end subroutine printstatespaces


subroutine printpolicies(v, cpol, ipol, dpol, cg, zg)
   !------------------------------------------------------------------------------
   ! Writes the value function and the policies to Outputcomp/.
   !    policies.txt                 : everything, laid out for reading
   !    v.txt, c.txt, d.txt, i.txt   : one row per shock state, for other programs
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in) :: v(nc,nz), cpol(nc,nz), ipol(nc,nz), dpol(nc,nz)
   real(dp), intent(in) :: cg(nc), zg(nz)

   integer, parameter :: iunit = 78
   integer :: iz

   open(iunit, file='Outputcomp/policies.txt', status='replace')
   write(iunit,*) '============================================='
   write(iunit,*) '           Model Answer'
   write(iunit,*) '============================================='
   write(iunit,*) ''
   write(iunit,*) 'Grid dimensions:'
   write(iunit,*) '  nc  (cash state grid)  =', nc
   write(iunit,*) '  ncp (cash policy grid) =', ncp
   write(iunit,*) '  ni  (investment grid)  =', ni
   write(iunit,*) '  nz  (shock grid)       =', nz
   write(iunit,*) ''
   call writeblock('           Value Function v(c,z)',      v)
   call writeblock('           Cash Policy c''(c,z)',       cpol)
   call writeblock('           Investment Policy i(c,z)',   ipol)
   call writeblock('           Dividend Policy d(c,z)',     dpol)
   write(iunit,*) '============================================='
   close(iunit)

   open(4, file='Outputcomp/v.txt', status='replace')
   open(3, file='Outputcomp/c.txt', status='replace')
   open(7, file='Outputcomp/d.txt', status='replace')
   open(8, file='Outputcomp/i.txt', status='replace')
   do iz = 1, nz
      write(4,'(f10.4,6x,100f16.3)') zg(iz), v(:,iz)
      write(3,'(f10.4,6x,100f16.3)') zg(iz), cpol(:,iz)
      write(7,'(f10.4,6x,100f16.3)') zg(iz), dpol(:,iz)
      write(8,'(f10.4,6x,100f16.3)') zg(iz), ipol(:,iz)
   enddo
   close(4)
   close(3)
   close(7)
   close(8)

contains

   subroutine writeblock(title, x)
      ! One table: rows are cash states, columns are shock states.
      character(len=*), intent(in) :: title
      real(dp), intent(in) :: x(nc,nz)
      integer :: ic

      write(iunit,*) '============================================='
      write(iunit,*) title
      write(iunit,*) '============================================='
      write(iunit,*) 'Rows = cash states, Columns = shock states'
      write(iunit,'(a12,100f12.4)') 'z ->', zg
      do ic = 1, nc
         write(iunit,'(f12.3,100f12.4)') cg(ic), x(ic,:)
      enddo
      write(iunit,*) ''
   end subroutine writeblock

end subroutine printpolicies
