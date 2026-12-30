subroutine simpanel(v, cpol, ipol, dpol, cg, zg, tmat)
   !------------------------------------------------------------------------------
   ! Simulates the panel of firms. The shock moves on its grid according to the
   ! transition matrix; cash moves off its grid, with the value and the policies
   ! interpolated linearly in cash.
   !
   ! tmat(j,i) is the probability of moving from shock state i to shock state j.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   implicit none

   real(dp), intent(in) :: v(nc,nz), cpol(nc,nz), ipol(nc,nz), dpol(nc,nz)
   real(dp), intent(in) :: cg(nc), zg(nz), tmat(nz,nz)

   real(dp) :: erg_dist(nz,nz), cdf_wgt(nz), phatcdf(nz,nz)
   real(dp) :: cold, cfrac
   integer, allocatable :: ls(:,:)
   integer  :: iz, ifi, iti, pickc, izold, idclo, idchi

   allocate(ls(nYears+1,nFirms))

   ! Unconditional cdf of the shock, from the ergodic distribution
   erg_dist = transpose(tmat)
   do iti = 1, 100
      erg_dist = matmul(erg_dist, transpose(tmat))
   enddo

   cdf_wgt = erg_dist(1,:)
   do iz = 2, nz
      cdf_wgt(iz) = cdf_wgt(iz) + cdf_wgt(iz-1)
   enddo

   ! Conditional cdf of the shock: phatcdf(i,j) = Prob(next state <= j | current state i)
   phatcdf = transpose(tmat)
   do iz = 2, nz
      phatcdf(:,iz) = phatcdf(:,iz) + phatcdf(:,iz-1)
   enddo

   crosssection: do ifi = 1, nFirms

      ! Starting shock state, from the unconditional distribution
      ls(1,ifi) = nz
      do iz = 1, nz
         if (draws(1,ifi) - cdf_wgt(iz) < 0.0_dp) then
            ls(1,ifi) = iz
            exit
         endif
      enddo

      ! Starting cash: the cash policy at a randomly chosen cash state
      pickc = min(int(nc*start_c(ifi)) + 1, nc)
      cold  = cpol(pickc,ls(1,ifi))

      timeseries: do iti = 1, nYears

         izold = ls(iti,ifi)

         ! Next period's shock state
         ls(iti+1,ifi) = nz
         do iz = 1, nz
            if (draws(iti+1,ifi) - phatcdf(izold,iz) < 0.0_dp) then
               ls(iti+1,ifi) = iz
               exit
            endif
         enddo

         ! Value and policies at today's cash and shock
         call pick(cold, cg, idclo, idchi, nc, cfrac)

         simdata(iti,ifi)%v = cfrac*v(idchi,izold)    + (1.0_dp - cfrac)*v(idclo,izold)
         simdata(iti,ifi)%i = cfrac*ipol(idchi,izold) + (1.0_dp - cfrac)*ipol(idclo,izold)
         simdata(iti,ifi)%c = cfrac*cpol(idchi,izold) + (1.0_dp - cfrac)*cpol(idclo,izold)
         simdata(iti,ifi)%d = cfrac*dpol(idchi,izold) + (1.0_dp - cfrac)*dpol(idclo,izold)
         simdata(iti,ifi)%z = zg(ls(iti+1,ifi))

         cold = simdata(iti,ifi)%c

      enddo timeseries
   enddo crosssection

   if (printfiles == 1) then
      open(unit=262, file='Outputcomp/simdata.txt')
      do ifi = 1, nFirms
         do iti = 1, nYears
            write(262,"(2i6,20f18.3)") ifi, iti, simdata(iti,ifi)%v, simdata(iti,ifi)%c, &
               simdata(iti,ifi)%i, simdata(iti,ifi)%d, simdata(iti,ifi)%z
         enddo
      enddo
      close(262)
   endif

   deallocate(ls)

end subroutine simpanel


subroutine pick(x, grid, idlo, idhi, n, frac)
   !------------------------------------------------------------------------------
   ! Brackets x on an increasing grid: grid(idlo) <= x <= grid(idhi), with frac the
   ! weight on the upper point. A point within eps of a grid point is put on it.
   !------------------------------------------------------------------------------
   use datatype
   implicit none

   integer,  intent(in)  :: n
   real(dp), intent(in)  :: x, grid(n)
   integer,  intent(out) :: idlo, idhi
   real(dp), intent(out) :: frac

   ! NOTE: a single precision constant. Writing 1.0e-6_dp changes its last digits.
   real(dp), parameter :: eps = 1.0e-6
   integer :: ii

   idlo = 1
   do ii = n, 1, -1
      if (abs(x - grid(ii)) < eps .or. x > grid(ii)) then
         idlo = ii
         exit
      endif
   enddo

   if (idlo < n) then
      idhi = idlo + 1
      frac = abs(x - grid(idlo))/abs(grid(idhi) - grid(idlo))
   else
      idhi = n
      frac = 1.0_dp
   endif

end subroutine pick
