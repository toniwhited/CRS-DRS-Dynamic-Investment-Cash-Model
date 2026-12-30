subroutine simpanel(v, kpol, bpol, dpol, zg, kg, bg, tmat)
   !------------------------------------------------------------------------------
   ! Simulates the panel of firms. The shock moves on its grid according to the
   ! transition matrix; capital and cash move off their grids, with the value and
   ! the policies interpolated linearly in capital and in cash.
   !
   ! tmat(i,j) is the probability of moving from shock state i to shock state j.
   !
   ! Each firm-year stores the capital and cash chosen that year together with the
   ! shock that arrives with them, so k, b and z in one record are dated the same.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   implicit none

   real(dp), intent(in) :: v(nz,nk,nb), kpol(nz,nk,nb), bpol(nz,nk,nb), dpol(nz,nk,nb)
   real(dp), intent(in) :: zg(nz), kg(nk), bg(nb), tmat(nz,nz)

   real(dp), external :: bilinear

   real(dp) :: erg_dist(nz,nz), cdf_wgt(nz), phatcdf(nz,nz)
   real(dp) :: kold, bold, kfrac, bfrac
   integer, allocatable :: ls(:,:)
   integer  :: iz, ifi, iti, pickk, pickb, izold
   integer  :: idklo, idkhi, idblo, idbhi

   allocate(ls(nYears+1,nFirms))

   ! Unconditional cdf of the shock, from the ergodic distribution
   erg_dist = tmat
   do iti = 1, 100
      erg_dist = matmul(erg_dist, tmat)
   enddo

   cdf_wgt = erg_dist(1,:)
   do iz = 2, nz
      cdf_wgt(iz) = cdf_wgt(iz) + cdf_wgt(iz-1)
   enddo

   ! Conditional cdf of the shock: phatcdf(i,j) = Prob(next state <= j | current state i)
   phatcdf = tmat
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

      ! Starting capital and cash: the policies at a randomly chosen state
      pickk = min(int(nk*start_k(ifi)) + 1, nk)
      pickb = min(int(nb*start_b(ifi)) + 1, nb)
      kold  = kpol(ls(1,ifi),pickk,pickb)
      bold  = bpol(ls(1,ifi),pickk,pickb)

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

         ! Value and policies at today's capital, cash and shock
         call pick(kold, kg, idklo, idkhi, nk, kfrac)
         call pick(bold, bg, idblo, idbhi, nb, bfrac)

         simdata(iti,ifi)%v = bilinear(v,    izold, idklo, idkhi, kfrac, idblo, idbhi, bfrac)
         simdata(iti,ifi)%k = bilinear(kpol, izold, idklo, idkhi, kfrac, idblo, idbhi, bfrac)
         simdata(iti,ifi)%b = bilinear(bpol, izold, idklo, idkhi, kfrac, idblo, idbhi, bfrac)
         simdata(iti,ifi)%d = bilinear(dpol, izold, idklo, idkhi, kfrac, idblo, idbhi, bfrac)
         simdata(iti,ifi)%z = zg(ls(iti+1,ifi))

         kold = simdata(iti,ifi)%k
         bold = simdata(iti,ifi)%b

      enddo timeseries
   enddo crosssection

   if (printfiles == 1) then
      open(unit=262, file='Outputcomp/simdata.txt', status='replace')
      do ifi = 1, nFirms
         do iti = 1, nYears
            write(262,"(2i6,5f18.3)") ifi, iti, simdata(iti,ifi)%v, simdata(iti,ifi)%k, &
               simdata(iti,ifi)%b, simdata(iti,ifi)%d, simdata(iti,ifi)%z
         enddo
      enddo
      close(262)
   endif

   deallocate(ls)

end subroutine simpanel


function bilinear(f, iz, idklo, idkhi, kfrac, idblo, idbhi, bfrac) result(val)
   !------------------------------------------------------------------------------
   ! Bilinear interpolation of f in (k, b) at shock state iz, given the brackets
   ! and weights from pick.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   implicit none

   real(dp), intent(in) :: f(nz,nk,nb), kfrac, bfrac
   integer,  intent(in) :: iz, idklo, idkhi, idblo, idbhi
   real(dp) :: val

   real(dp) :: f1, f2

   f1  = bfrac*f(iz,idkhi,idbhi) + (1.0_dp - bfrac)*f(iz,idkhi,idblo)
   f2  = bfrac*f(iz,idklo,idbhi) + (1.0_dp - bfrac)*f(iz,idklo,idblo)
   val = kfrac*f1 + (1.0_dp - kfrac)*f2

end function bilinear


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

   real(dp), parameter :: eps = 1.0e-6_dp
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
