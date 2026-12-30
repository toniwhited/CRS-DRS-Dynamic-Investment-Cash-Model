!==============================================================================
! Estimation routines:
!
!   fcn              : the GMM objective function that simulated annealing minimizes
!   readdatamoments  : reads the data moments
!   readweightmatrix : reads a covariance matrix of the data moments
!   stderr           : standard errors, moment t-statistics and sensitivity
!   grad             : Jacobian of the simulated moments
!==============================================================================

subroutine fcn(p, funcopt, func)
   !------------------------------------------------------------------------------
   ! The GMM objective function: the weighted sum of squared differences between
   ! the data moments and the simulated moments.
   !
   !   p        [IN]  : parameter vector
   !   funcopt  [IN]  : the lowest function value so far
   !   func     [OUT] : the objective function
   !
   ! Whenever func is below funcopt, the moments are written to Output/moments.txt
   ! and the parameters to Output/estfil.txt and Input/estfil.txt.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use pickmoments
   implicit none

   real(dp), intent(in)  :: p(nop)
   real(dp), intent(in)  :: funcopt
   real(dp), intent(out) :: func

   real(dp) :: simmoms(nmom), datamoms(nmom), momdiff(nmom), wmomdiff(nmom)
   real(dp) :: covmx(nmom,nmom), weight(nmom,nmom)
   integer  :: ii, jj, cluster

   call readdatamoments(datamoms)

   !============= Weight matrix =============
   cluster = 1
   if (complicated == 1 .or. complicated == 2) cluster = 0
   call readweightmatrix(cluster, covmx)

   weight = 0.0_dp
   call findinv(covmx, weight, nmom, errcode)

   if (complicated == 2) then
      weight = 0.0_dp
      do ii = 1, nmom
         weight(ii,ii) = 1.0_dp/covmx(ii,ii)
      enddo
   endif
   weight(1,1) = weight(1,1)*10.0_dp
   weight(7,7) = weight(7,7)*100.0_dp

   !============= Simulated moments =============
   errcode = 0
   call valfun(p, simmoms)

   if (errcode == 0) then

      momdiff  = datamoms - simmoms
      wmomdiff = matmul(weight, momdiff)
      func     = sum(momdiff*wmomdiff)

      if (isnan(func)) func = maxfunc

      ! Write output if we have a new optimum
      if (func < funcopt .or. nfcnev == 0) then
         open(unit=15, file="Output/moments.txt")
         write(15,*) "                                     Simulated                    Data      "
         do jj = 1, nmom
            write(15,"(a19,2x,2f30.11)") amomname(pickout(jj)), simmoms(jj), datamoms(jj)
         enddo
         write(15,*) "Parameter values "
         do jj = 1, nop
            write(15,"(a19,2x,f35.16)") pname(jj), p(jj)
         enddo
         write(15,"('GMM function value = ',f30.11)") func
         write(15,*) " Moment difference    Weighted difference "
         do jj = 1, nmom
            write(15,"(2f30.11)") momdiff(jj), wmomdiff(jj)
         enddo
         close(unit=15)

         open(unit=66, file="Output/estfil.txt")
         do ii = 1, nop
            write(66,*) p(ii)
         enddo
         close(unit=66)

         ! The same parameters for the evaluation program, which reads them from Input/
         open(unit=66, file="Input/estfil.txt")
         do ii = 1, nop
            write(66,*) p(ii)
         enddo
         close(unit=66)
      endif

   else
      func = maxfunc
   endif

   if (func <= 0.0_dp) func = maxfunc

end subroutine fcn


subroutine readdatamoments(datamoms)
   !------------------------------------------------------------------------------
   ! Reads the data moments from Datfils/mom.asc and keeps the ones in pickout.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use pickmoments
   implicit none

   real(dp), intent(out) :: datamoms(nmom)

   real(dp) :: allmoms(numinfl)
   integer  :: ii

   allmoms = 0.0_dp
   open(unit=1253, file="Datfils/mom.asc")
   do ii = 1, numinfl
      read(1253,*) allmoms(ii)
   enddo
   close(unit=1253)

   datamoms = allmoms(pickout)

end subroutine readdatamoments


subroutine readweightmatrix(cluster, covmx)
   !------------------------------------------------------------------------------
   ! Reads a covariance matrix of the data moments and keeps the rows and columns
   ! in pickout.
   !
   !   cluster = 1 : Datfils/covmx.asc   (clustered)
   !   cluster = 0 : Datfils/Wcovmx.asc  (within)
   !
   ! Stops if the file has more than numinfl rows or the matrix is not symmetric.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use pickmoments
   implicit none

   integer,  intent(in)  :: cluster
   real(dp), intent(out) :: covmx(nmom,nmom)

   real(dp) :: iweightread(numinfl,numinfl), extra
   integer  :: ii, jj, ios
   character(len=60) :: covfil

   if (cluster == 1) then
      covfil = "Datfils/covmx.asc"
   else
      covfil = "Datfils/Wcovmx.asc"
   endif

   open(unit=62, file=trim(covfil), status="old")
   do ii = 1, numinfl
      read(62,*) iweightread(:,ii)
   enddo
   ! Make sure the file holds exactly numinfl rows: one more read must hit end of file.
   read(62,*,iostat=ios) extra
   close(unit=62)
   if (ios == 0) then
      write(*,*) "ERROR: ", trim(covfil), " has more than ", numinfl, " rows."
      stop 1
   endif

   ! A covariance matrix must be symmetric. If it is not, the file is misaligned.
   do ii = 1, numinfl
      do jj = 1, ii-1
         if (abs(iweightread(ii,jj) - iweightread(jj,ii)) > &
             1.0e-8_dp*max(1.0_dp, abs(iweightread(ii,jj)))) then
            write(*,*) "ERROR: ", trim(covfil), " is not symmetric at ", ii, jj
            stop 1
         endif
      enddo
   enddo

   do ii = 1, nmom
      do jj = 1, nmom
         covmx(ii,jj) = iweightread(pickout(ii), pickout(jj))
      enddo
   enddo

end subroutine readweightmatrix


subroutine stderr(p, n)
   !------------------------------------------------------------------------------
   ! Standard errors of the parameter estimates, t-statistics for the moment
   ! differences, and the Andrews-Gentzkow-Shapiro sensitivity of the parameters
   ! to the moments.
   !
   !   p  [IN] : the parameter vector
   !   n  [IN] : the number of parameters
   !
   ! Writes
   !   Output/results.txt                        : everything, for reading
   !   Output/params.txt                         : estimates and standard errors
   !   Output/moments_and_standard_errors.txt    : data moments, simulated moments, t-statistics
   !   Output/gen_shap_results.txt               : sensitivity matrix
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use pickmoments
   implicit none

   integer,  intent(in) :: n
   real(dp), intent(in) :: p(n)

   integer, parameter :: samplesize = 182652     ! number of observations in the data

   real(dp) :: ppp(n), standarderror(n), datamoms(nmom), simmoms(nmom)
   real(dp) :: g(nmom,n)              ! Jacobian of the moments
   real(dp) :: w(nmom,nmom)           ! weight matrix used in the estimation
   real(dp) :: sw(nmom,nmom)          ! clustered covariance matrix of the moments
   real(dp) :: covmx(nmom,nmom)
   real(dp) :: gwg(n,n), igwg(n,n), gwswg(n,n), vc(n,n), wsw(nmom,nmom)
   real(dp) :: gigwgg(nmom,nmom), eye(nmom,nmom), eyegg(nmom,nmom), vpe(nmom,nmom)
   real(dp) :: genshap(nmom,n), nsim
   integer  :: ii, jj, cluster, enn, mmm

   call readdatamoments(datamoms)

   !============= Simulated moments at the estimates =============
   errcode = 0
   ppp = p
   simmoms = 0.0_dp
   call valfun(ppp, simmoms)
   if (errcode /= 0) then
      write(*,*) "ERROR in stderr: the model does not solve at the estimates. errcode = ", errcode
      stop 1
   endif

   !============= Weight matrix (w) and clustered covariance matrix (sw) =============
   w  = 0.0_dp
   sw = 0.0_dp

   if (complicated == 1) then

      cluster = 0
      call readweightmatrix(cluster, covmx)
      call findinv(covmx, w, nmom, errcode)

      cluster = 1
      call readweightmatrix(cluster, sw)

   elseif (complicated == 0) then

      cluster = 1
      call readweightmatrix(cluster, sw)
      call findinv(sw, w, nmom, errcode)

   elseif (complicated == 2) then     ! a 1/sigma^2 diagonal weight matrix

      cluster = 0
      call readweightmatrix(cluster, covmx)
      w = 0.0_dp
      do ii = 1, nmom
         w(ii,ii) = 1.0_dp/covmx(ii,ii)
      enddo

      cluster = 1
      call readweightmatrix(cluster, sw)

   endif

   !============= Jacobian =============
   mmm = nmom
   enn = nop
   call grad(ppp, mmm, enn, g)

   !============= Parameter standard errors =============
   gwg   = matmul(matmul(transpose(g),w),g)
   wsw   = matmul(matmul(w,sw),w)
   gwswg = matmul(matmul(transpose(g),wsw),g)

   igwg = 0.0_dp
   call findinv(gwg, igwg, n, errcode)

   ! Sandwich formula whenever the weight matrix is not the inverse of the clustered covariance matrix
   if (complicated == 1 .or. complicated == 2) then
      vc = matmul(matmul(igwg,gwswg),igwg)
   else
      vc = igwg
   endif
   nsim = real((nyears-sim_ind+1)*nfirms)/real(samplesize)
   vc   = (1.0_dp + 1.0_dp/nsim)*vc/real(samplesize)

   do ii = 1, n
      standarderror(ii) = sqrt(vc(ii,ii))
   enddo

   !============= Variance of the moment differences =============
   gigwgg = matmul(matmul(g,igwg),transpose(g))

   eye = 0.0_dp
   do ii = 1, nmom
      eye(ii,ii) = 1.0_dp
   enddo
   eyegg = eye - matmul(gigwgg,w)

   vpe = matmul(matmul(eyegg,sw),transpose(eyegg))
   vpe = (1.0_dp + 1.0_dp/nsim)*vpe/real(samplesize)

   !============= Sensitivity of the parameters to the moments =============
   genshap = transpose(matmul(matmul(igwg,transpose(g)),w))

   do ii = 1, nmom
      do jj = 1, n
         genshap(ii,jj) = genshap(ii,jj)*sqrt(sw(ii,ii)/real(samplesize))
      enddo
   enddo

   !============= A file of results that a person can read =============
   open(unit=sout, file="Output/results.txt")

   do jj = 1, nop
      if (jj < nop) then
         write(sout,'(f12.4,A)',advance='no') ppp(jj), ' & '
      else
         write(sout,'(f12.4,A)') ppp(jj), ' \\'
      endif
   enddo

   do jj = 1, nop
      if (jj < nop) then
         write(sout,"('(',F12.4,')',A)",advance='no') standarderror(jj), ' & '
      else
         write(sout,"('(',F12.4,')',A)") standarderror(jj), ' \\'
      endif
   enddo

   write(sout,*) "              "
   write(sout,*) " Moments and Standard Errors        "
   write(sout,*) "              "
   do ii = 1, nmom
      if (isvar(pickout(ii)) == 0) then
         write(sout,"('&',f12.3,5x,'& ',f12.3,5x,'& ',f12.3,'  \\')") &
            nint(datamoms(ii)*1000.0_dp)/1000.0_dp, nint(simmoms(ii)*1000.0_dp)/1000.0_dp, &
            nint((datamoms(ii)-simmoms(ii))/sqrt(vpe(ii,ii))*1000.0_dp)/1000.0_dp
      else
         write(sout,"('&',f12.3,5x,'& ',f12.3,5x,'& ',f12.3,'  \\')") &
            nint(sqrt(datamoms(ii))*1000.0_dp)/1000.0_dp, nint(sqrt(simmoms(ii))*1000.0_dp)/1000.0_dp, &
            nint((datamoms(ii)-simmoms(ii))/sqrt(vpe(ii,ii))*1000.0_dp)/1000.0_dp
      endif
   enddo

   write(sout,*) "              "
   write(sout,*) " Gen Shap      "
   write(sout,*) "              "
   do ii = 1, nmom
      do jj = 1, nop
         if (jj < nop) then
            write(sout,'(f16.8,A)',advance='no') genshap(ii,jj), ' & '
         else
            write(sout,'(f16.8,A)') genshap(ii,jj), ' \\'
         endif
      enddo
   enddo

   write(sout,*) "              "
   write(sout,*) " jacobian     "
   write(sout,*) "              "
   do ii = 1, nmom
      do jj = 1, nop
         if (jj < nop) then
            write(sout,'(f16.8,A)',advance='no') g(ii,jj), ' & '
         else
            write(sout,'(f16.8,A)') g(ii,jj), ' \\'
         endif
      enddo
   enddo

   close(sout)

   !============= The same things, in files that another program can read =============
   open(unit=sout, file="Output/params.txt")

   do jj = 1, nop
      if (jj < nop) then
         write(sout,'(f12.3,A)',advance='no') ppp(jj), ' & '
      else
         write(sout,'(f12.3,A)') ppp(jj), ' \\'
      endif
   enddo

   do jj = 1, nop
      if (jj < nop) then
         write(sout,"('(',F12.3,')',A)",advance='no') standarderror(jj), ' & '
      else
         write(sout,"('(',F12.3,')',A)") standarderror(jj), ' \\'
      endif
   enddo

   close(sout)

   open(unit=sout, file="Output/moments_and_standard_errors.txt")
   do ii = 1, nmom
      if (isvar(pickout(ii)) == 0) then
         write(sout,"('&',f12.3,5x,'& ',f12.3,5x,'& ',f12.3,'  \\')") &
            nint(datamoms(ii)*1000.0_dp)/1000.0_dp, nint(simmoms(ii)*1000.0_dp)/1000.0_dp, &
            nint((datamoms(ii)-simmoms(ii))/sqrt(vpe(ii,ii))*1000.0_dp)/1000.0_dp
      else
         write(sout,"('&',f12.3,5x,'& ',f12.3,5x,'& ',f12.3,'  \\')") &
            nint(sqrt(datamoms(ii))*1000.0_dp)/1000.0_dp, nint(sqrt(simmoms(ii))*1000.0_dp)/1000.0_dp, &
            nint((datamoms(ii)-simmoms(ii))/sqrt(vpe(ii,ii))*1000.0_dp)/1000.0_dp
      endif
   enddo
   close(sout)

   open(unit=sout, file="Output/gen_shap_results.txt")
   do ii = 1, nmom
      do jj = 1, nop
         if (jj < nop) then
            write(sout,'(f20.8)',advance='no') genshap(ii,jj)
         else
            write(sout,'(f20.8)') genshap(ii,jj)
         endif
      enddo
   enddo
   close(sout)

end subroutine stderr


subroutine grad(x0, n, k, g)
   !------------------------------------------------------------------------------
   ! Jacobian of the simulated moments, by two-sided finite differences.
   !
   !   x0  [IN]  : the parameter vector
   !   n   [IN]  : the number of moments
   !   k   [IN]  : the number of parameters
   !   g   [OUT] : the Jacobian, g(moment, parameter)
   !
   ! Each parameter has its own relative step, relstep. Every solve is attempted and
   ! reported in one table before the routine stops for any that failed.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use pickmoments
   implicit none

   integer,  intent(in)  :: n, k
   real(dp), intent(in)  :: x0(k)
   real(dp), intent(out) :: g(n,k)

   real(dp) :: relstep(k), dh(k), x(k), f0(n), g_up(n,k), g_dw(n,k)
   integer  :: ii, errup(k), errdw(k)

   x = x0
   call valfun(x, f0)
   if (errcode /= 0) then
      write(*,*) "ERROR in grad: model does not solve at the estimates. errcode = ", errcode
      stop 1
   endif

   ! Relative step for each parameter. Change any one of them here.
   relstep    = 1.0e-5_dp
   relstep(1) = 1.0e-5_dp   ! psi
   relstep(2) = 1.0e-5_dp   ! delta
   relstep(3) = 1.0e-5_dp   ! mu
   relstep(4) = 1.0e-5_dp   ! rho
   relstep(5) = 1.0e-5_dp   ! sigma

   dh = relstep*abs(x0)

   do ii = 1, k
      x = x0
      x(ii) = x0(ii) + dh(ii)
      call valfun(x, g_up(:,ii))
      errup(ii) = errcode

      x = x0
      x(ii) = x0(ii) - dh(ii)
      call valfun(x, g_dw(:,ii))
      errdw(ii) = errcode
   enddo

   ! Report every step at once, then stop if any solve failed.
   write(*,'(a)') " grad: parameter      rel. step     errcode up   errcode down"
   do ii = 1, k
      write(*,'(7x,a12,es14.3,2i14)') pname(ii), relstep(ii), errup(ii), errdw(ii)
   enddo
   if (any(errup /= 0) .or. any(errdw /= 0)) then
      write(*,*) "ERROR in grad: the solves flagged above failed. Change relstep for those parameters."
      stop 1
   endif

   do ii = 1, k
      g(:,ii) = (g_up(:,ii) - g_dw(:,ii))/(2.0_dp*dh(ii))
   enddo

end subroutine grad
