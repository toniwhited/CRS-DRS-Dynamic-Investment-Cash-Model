program comparative_statics
   !------------------------------------------------------------------------------
   ! PROGRAM: comparative_statics
   !
   ! PURPOSE:
   !   Performs comparative statics exercises for the CRS model.
   !   Varies one parameter at a time while holding others constant,
   !   solves the model for each parameter value, and stores the resulting moments.
   !
   ! AUTHOR: Adapted from Toni Whited's comparative statics programs
   ! DATE: 2025
   !
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use pickmoments
   use omp_lib
   implicit none

   ! Parameters array
   real(dp) :: params(nop)
   real(dp), allocatable :: momvector(:)

   ! Comparative statics variables
   integer :: param, vary, startploop, endploop, startvloop, endvloop
   integer :: ii, jj, nvary
   real(dp) :: glop, diter1, diter2
   real(dp) :: maxmin(nop, 2)
   real(dp), allocatable :: allmoments(:,:,:), allparams(:,:)
   character(len=20), allocatable :: momname(:)

   ! File names
   character(len=60) :: momlatexfile, momfile, paramfile, readfil

   ! Logical for file check
   logical :: c1

   ! Timing variables
   integer :: date_time(8), time1(8)
   character(len=12) :: real_clock(3)


   !===========================================================================
   ! Start the clock
   !===========================================================================
   call date_and_time(real_clock(1), real_clock(2), real_clock(3), date_time)
   call date_and_time(values=time1)
   diter1 = time1(5)*3600 + time1(6)*60 + time1(7) + time1(8)*0.001_dp

   write(*,"('Start date: ',i4,'-',i2.2,'-',i2.2)") date_time(1:3)
   write(*,"('Start time: ',i2.2,':',i2.2,':',i2.2)") date_time(5:7)
   write(*,*)

   !===========================================================================
   ! Set up comparative statics parameters
   !===========================================================================
   nvary = 10  ! Number of values to try for each parameter

   allocate(allmoments(nmom, nvary, nop))
   allocate(allparams(nvary, nop))
   allocate(momname(nmom))
   allocate(momvector(nmom))
   allocate(simdata(nYears, nFirms))

   allmoments = 0.0_dp
   allparams = 0.0_dp
   momvector = 0.0_dp

   ! Set moment names from pickmoments module
   momname = amomname(pickout)

   !===========================================================================
   ! Draw shocks once (used for all parameter combinations)
   !===========================================================================
   call shockdraw

   !===========================================================================
   ! Set the bounds for comparative statics exercises
   ! Parameter order:

   !   params(1) = psi      : adjustment cost of investment
   !   params(2) = delta    : depreciation rate
   !   params(3) = mu       : drift of profitability shock
   !   params(4) = rho      : autocorrelation of profitability shock
   !   params(5) = sig_z    : std. dev. of profitability shocks
   !===========================================================================
   !maxmin(1,:) = (/ 0.00_dp,  0.20_dp  /)  ! lambda bounds
   maxmin(1,:) = (/ 10.0_dp,  50.0_dp  /)  ! psi bounds
   maxmin(2,:) = (/ 0.02_dp,  0.10_dp  /)  ! delta bounds
   maxmin(3,:) = (/ -3.0_dp, -1.5_dp   /)  ! mu bounds
   maxmin(4,:) = (/ 0.70_dp,  0.95_dp  /)  ! rho bounds
   maxmin(5,:) = (/ 0.10_dp,  0.25_dp  /)  ! sig_z bounds

   !===========================================================================
   ! Set loop bounds
   !===========================================================================
   startploop = 1
   endploop   = 1!nop
   startvloop = 1
   endvloop   = nvary

   !===========================================================================
   ! Set output file names
   !===========================================================================
   if (endploop == nop .and. endvloop == nvary) then
      momlatexfile = 'Outputcomp/compstat.txt'
      momfile      = 'Outputcomp/moments.txt'
      paramfile    = 'Outputcomp/parameters.txt'
   else
      momlatexfile = 'Outputcomp/teststat.txt'
      momfile      = 'Outputcomp/tmoments.txt'
      paramfile    = 'Outputcomp/tparameters.txt'
   endif

   !===========================================================================
   ! Read baseline parameters from file or use defaults
   !===========================================================================
   readfil = "Input/estfil.txt"
   inquire(file=trim(readfil), exist=c1)
   if (c1) then
      open(unit=10, file=trim(readfil), status='old')
      do ii = 1, nop
         read(10, *) params(ii)
      end do
      close(10)
      write(*,*) "Baseline parameters read from file: ", trim(readfil)
   else
      ! Default parameter values

      params(1) = 29.9660699147452760_dp   ! psi
      params(2) = 0.0449053817455572_dp    ! delta
      params(3) = -2.2067113003672532_dp   ! mu
      params(4) = 0.8349248398664271_dp    ! rho
      params(5) = 0.1594425561224784_dp    ! sig_z
      write(*,*) "Using default parameters"
   end if

   !===========================================================================
   ! Print baseline parameters
   !===========================================================================
   write(*,*)
   write(*,*) "====== Baseline Parameters ======"
   do ii = 1, nop
      write(*,"(A12, ' = ', F12.6)") pname(ii), params(ii)
   end do
   write(*,*)

   !===========================================================================
   ! Open output files
   !===========================================================================
   open(lout, file=trim(momlatexfile))

   write(lout,*) "---------------------------------------------------------------------------"
   write(lout,*) "                Comparative Statics Results                                "
   write(lout,*) "---------------------------------------------------------------------------"
   write(lout,*)
   write(lout,*) "Baseline Parameter Settings:"
   do ii = 1, nop
      write(lout,"(A12, ' = ', F12.6)") pname(ii), params(ii)
   end do
   write(lout,*)

   !===========================================================================
   ! Main comparative statics loops
   !===========================================================================
   write(*,*) "====== Starting Comparative Statics ======"
   write(*,*)

   paramloop: do param = startploop, endploop
      varyloop: do vary = startvloop, endvloop

         write(*,"('Parameter ',i2,' (',a11,'), Variation ',i2,' of ',i2)") &
            param, pname(param), vary, nvary

         ! Reset parameters to baseline values
         readfil = "Input/estfil.txt"
         inquire(file=trim(readfil), exist=c1)
         if (c1) then
            open(unit=10, file=trim(readfil), status='old')
            do ii = 1, nop
               read(10, *) params(ii)
            end do
            close(10)
         else
            params(1) = 29.9660699147452760_dp
            params(2) = 0.0449053817455572_dp
            params(3) = -2.2067113003672532_dp
            params(4) = 0.8349248398664271_dp
            params(5) = 0.1594425561224784_dp
         end if

         !======================================================================
         ! Calculate the parameter value for this variation
         ! Linear interpolation from min to max over nvary points
         !======================================================================
         glop = (maxmin(param,2) - maxmin(param,1)) * real(vary) / (real(nvary) - 1.0_dp) &
              - (maxmin(param,2) - maxmin(param,1)) / (real(nvary) - 1.0_dp) &
              + maxmin(param,1)

         ! Update the parameter being varied
         if (endploop > 1 .or. endvloop > 1) params(param) = glop

         !======================================================================
         ! Solve the model
         !======================================================================
         momvector = 0.0_dp
         call valfun(params, momvector)

         !======================================================================
         ! Store results
         !======================================================================
         do ii = 1, nmom
            allmoments(ii, vary, param) = momvector(ii)
         end do
         allparams(vary, param) = glop

      end do varyloop
   end do paramloop

   !===========================================================================
   ! Write results to files
   !===========================================================================
   write(*,*)
   write(*,*) "====== Writing Results ======"

   ! Write parameter values (LaTeX format)
   write(lout,*) "========== Parameter Values =========="
   write(lout,*)
   write(lout,"(12x,30(a12))") (pname(jj), jj=1,nop)
   do jj = 1, nvary
      write(lout,"('Variation ',i2,30(' & ',f10.6))") jj, allparams(jj,:)
   end do
   write(lout,*)

   ! Write parameter values (raw)
   open(15, file=trim(paramfile))
   do jj = 1, nvary
      write(15,"(30f15.6)") allparams(jj,:)
   end do
   close(15)

   ! Write moments (LaTeX format)
   write(lout,*) "========== Moments =========="
   do ii = 1, nmom
      write(lout,*)
      write(lout,"('Moment: ',a20)") momname(ii)
      write(lout,"(12x,30(a12))") (pname(jj), jj=1,nop)
      do jj = 1, nvary
         write(lout,"('Variation ',i2,30(' & ',f10.6))") jj, allmoments(ii,jj,:)
      end do
   end do

   ! Write moments (raw)
   open(2, file=trim(momfile))
   do ii = 1, nmom
      do jj = 1, nvary
         write(2,"(30f15.6)") allmoments(ii,jj,:)
      end do
   end do
   close(2)

   !===========================================================================
   ! End timing and write summary
   !===========================================================================
   call date_and_time(real_clock(1), real_clock(2), real_clock(3), date_time)
   call date_and_time(values=time1)
   diter2 = time1(5)*3600 + time1(6)*60 + time1(7) + time1(8)*0.001_dp

   write(*,*)
   write(*,"('End date: ',i4,'-',i2.2,'-',i2.2)") date_time(1:3)
   write(*,"('End time: ',i2.2,':',i2.2,':',i2.2)") date_time(5:7)
   write(*,"('Elapsed time = ',f12.3,' seconds')") diter2 - diter1

   write(lout,*)
   write(lout,*) "---------------------------------------------------------------------------"
   write(lout,"('Start date: ',i4,'-',i2.2,'-',i2.2)") date_time(1:3)
   write(lout,"('Start time: ',i2.2,':',i2.2,':',i2.2)") date_time(5:7)
   write(lout,"('Elapsed time = ',f12.3,' seconds')") diter2 - diter1
   write(lout,*) "---------------------------------------------------------------------------"

   close(lout)

   write(*,*)
   write(*,*) "Results written to:"
   write(*,*) "  ", trim(momlatexfile)
   write(*,*) "  ", trim(momfile)
   write(*,*) "  ", trim(paramfile)

   !===========================================================================
   ! Deallocate
   !===========================================================================
   deallocate(allmoments)
   deallocate(allparams)
   deallocate(momname)
   deallocate(momvector)
   deallocate(simdata)

end program comparative_statics
