program evaluate_drs
   !------------------------------------------------------------------------------
   ! Solves the DRS model once, at the parameters in Input/estfil.txt if that file
   ! is there and at the values below otherwise. Reports the simulated moments and
   ! the stationary distribution, and writes the moments to Outputcomp/moments.txt.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use pickmoments
   implicit none

   real(dp) :: params(nop), momvector(nmom)
   real(dp) :: diter1, diter2
   integer  :: ii
   logical  :: c1
   integer  :: date_time(8)
   character(len=12) :: real_clock(3)

   !===========================================================================
   ! Start the clock
   !===========================================================================
   call date_and_time(real_clock(1), real_clock(2), real_clock(3), date_time)
   diter1 = date_time(5)*3600 + date_time(6)*60 + date_time(7) + date_time(8)*0.001_dp

   write(*,"('Start date: ',i4,'-',i2.2,'-',i2.2)") date_time(1:3)
   write(*,"('Start time: ',i2.2,':',i2.2,':',i2.2)") date_time(5:7)
   write(*,*)

   allocate(simdata(nYears,nFirms))

   !===========================================================================
   ! Parameters
   !===========================================================================
   params(1) = 1.0000000000000000_dp   ! psi    - adjustment costs
   params(2) = 0.1231123886973090_dp   ! delta  - depreciation
   params(3) = 0.5471118991450270_dp   ! alpha  - curvature of the profit function
   params(4) = 0.6000000000000000_dp   ! rho    - autocorrelation
   params(5) = 0.4873583732605345_dp   ! sigma  - std. dev. of shocks

   ! Read the parameters from the estimation file if it is there
   inquire(file="Input/estfil.txt", exist=c1)
   if (c1) then
      open(unit=10, file="Input/estfil.txt", status='old')
      do ii = 1, nop
         read(10,*) params(ii)
      enddo
      close(10)
   endif

   write(*,*) "====== Parameters ======"
   do ii = 1, nop
      write(*,"(A12, ' = ', F18.16)") pname(ii), params(ii)
   enddo
   write(*,*)

   !===========================================================================
   ! Solve the model
   !===========================================================================
   write(*,*) "====== Solving Model ======"
   write(*,*)
   call shockdraw
   dodist = 1     ! stationary distribution: evaluation only, never in the estimation
   call valfun(params, momvector)

   !===========================================================================
   ! Report results
   !===========================================================================
   write(*,*)
   write(*,*) "====== Model Moments ======"
   do ii = 1, nmom
      write(*,"(A12, ' = ', F12.6)") amomname(pickout(ii)), momvector(ii)
   enddo

   open(unit=20, file='Outputcomp/moments.txt', status='replace')
   write(20,*) "====== Parameters ======"
   do ii = 1, nop
      write(20,"(A12, ' = ', F18.16)") pname(ii), params(ii)
   enddo
   write(20,*)
   write(20,*) "====== Moments ======"
   do ii = 1, nmom
      write(20,"(A12, ' = ', F12.6)") amomname(pickout(ii)), momvector(ii)
   enddo
   close(20)

   write(*,*)
   write(*,*) "Results written to: Outputcomp/moments.txt"

   !===========================================================================
   ! Stop the clock
   !===========================================================================
   call date_and_time(real_clock(1), real_clock(2), real_clock(3), date_time)
   diter2 = date_time(5)*3600 + date_time(6)*60 + date_time(7) + date_time(8)*0.001_dp

   write(*,*)
   write(*,"('End date: ',i4,'-',i2.2,'-',i2.2)") date_time(1:3)
   write(*,"('End time: ',i2.2,':',i2.2,':',i2.2)") date_time(5:7)
   write(*,"('Elapsed time = ',f12.3,' seconds')") diter2 - diter1

   deallocate(simdata)

end program evaluate_drs
