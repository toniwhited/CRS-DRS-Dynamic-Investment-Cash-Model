PROGRAM simann
   !------------------------------------------------------------------------------
   ! Estimation driver. Runs simulated annealing on the GMM objective (fcn) if
   ! doiterations = 1, then computes the standard errors (stderr).
   !
   ! Starting values are read from Output/estfil.txt. With restart = 1 the step
   ! lengths and the temperature are read from Output/veeem.txt and
   ! Output/tempfil.txt, so that an interrupted run picks up where it left off.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   USE simulated_anneal
   IMPLICIT NONE
   integer, parameter :: neps=4

   real (8)   :: lb(nop), ub(nop), x(nop), xopt(nop), c(nop), vm(nop), t, eps, rt, fopt

   INTEGER     :: enn, ns, nt, ier, iseed1, iseed2, i, maxevl, iprint,  &
      nacc, nobds, ii

   LOGICAL     :: max

   integer :: doiterations, readguess, restart

   integer :: date_time(8)
   character (len = 12) real_clock(3)
   character (len = 50) resfil
   character (len = 50) readfil
   character (len = 50) :: filname

!!! Open the simulated annealing output file

   filname = "Output/simann.txt"
   open (unit=simannout,file=trim(filname))



!  Set input parameters.

   !=============Set the clock running======================================
   call date_and_time (real_clock(1), real_clock(2), real_clock(3), date_time)

   max = .false.
   eps = 1.0D-6
   rt = .85
   iseed1 = 1
   iseed2 = 2
   ns = 5
   nt = 20
   maxevl = 350000
   iprint = 2
   enn = nop

!  Set input values of the input/output parameters

   t = 20.0d0
   vm = 1.0d0

! Determine whether we will use SA or just calculate standard errors
   doiterations = 0

! Determine whether we read in the starting value or not
! Restart is for when the program crashes and needs to be set up and running again.
   readguess = 1
   restart = 1

   DO i = 1, nop
      c(i) = 0.4_dp
   END DO


   lb(1)  = 0.5_dp      !    'psi        '
   lb(2)  = 0.03_dp     !    'delta      '
   lb(3)  = -3.0_dp     !    'mu         '
   lb(4)  = 0.5_dp      !    'rho        '
   lb(5)  = 0.05_dp     !    'sigma      '

   ub(1)  = 4.0_dp      !   'psi        '
   ub(2)  = 0.15_dp     !   'delta      '
   ub(3)  =-1.0_dp      !   'mu         '
   ub(4)  = 0.9_dp      !   'rho        '
   ub(5)  = 0.5_dp      !   'sigma      '



! This specifies the file with the data to read

   readfil = "Output/estfil.txt"
   open (unit = 66, file = trim(readfil))
   do ii = 1, nop
      read (66, '(F25.16)') x(ii)
   end do
   close (unit = 66)

   if (restart == 1) then

      readfil = "Output/veeem.txt"
      open (unit = 66, file = trim(readfil))
      do ii = 1, nop
         read (66, '(F25.16)') vm(ii)
      end do
      close (unit = 66)

      readfil = "Output/tempfil.txt"
      open (unit = 66, file = trim(readfil))
      read (66, '(F25.16)') t
      close (unit = 66)
   endif
!do ii = 1,nop
!   ub(ii) = x(ii)*1.4_dp
!   lb(ii) = x(ii)*0.6_dp
!enddo


   do ii = 1,nop
      if (x(ii) > ub(ii)) x(ii)=ub(ii)-0.0000001_dp
      if (x(ii) < lb(ii)) x(ii)=lb(ii)+0.0000001_dp
   enddo


!  These parameters are for quick convergence only
!ub = x*1.05_dp
!lb = x*0.95_dp
!t =  1.0e-02
!vm(1:nop) = 1.0e-03

   allocate(simdata(nyears, nfirms))
   call shockdraw

! Condition on whether we do the Simulated annealing or not
   if (doiterations == 1) then

      WRITE(*,1000) nop, max, t, rt, eps, ns, nt, neps, maxevl, iprint, iseed1, iseed2

      call prtvec(x, nop, 'STARTING VALUES')
      call prtvec(vm, nop, 'INITIAL STEP LENGTH')
      call prtvec(lb, nop, 'LOWER BOUND')
      call prtvec(ub, nop, 'UPPER BOUND')
      call prtvec(c, nop, 'C VECTOR')
      WRITE(*, '(/, "  ****   END OF DRIVER ROUTINE OUTPUT   ****"/,  &
      &     "  ****   before  call TO sa.             ****")')


      call sa(enn, x, max, rt, eps, ns, nt, neps, maxevl, lb, ub, c, iprint, &
         iseed1, iseed2, t, vm, xopt, fopt, nacc, nobds, ier)

      WRITE(*, '(/, "  ****   RESULTS AFTER SA   ****   ")')
      call prtvec(xopt, nop, 'SOLUTION')
      call prtvec(vm, nop, 'FINAL STEP LENGTH')
      WRITE(*,1001) fopt, nfcnev, nacc, nobds, t, ier
      x = xopt
1000  FORMAT(/,' SIMULATED ANNEALING EXAMPLE',/,/,  &
         ' NUMBER OF PARAMETERS: ',i3,'   MAXIMIZATION: ',l5, /, &
         ' INITIAL TEMP: ', f8.2, '   RT: ',f8.2, '   EPS: ',f8.2, /, &
         ' NS: ',i3, '   NT: ',i2, '   NEPS: ',i2, /,  &
         ' MAXEVL: ',i10, '   IPRINT: ',i1, '   ISEED1: ',i4,  &
         '   ISEED2: ',i4)
1001  FORMAT(/,' OPTIMAL FUNCTION VALUE: ',f20.13  &
         /,' NUMBER OF FUNCTION EVALUATIONS:     ',i10,  &
         /,' NUMBER OF ACCEPTED EVALUATIONS:     ',i10,  &
         /,' NUMBER OF OUT OF BOUND EVALUATIONS: ',i10,  &
         /,' FINAL TEMP: ', f20.13,'  IER: ', i3)


      ! Finish the conditioning block for whether we do simulated annealing.
   endif

!----------This makes the standard errors--------------------------------------------

   call stderr(x,enn)

   resfil = "Output/estfil.txt"
   open (unit = 77, file = trim(resfil))
   do ii = 1, nop
      write (77, '(F25.16)') x(ii)
   end do
   close (unit = 77)

   open (unit=lout,file="Output/times.asc")

   write (*,"('Start date: ',i4,'-',i2,'-',i2)") date_time(1:3)
   write (*,"('Start time: ',i2,':',i2,':',i2)") date_time(5:7)
   write (lout,"('Start date: ',i4,'-',i2,'-',i2)") date_time(1:3)
   write (lout,"('Start time: ',i2,':',i2,':',i2)") date_time(5:7)
   call date_and_time (real_clock(1), real_clock(2), real_clock(3), date_time)
   write (*,"('End date: ',i4,'-',i2,'-',i2)") date_time(1:3)
   write (*,"('End time: ',i2,':',i2,':',i2)") date_time(5:7)
   write (lout,"('End date: ',i4,'-',i2,'-',i2)") date_time(1:3)
   write (lout,"('End time: ',i2,':',i2,':',i2)") date_time(5:7)



   STOP
END PROGRAM simann

