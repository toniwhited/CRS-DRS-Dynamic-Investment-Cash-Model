subroutine shockdraw
   !------------------------------------------------------------------------------
   ! Draws the uniform random numbers used by every simulation: one per firm-year
   ! for the profitability shock, and one per firm for the starting cash state.
   ! Called once. The order of the draws is part of the answer, so do not change it.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use myseed
   implicit none

   integer :: iyear, ifirm

   call init_seed()

   allocate(draws(nYears+1,nFirms))
   allocate(start_i(nFirms))
   allocate(start_c(nFirms))

   do iyear = 1, nYears+1
      do ifirm = 1, nFirms
         call random_number(draws(iyear,ifirm))
      enddo
   enddo

   do ifirm = 1, nFirms
      call random_number(start_i(ifirm))
      call random_number(start_c(ifirm))
   enddo

end subroutine shockdraw
