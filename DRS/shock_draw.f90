subroutine shockdraw
   !------------------------------------------------------------------------------
   ! Draws the uniform random numbers used by every simulation: one per firm-year
   ! for the profitability shock, and two per firm for the starting capital and
   ! cash states. Called once. The order of the draws is part of the answer, so do
   ! not change it.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use myseed
   implicit none

   integer :: iyear, ifirm

   call init_seed()

   allocate(draws(nYears+1,nFirms))
   allocate(start_k(nFirms))
   allocate(start_b(nFirms))

   do iyear = 1, nYears+1
      do ifirm = 1, nFirms
         call random_number(draws(iyear,ifirm))
      enddo
   enddo

   do ifirm = 1, nFirms
      call random_number(start_k(ifirm))
      call random_number(start_b(ifirm))
   enddo

end subroutine shockdraw
