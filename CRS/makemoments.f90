subroutine makemoments(momvector)
   !------------------------------------------------------------------------------
   ! Computes the moments from the simulated panel, using years sim_ind to nYears.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use pickmoments
   implicit none

   real(dp), intent(out) :: momvector(nmom)

   integer, parameter :: nkeep = nYears - sim_ind + 1
   real(dp), allocatable :: cash(:,:), invest(:,:), profit(:,:), profitlag(:,:)
   real(dp) :: mu_c, var_c, mu_i, var_i, mu_z, var_z, rho_z
   real(dp) :: allmom(numinfl), enn
   integer  :: nobs

   allocate(cash(nkeep,nFirms))
   allocate(invest(nkeep,nFirms))
   allocate(profit(nkeep,nFirms))
   allocate(profitlag(nkeep,nFirms))

   ! With constant returns, profits over capital are just the shock.
   cash      = simdata(sim_ind:nYears,:)%c
   invest    = simdata(sim_ind:nYears,:)%i
   profit    = simdata(sim_ind:nYears,:)%z
   profitlag = simdata(sim_ind-1:nYears-1,:)%z

   nobs = nkeep*nFirms
   enn  = real(nobs, dp)

   mu_c  = sum(cash)/enn
   var_c = sum(cash**2.0_dp)/enn - mu_c**2.0_dp

   mu_i  = sum(invest)/enn
   var_i = sum(invest**2.0_dp)/enn - mu_i**2.0_dp

   mu_z  = sum(profit)/enn
   var_z = sum(profit**2.0_dp)/enn - mu_z**2.0_dp
   rho_z = sum((profit - mu_z)*(profitlag - mu_z))/real(nobs-1, dp)/var_z

   allmom(1) = mu_c       ! mean cash
   allmom(2) = var_c      ! variance of cash
   allmom(3) = mu_i       ! mean investment
   allmom(4) = var_i      ! variance of investment
   allmom(5) = mu_z       ! mean profits
   allmom(6) = var_z      ! variance of profits
   allmom(7) = rho_z      ! autocorrelation of profits

   momvector = allmom(pickout)

   deallocate(cash)
   deallocate(invest)
   deallocate(profit)
   deallocate(profitlag)

end subroutine makemoments
