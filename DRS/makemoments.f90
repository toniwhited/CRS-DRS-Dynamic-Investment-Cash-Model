subroutine makemoments(params, momvector)
   !------------------------------------------------------------------------------
   ! Computes the moments from the simulated panel, after dropping the first
   ! sim_ind years.
   !------------------------------------------------------------------------------
   use datatype
   use sizes
   use globals
   use pickmoments
   implicit none

   real(dp), intent(in)  :: params(nop)
   real(dp), intent(out) :: momvector(nmom)

   integer, parameter :: nkeep = nYears - sim_ind
   real(dp), allocatable :: cash(:,:), invest(:,:), profit(:,:), profitlag(:,:)
   real(dp) :: alpha, delta, skale
   real(dp) :: mu_c, var_c, mu_i, var_i, mu_pi, var_pi, rho_pi
   real(dp) :: allmom(numinfl), enn
   integer  :: nobs

   allocate(cash(nkeep,nFirms))
   allocate(invest(nkeep,nFirms))
   allocate(profit(nkeep,nFirms))
   allocate(profitlag(nkeep,nFirms))

   delta = params(2)
   alpha = params(3)
   call make_scaling_constant(alpha, skale)

   ! Investment and profits are scaled by capital; b already is cash over capital.
   invest    = (simdata(sim_ind+1:nYears,:)%k - (1.0_dp - delta)*simdata(sim_ind:nYears-1,:)%k) &
             / simdata(sim_ind:nYears-1,:)%k
   cash      = simdata(sim_ind+1:nYears,:)%b
   profit    = (skale*simdata(sim_ind+1:nYears,:)%z * (simdata(sim_ind+1:nYears,:)%k**alpha)) &
             / simdata(sim_ind+1:nYears,:)%k
   profitlag = (skale*simdata(sim_ind:nYears-1,:)%z * (simdata(sim_ind:nYears-1,:)%k**alpha)) &
             / simdata(sim_ind:nYears-1,:)%k

   nobs = nkeep*nFirms
   enn  = real(nobs, dp)

   mu_c   = sum(cash)/enn
   var_c  = sum(cash**2.0_dp)/enn - mu_c**2.0_dp

   mu_i   = sum(invest)/enn
   var_i  = sum(invest**2.0_dp)/enn - mu_i**2.0_dp

   mu_pi  = sum(profit)/enn
   var_pi = sum(profit**2.0_dp)/enn - mu_pi**2.0_dp
   rho_pi = sum((profit - mu_pi)*(profitlag - mu_pi))/real(nobs-1, dp)/var_pi

   allmom(1) = mu_c       ! mean cash
   allmom(2) = var_c      ! variance of cash
   allmom(3) = mu_i       ! mean investment
   allmom(4) = var_i      ! variance of investment
   allmom(5) = mu_pi      ! mean profits
   allmom(6) = var_pi     ! variance of profits
   allmom(7) = rho_pi     ! autocorrelation of profits

   momvector = allmom(pickout)

   deallocate(cash)
   deallocate(invest)
   deallocate(profit)
   deallocate(profitlag)

end subroutine makemoments
