! muse-ersem-box: the per-step reconciliation test of a mapped water species (box_muse, reconciliation 1).
!
! The water change applied to the host bottom cell (dw, mmol m-2 in MUSE units) must equal the change of MUSE's
! cumulative exchange ledger over the bed step, less the change of the Fe2-oxidation debit for O2 and TA:
!    de = (cum_new - cum_old) - (fe_new - fe_old)                                          [recon_terms]
! The test is relative:
!    reject  if  |dw - de| / scale > tol,   scale = max(inv, |de|, s_floor, tiny)           [recon_scale]
! with inv = |c| h, the cell's content (mmol m-2). s_floor = n_ulp eps cum / tol (mmol m-2), cum = |cum_new| +
! |cum_old| + |fe_new| + |fe_old|: the operands' magnitude, so n_ulp eps cum is the numerical resolution of de. The
! allowance on |dw - de| is therefore
!    max(tol inv, tol |de|, n_ulp eps cum)
! i.e. the relative test as before (unchanged wherever tol inv or tol |de| dominates), never tighter than the
! resolution of the ledger difference. Without the floor the test fails at near-anoxia, where inv and |de| are both
! tiny while the cumulative ledger is large (TB-FVCOM box-ersem docs/muse_ersem_box.md section 9.3: A2Eb, bottom O2
! ~1e-3 mmol m-3, the residual ~1e-11 mmol m-2 or less). Where the floor controls the scale, any mismatch above
! n_ulp eps cum is caught; elsewhere the relative allowance (larger) applies, as before.
module box_muse_recon
   use iso_fortran_env, only: real64
   implicit none
   private
   public :: recon_scale, recon_fails, recon_terms, recon_nulp
   integer, parameter :: dp = real64
   real(dp), parameter :: recon_nulp = 64.0_dp   ! ulps of the ledger operands allowed in de

contains

   pure subroutine recon_terms(cum_new, cum_old, fe_new, fe_old, de, cum)
      ! cum_new, cum_old: MUSE's cumulative exchange of the species after and before the step (mmol m-2);
      ! fe_new, fe_old: the cumulative Fe2-oxidation debit in the water (O2, TA; 0 for the other species)
      real(dp), intent(in) :: cum_new, cum_old, fe_new, fe_old
      real(dp), intent(out) :: de, cum
      ! written as the driver's earlier two statements; equal to it within round-off (the compiler may reassociate)
      de = cum_new - cum_old
      de = de - (fe_new - fe_old)
      cum = abs(cum_new) + abs(cum_old) + abs(fe_new) + abs(fe_old)
   end subroutine

   pure real(dp) function recon_scale(inv, de, cum, tol)
      ! inv: |c| h of the cell (mmol m-2); de: ledger change; cum: magnitude of the ledger operands (recon_terms)
      real(dp), intent(in) :: inv, de, cum, tol
      recon_scale = max(abs(inv), abs(de), recon_nulp*epsilon(1.0_dp)*abs(cum)/tol, tiny(1.0_dp))
   end function

   pure logical function recon_fails(dw, de, inv, cum, tol)
      real(dp), intent(in) :: dw, de, inv, cum, tol
      recon_fails = abs(dw - de)/recon_scale(inv, de, cum, tol) > tol
   end function

end module box_muse_recon
