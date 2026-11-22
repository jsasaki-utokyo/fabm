! Test of the muse-ersem-box reconciliation (box_muse_recon.F90; TB-FVCOM box-ersem docs/muse_ersem_box.md 9.3).
! Build and run: ifx -o test_muse_recon ../box_muse_recon.F90 test_muse_recon.F90 && ./test_muse_recon
! Exit status 0 = all cases as expected. The allowance on |dw - de| is max(tol |c| h, tol |de|, 64 eps cum).
program test_muse_recon
   use iso_fortran_env, only: real64
   use box_muse_recon
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: tol = 1.0e-9_dp
   integer :: nbad = 0
   real(dp) :: dw, de, cum, res, inv
   ! The A2Eb failure (pass 1, 2020-05-31): O2 change -2.920668e-5 mmol m-2 in one bed step; cell content |O2| h
   ! ~ 3e-4 mmol m-2; cumulative O2 ledger ~ 5e3 mmol m-2 and an Fe2-oxidation debit ~ 50 mmol m-2 (nonzero, so the
   ! Fe endpoints are exercised); the logged relative mismatch 1.65e-9 corresponds to |dw - de| ~ 5e-13 mmol m-2.
   inv = 3.0e-4_dp
   call recon_terms(5000.0_dp - 2.0e-5_dp, 5000.0_dp, 50.0_dp + 0.92066800e-5_dp, 50.0_dp, de, cum)
   dw = de
   ! recon_terms: de = (cum_new - cum_old) - (fe_new - fe_old) and cum = the sum of the four magnitudes
   call expect('recon_terms de', abs(de - (-2.920668e-5_dp)) < 1.0e-11_dp, .true.)
   call expect('recon_terms cum includes the Fe endpoints', &
               abs(cum - (10000.0_dp - 2.0e-5_dp + 100.0_dp + 0.920668e-5_dp)) < 1.0e-10_dp, .true.)
   ! the ledger resolution, computed independently of the module (64 ulps of the expected operand sum)
   res = 64.0_dp*epsilon(1.0_dp)*(10000.0_dp - 2.0e-5_dp + 100.0_dp + 0.920668e-5_dp)
   ! 1. the old scale (no floor) fails on this round-off, as the run did
   call expect('A2Eb round-off, old test', 5.0e-13_dp/max(inv, abs(dw)) > tol, .true.)
   ! 2. the floored scale accepts it
   call expect('A2Eb round-off, floored', recon_fails(dw + 5.0e-13_dp, de, inv, cum, tol), .false.)
   ! 3. floor active (res = 1.4e-10 >> tol inv = 3e-13): just below / just above the resolution
   call expect('floor active', res > tol*max(inv, abs(de)), .true.)
   call expect('0.9 res accepted', recon_fails(dw + 0.9_dp*res, de, inv, cum, tol), .false.)
   call expect('1.1 res rejected', recon_fails(dw + 1.1_dp*res, de, inv, cum, tol), .true.)
   ! 4. a multiplier of 1 instead of 64 would reject 0.9 res: the test distinguishes the two
   call expect('0.9 res exceeds a 1-ulp floor', 0.9_dp*res > max(tol*inv, tol*abs(de), epsilon(1.0_dp)*cum), .true.)
   ! 5. a real near-anoxia mismatch of 1e-8 mmol m-2 (3e-4 of the step's change) is caught
   call expect('near-anoxia real mismatch 1e-8', recon_fails(dw + 1.0e-8_dp, de, inv, cum, tol), .true.)
   ! 6. oxic state (content 60 mmol m-2): the relative allowance 6e-8 dominates and is unchanged by the floor
   call expect('oxic 2e-9 relative rejected', recon_fails(dw + 1.2e-7_dp, de, 60.0_dp, cum, tol), .true.)
   call expect('oxic 5e-10 relative accepted', recon_fails(dw + 3.0e-8_dp, de, 60.0_dp, cum, tol), .false.)
   ! 7. a fresh ledger (cum = 0): no floor, the old test
   call expect('cum 0 equals old test', recon_fails(dw + 5.0e-13_dp, de, inv, 0.0_dp, tol), .true.)
   ! 8. a species without the Fe term: de = cum_new - cum_old exactly as before the change
   call recon_terms(123.25_dp, 123.0_dp, 0.0_dp, 0.0_dp, de, cum)
   call expect('no-Fe species de unchanged', de == 123.25_dp - 123.0_dp .and. cum == 246.25_dp, .true.)
   if (nbad > 0) then
      print '(i0,a)', nbad, ' case(s) FAILED'
      error stop 1
   end if
   print '(a)', 'test_muse_recon: all cases passed'
contains
   subroutine expect(name, got, want)
      character(len=*), intent(in) :: name
      logical, intent(in) :: got, want
      if (got .eqv. want) then
         print '(a,l1,a)', 'ok    '//name//' (', got, ')'
      else
         print '(a,l1,a,l1,a)', 'FAIL  '//name//' (', got, ', expected ', want, ')'
         nbad = nbad + 1
      end if
   end subroutine
end program
