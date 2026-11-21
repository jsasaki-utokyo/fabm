! Box driver for FABM: conservative transport of interior state variables between box-layers, and sinking.
!
! One transport sub-step of length dt (all flows piecewise constant over a record):
!   explicit part (mass coordinates):  M' = V C + dt * [horizontal donor-cell fluxes (closure net | twoway),
!       paired exchange H (C_J - C_I), river inflow q C_river, P-E (fresh), OBC inflow q C_ext, OBC outflow q C]
!       V' = V + dt * (the same volume flows)
!   implicit part, per box column:  V'' C'' = M' + dt * [upwind vertical advection (w_up, w_down) and diffusion
!       with the recorded conductances], with V'' = V' + dt * (vertical volume flows)
! The explicit map is non-negative when every cell keeps V - dt*outflow >= 0 (its diagonal); the implicit matrix is an
! M-matrix when V'' > 0. The number of sub-steps per record piece starts from max_courant and is doubled until every
! sub-step passes these checks (positivity is guaranteed, not hoped for). Volumes are integrated from the same flows,
! so mass and volume budgets close to round-off and a uniform tracer with equal inflow concentrations stays uniform.
module box_transport

   use box_shared
   use box_operator, only: load_record, record_of_time, check_volume_drift
   ! jsasaki 2026-11-22: review r1 #7: sub-step averaged boundary concentrations
   use box_bc, only: c_obc, c_riv, obc_zero_gradient, riv_zero_gradient, update_bc, update_bc_avg

   implicit none

   private
   public transport_interval, sinking_step, init_transport
   ! jsasaki 2026-11-22: review r1 #8, #11: tbud_vc (volume corrections); all budgets per box (nbox, nvar)
   public tbud_river, tbud_obc_in, tbud_obc_out, tbud_pe, tbud_vc, tbud_ex, n_substeps_total, n_pieces_total, &
          n_retries_total, max_substeps_used

   logical,  allocatable :: pe_carries_conc(:)          ! FABM no_precipitation_dilution
   ! jsasaki 2026-11-22: review r1 #11: boundary mass per box and variable (domain = sum over boxes)
   real(rk), allocatable :: tbud_river(:,:), tbud_obc_in(:,:), tbud_obc_out(:,:), tbud_pe(:,:), tbud_vc(:,:)
   real(rk), allocatable :: tbud_ex(:,:)   ! jsasaki 2026-11-22: review r2 #4: signed internal link transfer into each box
   logical :: any_pe_conc = .false.
   integer(kind=8) :: n_substeps_total = 0, n_pieces_total = 0, n_retries_total = 0
   integer :: max_substeps_used = 0
   character(len=16) :: hclosure = 'net', vclosure = 'twoway'
   real(rk) :: courant = 0.5_rk
   integer :: nsub_max = 1048576

contains

   subroutine init_transport(n_int, no_precipitation_dilution, closure, vertical_closure, max_courant, max_substeps)
      integer,          intent(in) :: n_int
      logical,          intent(in) :: no_precipitation_dilution(n_int)
      character(len=*), intent(in) :: closure, vertical_closure
      real(rk),         intent(in) :: max_courant
      integer,          intent(in) :: max_substeps
      !---> jsasaki 2026-11-22: review r1 #11: per-box budgets; #4: whether any tracer carries concentration with P-E
      allocate(pe_carries_conc(n_int), tbud_river(nbox, n_int), tbud_obc_in(nbox, n_int), tbud_obc_out(nbox, n_int), &
               tbud_pe(nbox, n_int), tbud_vc(nbox, n_int))
      allocate(tbud_ex(nbox, n_int))   ! jsasaki 2026-11-22: review r2 #4
      tbud_ex = 0.0_rk
      pe_carries_conc = no_precipitation_dilution
      any_pe_conc = any(pe_carries_conc)
      tbud_river = 0.0_rk; tbud_obc_in = 0.0_rk; tbud_obc_out = 0.0_rk; tbud_pe = 0.0_rk; tbud_vc = 0.0_rk
      !<--- jsasaki 2026-11-22
      hclosure = closure
      vclosure = vertical_closure
      courant = max_courant
      nsub_max = max_substeps
   end subroutine

   subroutine transport_interval(t0, dt, nvar, c)
      ! advance concentrations c and the driver volume over [t0, t0+dt], splitting at record boundaries
      real(rk), intent(in)    :: t0, dt
      integer,  intent(in)    :: nvar
      real(rk), intent(inout) :: c(nlayer, nbox, nvar)
      real(rk) :: t, t1, te
      integer :: r
      t = t0
      t1 = t0 + dt
      !---> jsasaki 2026-11-22: review r1 #1: split at the actual record boundaries with a tolerance from the
      ! floating-point spacing of the times (the relative 1e-9 was 5 s at the 1858 epoch and dropped time)
      do while (t < t1 - time_tol)
         r = record_of_time(t)
         call load_record(r)
         if (abs(t - rec_time(r)) <= time_tol) call check_volume_drift(r)
         te = min(t1, rec_time(r+1))
         if (te - t <= time_tol) then
            t = te
            cycle
         end if
         call transport_piece(t, te - t, nvar, c)
         t = te
      end do
      ! the final boundary as well
      r = record_of_time(t1)
      if (abs(t1 - rec_time(r)) <= time_tol) call check_volume_drift(r)
      if (r == nrec .and. abs(t1 - rec_time(nrec+1)) <= time_tol) call check_volume_drift(nrec+1)
      !<--- jsasaki 2026-11-22
   end subroutine

   subroutine effective_rates(fa, fb, up, dn)
      real(rk), intent(out) :: fa(nlink), fb(nlink), up(:,:), dn(:,:)
      real(rk) :: net
      integer :: l
      if (hclosure == 'twoway') then
         fa = rq_ab
         fb = rq_ba
      else
         do l = 1, nlink
            net = rq_ab(l) - rq_ba(l)
            fa(l) = max(net, 0.0_rk)
            fb(l) = max(-net, 0.0_rk)
         end do
      end if
      if (vclosure == 'twoway') then
         up = rw_up
         dn = rw_dn
      else
         up = max(rw_up - rw_dn, 0.0_rk)
         dn = max(rw_dn - rw_up, 0.0_rk)
      end if
   end subroutine

   ! jsasaki 2026-11-22: review r1 #4 #7 #8 #11: piece start time for averaged boundary concentrations, evaporation
   ! and volume corrections in the outflow bound, per-box budgets
   subroutine transport_piece(tp, tau, nvar, c)
      real(rk), intent(in)    :: tp, tau
      integer,  intent(in)    :: nvar
      real(rk), intent(inout) :: c(nlayer, nbox, nvar)
      real(rk) :: fa(nlink), fb(nlink), up(size(rw_up,1), nbox), dn(size(rw_up,1), nbox)
      real(rk) :: out(nlayer, nbox), cmax
      real(rk), allocatable :: c_save(:,:,:), v_save(:,:)
      real(rk), allocatable :: br(:,:), bi(:,:), bo(:,:), bp(:,:), bv(:,:), bx(:,:)   ! jsasaki 2026-11-22: review r2 #4: bx
      integer :: nsub, isub, l, a, ka, bb, kk, i, k, b
      logical :: ok

      if (.not. tau > 0.0_rk) return
      call effective_rates(fa, fb, up, dn)

      ! explicit outflow rate of every cell (the diagonal of the explicit map)
      out = 0.0_rk
      do l = 1, nlink
         a = link_a(l); ka = link_ka(l); bb = link_b(l); kk = link_kb(l)
         out(ka, a) = out(ka, a) + fa(l) + rh_exch(l)
         if (bb /= 0) out(kk, bb) = out(kk, bb) + fb(l) + rh_exch(l)
      end do
      do i = 1, nriver
         b = river_box(i)
         do k = kb(b), nlayer
            if (rq_river(k, i) < 0.0_rk) out(k, b) = out(k, b) - rq_river(k, i)
         end do
      end do
      do b = 1, nbox
         ! evaporation removes mass of the tracers that carry their concentration with P-E (#4)
         if (any_pe_conc .and. rq_pe(b) < 0.0_rk) out(nlayer, b) = out(nlayer, b) - rq_pe(b)
         ! negative volume corrections remove water with the cell's concentration (#8)
         if (rq_wctol(b) < 0.0_rk) out(kb(b), b) = out(kb(b), b) - rq_wctol(b)
         do k = kb(b), nlayer
            if (rq_hand(k, b) < 0.0_rk) out(k, b) = out(k, b) - rq_hand(k, b)
         end do
      end do
      cmax = 0.0_rk
      do b = 1, nbox
         do k = kb(b), nlayer
            cmax = max(cmax, tau*out(k, b)/vol(k, b))
         end do
      end do
      nsub = max(1, ceiling(cmax/courant))

      allocate(c_save(nlayer, nbox, nvar), v_save(nlayer, nbox))
      allocate(br(nbox, nvar), bi(nbox, nvar), bo(nbox, nvar), bp(nbox, nvar), bv(nbox, nvar), bx(nbox, nvar))   ! jsasaki 2026-11-22: review r2 #4
      c_save = c
      v_save = vol
      do
         if (nsub > nsub_max) call fatal('transport_piece', 'no admissible transport sub-step: the number of '// &
            'sub-steps exceeds max_substeps (volume would become non-positive?)')
         br = 0.0_rk; bi = 0.0_rk; bo = 0.0_rk; bp = 0.0_rk; bv = 0.0_rk; bx = 0.0_rk   ! jsasaki 2026-11-22: review r2 #4
         ok = .true.
         do isub = 1, nsub
            ! the prescribed river/OBC concentrations averaged over this sub-step (#7)
            call update_bc_avg(tp + (isub - 1)*(tau/nsub), tp + isub*(tau/nsub))
            call substep(tau/nsub, nvar, c, fa, fb, up, dn, out, br, bi, bo, bp, bv, bx, ok)   ! jsasaki 2026-11-22: review r2 #4
            if (.not. ok) exit
         end do
         if (ok) exit
         c = c_save
         vol = v_save
         nsub = 2*nsub
         n_retries_total = n_retries_total + 1
      end do
      tbud_river = tbud_river + br
      tbud_obc_in = tbud_obc_in + bi
      tbud_obc_out = tbud_obc_out + bo
      tbud_pe = tbud_pe + bp
      tbud_vc = tbud_vc + bv
      tbud_ex = tbud_ex + bx   ! jsasaki 2026-11-22: review r2 #4
      n_substeps_total = n_substeps_total + nsub
      n_pieces_total = n_pieces_total + 1
      max_substeps_used = max(max_substeps_used, nsub)
      do b = 1, nbox
         thick(:, b) = vol(:, b)/area(b)
      end do
   end subroutine transport_piece

   ! jsasaki 2026-11-22: review r1 #8 #11: volume corrections (bv) and per-box budgets
   ! jsasaki 2026-11-22: review r2 #4: bx, the signed internal link transfer into each box
   subroutine substep(dt, nvar, c, fa, fb, up, dn, out, br, bi, bo, bp, bv, bx, ok)
      real(rk), intent(in)    :: dt
      integer,  intent(in)    :: nvar
      real(rk), intent(inout) :: c(nlayer, nbox, nvar)
      real(rk), intent(in)    :: fa(nlink), fb(nlink), up(:,:), dn(:,:), out(nlayer, nbox)
      real(rk), intent(inout) :: br(nbox, nvar), bi(nbox, nvar), bo(nbox, nvar), bp(nbox, nvar), bv(nbox, nvar)
      real(rk), intent(inout) :: bx(nbox, nvar)   ! jsasaki 2026-11-22: review r2 #4
      logical,  intent(inout) :: ok
      real(rk) :: dv(nlayer, nbox), dm(nlayer, nbox, nvar), vn(nlayer), f, cext, q
      real(rk) :: lo(nlayer), di(nlayer), upc(nlayer), cp(nlayer), den(nlayer), rhs(nlayer)
      integer :: l, a, ka, bb, kk, j, i, b, k, k0

      ! diagonal of the explicit map
      do b = 1, nbox
         do k = kb(b), nlayer
            if (vol(k, b) - dt*out(k, b) < 0.0_rk) then
               ok = .false.
               return
            end if
         end do
      end do

      dv = 0.0_rk
      dm = 0.0_rk
      do l = 1, nlink
         a = link_a(l); ka = link_ka(l); bb = link_b(l); kk = link_kb(l)
         if (bb /= 0) then
            dv(ka, a)  = dv(ka, a)  - dt*(fa(l) - fb(l))
            dv(kk, bb) = dv(kk, bb) + dt*(fa(l) - fb(l))
            do j = 1, nvar
               f = dt*(fa(l)*c(ka, a, j) - fb(l)*c(kk, bb, j) + rh_exch(l)*(c(ka, a, j) - c(kk, bb, j)))
               dm(ka, a, j)  = dm(ka, a, j)  - f
               dm(kk, bb, j) = dm(kk, bb, j) + f
               bx(a, j) = bx(a, j) - f    ! jsasaki 2026-11-22: review r2 #4
               bx(bb, j) = bx(bb, j) + f
            end do
         else
            dv(ka, a) = dv(ka, a) + dt*(fb(l) - fa(l))
            do j = 1, nvar
               if (obc_zero_gradient(j)) then
                  cext = c(ka, a, j)
               else
                  cext = c_obc(l, j)
               end if
               dm(ka, a, j) = dm(ka, a, j) + dt*((fb(l) + rh_exch(l))*cext - (fa(l) + rh_exch(l))*c(ka, a, j))
               bi(a, j) = bi(a, j) + dt*(fb(l) + rh_exch(l))*cext   ! jsasaki 2026-11-22: review r1 #11: per box
               bo(a, j) = bo(a, j) + dt*(fa(l) + rh_exch(l))*c(ka, a, j)
            end do
         end if
      end do
      do i = 1, nriver
         b = river_box(i)
         do k = kb(b), nlayer
            q = rq_river(k, i)
            if (q == 0.0_rk) cycle
            dv(k, b) = dv(k, b) + dt*q
            do j = 1, nvar
               if (q < 0.0_rk .or. riv_zero_gradient(j)) then
                  f = dt*q*c(k, b, j)
               else
                  f = dt*q*c_riv(i, j)
               end if
               dm(k, b, j) = dm(k, b, j) + f
               br(b, j) = br(b, j) + f   ! jsasaki 2026-11-22: review r1 #11: per box
            end do
         end do
      end do
      do b = 1, nbox
         q = rq_pe(b)
         if (q == 0.0_rk) cycle
         dv(nlayer, b) = dv(nlayer, b) + dt*q
         do j = 1, nvar
            if (pe_carries_conc(j)) then
               f = dt*q*c(nlayer, b, j)
               dm(nlayer, b, j) = dm(nlayer, b, j) + f
               bp(b, j) = bp(b, j) + f   ! jsasaki 2026-11-22: review r1 #11: per box
            end if
         end do
      end do
      !---> jsasaki 2026-11-22: review r1 #8: volume corrections of the operator (WCTOL into the bottom layer,
      ! D-DTFA hand-over); they move water with the receiving cell's own concentration (concentration-preserving,
      ! like the FVCOM tracer update they correct), booked as their own budget term
      do b = 1, nbox
         do k = kb(b), nlayer
            q = rq_hand(k, b)
            if (k == kb(b)) q = q + rq_wctol(b)
            if (q == 0.0_rk) cycle
            dv(k, b) = dv(k, b) + dt*q
            do j = 1, nvar
               f = dt*q*c(k, b, j)
               dm(k, b, j) = dm(k, b, j) + f
               bv(b, j) = bv(b, j) + f
            end do
         end do
      end do
      !<--- jsasaki 2026-11-22

      ! explicit result in mass coordinates; then the implicit vertical solve per box column
      do b = 1, nbox
         k0 = kb(b)
         do k = k0, nlayer
            vn(k) = vol(k, b) + dv(k, b)
            if (k < nlayer) vn(k) = vn(k) + dt*(dn(k, b) - up(k, b))
            if (k > k0)     vn(k) = vn(k) + dt*(up(k-1, b) - dn(k-1, b))
            if (.not. vn(k) > 0.0_rk) then
               ok = .false.
               return
            end if
         end do
         do k = k0, nlayer
            di(k) = vn(k)
            lo(k) = 0.0_rk
            upc(k) = 0.0_rk
            if (k < nlayer) then
               di(k) = di(k) + dt*(up(k, b) + rkc(k, b))
               upc(k) = -dt*(dn(k, b) + rkc(k, b))
            end if
            if (k > k0) then
               di(k) = di(k) + dt*(dn(k-1, b) + rkc(k-1, b))
               lo(k) = -dt*(up(k-1, b) + rkc(k-1, b))
            end if
         end do
         ! Thomas factorisation (shared by all variables)
         den(k0) = di(k0)
         cp(k0) = upc(k0)/den(k0)
         do k = k0 + 1, nlayer
            den(k) = di(k) - lo(k)*cp(k-1)
            cp(k) = upc(k)/den(k)
         end do
         do j = 1, nvar
            rhs(k0) = (vol(k0, b)*c(k0, b, j) + dm(k0, b, j))/den(k0)
            do k = k0 + 1, nlayer
               rhs(k) = (vol(k, b)*c(k, b, j) + dm(k, b, j) - lo(k)*rhs(k-1))/den(k)
            end do
            c(nlayer, b, j) = rhs(nlayer)
            do k = nlayer - 1, k0, -1
               c(k, b, j) = rhs(k) - cp(k)*c(k+1, b, j)
            end do
         end do
         vol(k0:nlayer, b) = vn(k0:nlayer)
      end do
   end subroutine substep

   subroutine sinking_step(dt, nvar, c, w)
      ! implicit upwind for FABM vertical velocities w (m s-1, positive up) in slot order; zero flux through the
      ! surface and the bed (ERSEM deposits in its own bottom routine). Conservative: sum(thick*c) is unchanged.
      real(rk), intent(in)    :: dt
      integer,  intent(in)    :: nvar
      real(rk), intent(inout) :: c(nlayer, nbox, nvar)
      real(rk), intent(in)    :: w(nlayer, nbox, nvar)
      real(rk) :: wi(nlayer), lo(nlayer), di(nlayer), upc(nlayer), cp(nlayer), den(nlayer), rhs(nlayer)
      integer :: b, j, k, k0
      do b = 1, nbox
         k0 = kb(b)
         if (k0 == nlayer) cycle
         do j = 1, nvar
            if (all(w(k0:nlayer, b, j) == 0.0_rk)) cycle
            do k = k0, nlayer - 1
               wi(k) = 0.5_rk*(w(k, b, j) + w(k+1, b, j))
            end do
            do k = k0, nlayer
               di(k) = thick(k, b)
               lo(k) = 0.0_rk
               upc(k) = 0.0_rk
               if (k < nlayer) then
                  di(k) = di(k) + dt*max(wi(k), 0.0_rk)
                  upc(k) = -dt*max(-wi(k), 0.0_rk)
               end if
               if (k > k0) then
                  di(k) = di(k) + dt*max(-wi(k-1), 0.0_rk)
                  lo(k) = -dt*max(wi(k-1), 0.0_rk)
               end if
            end do
            den(k0) = di(k0)
            cp(k0) = upc(k0)/den(k0)
            rhs(k0) = thick(k0, b)*c(k0, b, j)/den(k0)
            do k = k0 + 1, nlayer
               den(k) = di(k) - lo(k)*cp(k-1)
               cp(k) = upc(k)/den(k)
               rhs(k) = (thick(k, b)*c(k, b, j) - lo(k)*rhs(k-1))/den(k)
            end do
            c(nlayer, b, j) = rhs(nlayer)
            do k = nlayer - 1, k0, -1
               c(k, b, j) = rhs(k) - cp(k)*c(k+1, b, j)
            end do
         end do
      end do
   end subroutine sinking_step

end module box_transport
