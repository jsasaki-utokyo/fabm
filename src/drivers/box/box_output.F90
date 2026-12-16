! Box driver for FABM: NetCDF output (box-layer states and diagnostics in operator layer order, 1 = surface) and
! conserved-quantity budgets per box and for the domain.
module box_output

   use netcdf
   use box_shared
#ifdef FABM_BOX_MUSE_FLUFF
   use box_muse_cfg, only: fluff_on, ndep, pairs
#endif
   use box_fabm, only: model, n_int, n_bt, n_sf, numc, ncq, cc, cq_names, cq_units, &
                       led_n, led_hz_n, led_face_n, harv_n, led_name, led_hz_name, led_face_name, harv_name, led_units, &
                       led_hz_units, led_face_units, harv_units, led_cum, led_hz_cum, led_face_cum, harv_cum   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2

   implicit none

   private
   public init_output, write_output, close_output
   !---> jsasaki 2026-11-22: review r1 #11: budget terms per box and conserved quantity; domain = sum over boxes
   public bud, bud_total0, nterm, term_names, it_river, it_obc_in, it_obc_out, it_pe, it_vcorr, it_transport, &
          it_sinking, it_bio, it_surface, it_bottom, it_repair, it_exchange
   !---> jsasaki 2026-11-22: muse-ersem-box review r3 #3: with the MUSE bed (BOX_MUSE build) a 13th term, the change of
   ! the host totals in the bed steps (water + receivers -> bed, negative = into the bed); the default build keeps 12
   public noclobber   ! jsasaki 2026-11-22: review r3 #1
#ifdef BOX_MUSE
   public it_bed
   integer, parameter :: nterm = 13
   integer, parameter :: it_bed = 13
#else
   integer, parameter :: nterm = 12   ! jsasaki 2026-11-22: review r2 #4: + exchange (internal link transfers)
#endif
   !<--- jsasaki 2026-11-22
   integer, parameter :: it_river = 1, it_obc_in = 2, it_obc_out = 3, it_pe = 4, it_vcorr = 5, it_transport = 6, &
                         it_sinking = 7, it_bio = 8, it_surface = 9, it_bottom = 10, it_repair = 11, &
                         it_exchange = 12
   character(len=16), parameter :: term_names(nterm) = [character(len=16) :: 'river', 'obc_in', 'obc_out', 'pe', &
      'vcorr', 'transport_change', 'sinking_change', 'bio_change', 'surface_flux', 'bottom_flux', 'repair', &
#ifdef BOX_MUSE
      'exchange', 'bed_exchange']   ! jsasaki 2026-11-22: muse-ersem-box review r3 #3
#else
      'exchange']
#endif
   character(len=128), parameter :: term_long(nterm) = [character(len=128) :: 'cumulative river input', &
      'cumulative open-boundary inflow', 'cumulative open-boundary outflow', &
      'cumulative P-E input (no_precipitation_dilution)', &
      'cumulative operator volume corrections (q_wctol, q_handover) at the cell concentration', &
      'cumulative change during transport (= river + obc_in - obc_out + pe + vcorr + internal exchange)', &
      'cumulative change during sinking (0)', 'cumulative change during the FABM step', &
      'cumulative net surface source (stage-weighted rates of accepted steps)', &
      'cumulative net bottom source incl. pelagic exchange (stage-weighted rates of accepted steps)', &
      'cumulative signed amount created by repairs', &
#ifdef BOX_MUSE
      'cumulative signed internal link transfer into the box (sums to zero over the domain)', &
      'cumulative change of water + receivers in the MUSE bed steps (negative = into the bed)']   ! jsasaki 2026-11-22: review r3 #3
#else
      'cumulative signed internal link transfer into the box (sums to zero over the domain)']
#endif
   integer, allocatable :: v_cq_box(:), v_cq_tot(:), v_dom(:,:), v_box(:,:)
   logical :: budgets = .true.
   ! jsasaki 2026-11-22: muse-ersem-box review r3 #1: create the NetCDF output only if it does not exist (set by the
   ! MUSE preflight; the default build keeps overwriting)
   logical :: noclobber = .false.
   real(rk), allocatable :: bud(:,:,:)      ! (nbox, ncq, nterm), units of the quantity * m3
   real(rk), allocatable :: bud_total0(:)   ! (ncq) domain totals at the start
   !<--- jsasaki 2026-11-22

   real(rk), parameter :: fill = -1.0e30_rk
   integer :: ncid = -1, irec = 0
   integer, public :: sync_every = 1   ! jsasaki 2026-11-22: box-ersem M5: nf90_sync every N outputs (0: at close)
   integer :: d_time, d_box, d_layer
   integer :: v_time, v_vol, v_temp, v_salt, v_thick
   integer, allocatable :: v_state(:), v_diag_int(:), v_diag_hz(:)
   integer, allocatable :: v_led(:), v_ledhz(:), v_ledface(:), v_harv(:)   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2

contains

   subroutine check(status, where)
      integer,          intent(in) :: status
      character(len=*), intent(in) :: where
      if (status /= nf90_noerr) call fatal('box_output', trim(where)//': '//trim(nf90_strerror(status)))
   end subroutine

   subroutine def_var(name, dims, units, long_name, id)
      character(len=*), intent(in) :: name, units, long_name
      integer,          intent(in) :: dims(:)
      integer,          intent(out) :: id
      call check(nf90_def_var(ncid, trim(name), nf90_double, dims, id), 'define '//trim(name))
      call check(nf90_put_att(ncid, id, 'units', trim(units)), 'units '//trim(name))
      call check(nf90_put_att(ncid, id, 'long_name', trim(long_name)), 'long_name '//trim(name))
      if (size(dims) > 1) call check(nf90_put_att(ncid, id, '_FillValue', fill), 'fill '//trim(name))
   end subroutine

   subroutine init_output(path, with_budgets, title)
      character(len=*), intent(in) :: path, title
      logical,          intent(in) :: with_budgets
      integer :: j, q, d3(3), d2(2), it   ! jsasaki 2026-11-22: review r1 #11: it (budget term)
      character(len=128) :: u            ! jsasaki 2026-11-22: review r1 #11: units of the budget variables
      integer :: v_area, v_kbot

      budgets = with_budgets
      ! jsasaki 2026-11-22: review r3 #1: no-clobber creation with the MUSE bed
      call check(nf90_create(path, ior(merge(nf90_noclobber, nf90_clobber, noclobber), nf90_netcdf4), ncid), &
                 'create '//trim(path))
      call check(nf90_def_dim(ncid, 'layer', nlayer, d_layer), 'dim layer')
      call check(nf90_def_dim(ncid, 'box', nbox, d_box), 'dim box')
      call check(nf90_def_dim(ncid, 'time', nf90_unlimited, d_time), 'dim time')
      d3 = (/d_layer, d_box, d_time/)
      d2 = (/d_box, d_time/)
      call check(nf90_put_att(ncid, nf90_global, 'title', trim(title)), 'title')
      call check(nf90_put_att(ncid, nf90_global, 'source', 'FABM box driver (fabm/src/drivers/box)'), 'source')
      call check(nf90_put_att(ncid, nf90_global, 'layer_order', '1 = surface (operator convention)'), 'order')
      call check(nf90_def_var(ncid, 'time', nf90_double, (/d_time/), v_time), 'time')
      call check(nf90_put_att(ncid, v_time, 'units', trim(time_units)), 'time units')
      call def_var('area', (/d_box/), 'm2', 'box area', v_area)
      call check(nf90_def_var(ncid, 'kbot', nf90_int, (/d_box/), v_kbot), 'kbot')
      call def_var('volume', d3, 'm3', 'box-layer volume integrated by the driver', v_vol)
      call def_var('thickness', d3, 'm', 'layer thickness', v_thick)
      call def_var('temp', d3, 'degC', 'temperature (operator)', v_temp)
      call def_var('salt', d3, 'PSU', 'salinity (operator)', v_salt)

      allocate(v_state(numc))
      do j = 1, n_int
         associate (v => model%interior_state_variables(j))
            call def_var(v%name, d3, v%units, v%long_name, v_state(j))
         end associate
      end do
      do j = 1, n_bt
         associate (v => model%bottom_state_variables(j))
            call def_var(v%name, d2, v%units, v%long_name, v_state(n_int + j))
         end associate
      end do
      do j = 1, n_sf
         associate (v => model%surface_state_variables(j))
            call def_var(v%name, d2, v%units, v%long_name, v_state(n_int + n_bt + j))
         end associate
      end do
      allocate(v_diag_int(size(model%interior_diagnostic_variables)))
      v_diag_int = -1
      do j = 1, size(model%interior_diagnostic_variables)
         associate (v => model%interior_diagnostic_variables(j))
            if (v%save) call def_var(v%name, d3, v%units, v%long_name, v_diag_int(j))
         end associate
      end do
      allocate(v_diag_hz(size(model%horizontal_diagnostic_variables)))
      v_diag_hz = -1
      do j = 1, size(model%horizontal_diagnostic_variables)
         associate (v => model%horizontal_diagnostic_variables(j))
            if (v%save) call def_var(v%name, d2, v%units, v%long_name, v_diag_hz(j))
         end associate
      end do

      !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: the accepted-stage ledger series (cumulative per box, from the run
      ! start); none when the ledger is off, so the file is unchanged
      allocate(v_led(led_n), v_ledhz(led_hz_n), v_ledface(led_face_n), v_harv(harv_n))
      do j = 1, led_n
         call def_var('ledger_'//trim(led_name(j)), d2, trim(led_units(j))//'', 'cumulative accepted-stage integral of '// &
                      trim(led_name(j))//' (volume-weighted V/A, per box area, rate per day x stage length in days)', v_led(j))
      end do
      do j = 1, led_hz_n
         call def_var('ledger_hz_'//trim(led_hz_name(j)), d2, trim(led_hz_units(j))//'', &
                      'cumulative accepted-stage integral of '//trim(led_hz_name(j))//' (rate per day x stage length in days)', &
                      v_ledhz(j))
      end do
      do j = 1, led_face_n
         call def_var('ledger_face_'//trim(led_face_name(j)), d2, trim(led_face_units(j)), &
                      'cumulative inventory change of '//trim(led_face_name(j))// &
                      ' below the face in the sinking steps (sum thickness x concentration, per box area)', v_ledface(j))
      end do
      do j = 1, harv_n
         call def_var('ledger_harvest_'//trim(harv_name(j)), d2, trim(harv_units(j)), &
                      'cumulative amount harvested from the receiver '//trim(harv_name(j))//' by the bed steps (per box area)', &
                      v_harv(j))
#ifdef FABM_BOX_MUSE_FLUFF
         if (fluff_on.and.j>ndep) then
            associate (p=>pairs(j-ndep))
               call check(nf90_put_att(ncid,v_harv(j),'mobile',trim(p%mobile)),'harvest mobile')
               call check(nf90_put_att(ncid,v_harv(j),'fluff_slot',p%slot),'harvest slot')
               call check(nf90_put_att(ncid,v_harv(j),'to_native',p%scale),'harvest scale')
            end associate
         end if
#endif
      end do
      !<--- jsasaki 2026-11-28
      !---> jsasaki 2026-11-22: review r1 #11: per-box budget terms; the units are built in a variable (the
      ! associate of an expression wrote empty units with ifx)
      allocate(bud(nbox, ncq, nterm), bud_total0(ncq))
      bud = 0.0_rk
      bud_total0 = 0.0_rk
      if (budgets) then
         allocate(v_cq_box(ncq), v_cq_tot(ncq), v_dom(ncq, nterm), v_box(ncq, nterm))
         do q = 1, ncq
            u = trim(cq_units(q))//' m3'
            if (len_trim(cq_units(q)) == 0) call fatal('init_output', 'conserved quantity without units: '//trim(cq_names(q)))
            call def_var(trim(cq_names(q))//'_box_total', d2, u, trim(cq_names(q))// &
                         ' per box incl. interfaces (bed, surface)', v_cq_box(q))
            call def_var(trim(cq_names(q))//'_total', (/d_time/), u, trim(cq_names(q))//' domain total', v_cq_tot(q))
            do it = 1, nterm
               call def_var(trim(cq_names(q))//'_'//trim(term_names(it)), (/d_time/), u, trim(term_long(it))// &
                            ' (domain)', v_dom(q, it))
               call def_var(trim(cq_names(q))//'_box_'//trim(term_names(it)), d2, u, trim(term_long(it))// &
                            ' (per box)', v_box(q, it))
            end do
         end do
      end if
      !<--- jsasaki 2026-11-22
      call check(nf90_enddef(ncid), 'enddef')
      call check(nf90_put_var(ncid, v_area, area), 'area')
      call check(nf90_put_var(ncid, v_kbot, kbot), 'kbot')
   end subroutine init_output

   subroutine to_layers(s, a)
      ! slot order -> operator layer order, fill below the bed
      real(rk), intent(in)  :: s(nlayer, nbox)
      real(rk), intent(out) :: a(nlayer, nbox)
      integer :: b, l
      a = fill
      do b = 1, nbox
         do l = 1, kbot(b)
            a(l, b) = s(nlayer + 1 - l, b)
         end do
      end do
   end subroutine

   subroutine put3(id, s)
      integer,  intent(in) :: id
      real(rk), intent(in) :: s(nlayer, nbox)
      real(rk) :: a(nlayer, nbox)
      call to_layers(s, a)
      call check(nf90_put_var(ncid, id, a, start=(/1, 1, irec/), count=(/nlayer, nbox, 1/)), 'put 3d')
   end subroutine

   subroutine put2(id, s)
      integer,  intent(in) :: id
      real(rk), intent(in) :: s(nbox)
      call check(nf90_put_var(ncid, id, s, start=(/1, irec/), count=(/nbox, 1/)), 'put 2d')
   end subroutine

   subroutine put1(id, s)
      integer,  intent(in) :: id
      real(rk), intent(in) :: s
      call check(nf90_put_var(ncid, id, (/s/), start=(/irec/), count=(/1/)), 'put 1d')
   end subroutine

   subroutine write_output(t, totals)
      real(rk), intent(in) :: t
      real(rk), intent(in) :: totals(nbox, ncq)
      real(rk) :: c3(nlayer, nbox, numc), h(nbox)
      real(rk), pointer :: p2(:,:), p1(:)
      integer :: j, b, q, it   ! jsasaki 2026-11-22: review r1 #11: it (budget term)

      irec = irec + 1
      call check(nf90_put_var(ncid, v_time, (/t/), start=(/irec/), count=(/1/)), 'time')
      call put3(v_vol, vol)
      call put3(v_thick, thick)
      call put3(v_temp, temp)
      call put3(v_salt, salt)
      c3 = reshape(cc, (/nlayer, nbox, numc/))
      do j = 1, n_int
         call put3(v_state(j), c3(:, :, j))
      end do
      do j = n_int + 1, n_int + n_bt
         do b = 1, nbox
            h(b) = c3(kb(b), b, j)
         end do
         call put2(v_state(j), h)
      end do
      do j = n_int + n_bt + 1, numc
         call put2(v_state(j), c3(nlayer, :, j))
      end do
      do j = 1, size(v_diag_int)
         if (v_diag_int(j) == -1) cycle
         p2 => model%get_interior_diagnostic_data(j)
         if (associated(p2)) call put3(v_diag_int(j), p2)
      end do
      do j = 1, size(v_diag_hz)
         if (v_diag_hz(j) == -1) cycle
         p1 => model%get_horizontal_diagnostic_data(j)
         if (associated(p1)) call put2(v_diag_hz(j), p1)
      end do
      !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: the ledger series
      do j = 1, led_n
         call put2(v_led(j), led_cum(:, j))
      end do
      do j = 1, led_hz_n
         call put2(v_ledhz(j), led_hz_cum(:, j))
      end do
      do j = 1, led_face_n
         call put2(v_ledface(j), led_face_cum(:, j))
      end do
      do j = 1, harv_n
         call put2(v_harv(j), harv_cum(:, j))
      end do
      !<--- jsasaki 2026-11-28
      if (budgets) then
         ! jsasaki 2026-11-22: review r1 #11: every term per box and for the domain
         do q = 1, ncq
            call put2(v_cq_box(q), totals(:, q))
            call put1(v_cq_tot(q), sum(totals(:, q)))
            do it = 1, nterm
               call put1(v_dom(q, it), sum(bud(:, q, it)))
               call put2(v_box(q, it), bud(:, q, it))
            end do
         end do
      end if
      ! jsasaki 2026-11-22: box-ersem M5: sync every sync_every outputs (the close flushes the rest)
      if (sync_every > 0) then
         if (mod(irec, sync_every) == 0) call check(nf90_sync(ncid), 'sync')
      end if
   end subroutine write_output

   subroutine close_output()
      if (ncid /= -1) call check(nf90_close(ncid), 'close output')
      ncid = -1
   end subroutine

end module box_output
