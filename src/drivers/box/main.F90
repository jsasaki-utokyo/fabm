! FABM box driver: FABM (e.g. ERSEM) in a network of box-layers driven by a box operator recorded from FVCOM.
! Usage: fabm_box [config.nml]      (default box.nml)
! Design: TB-FVCOM box-ersem/docs/design.md section 5; input contract: box-ersem/docs/box_operator_format.md.
!
! Per biological step dt_bio (seconds):
!   1. transport (box_transport): sub-stepped, conservative, positivity-checked; volumes from the same flows
!   2. sinking (FABM vertical velocities, implicit upwind, zero flux through the bed)
!   3. FABM step (box_fabm): prepare_inputs + surface/bottom/interior sources, ODE (Euler/RK/Patankar),
!      adaptive halving, validity checks without silent clipping
!   4. optional benthic hook (MUSE extension point), budgets, output
program fabm_box

   use netcdf
   use fabm, only: fabm_initialize_library
   use fabm_driver, only: driver
   use box_shared
   use box_config
   use box_operator
   use box_bc, only: init_bc
   use box_transport
   use box_fabm
   use box_output
#ifdef BOX_MUSE
   ! jsasaki 2026-11-22: muse-ersem-box: the MUSE bed on MPI ranks 1..nbox (box_muse, box_muse_server)
   use box_muse
#endif

   implicit none

   character(len=pathlen) :: cfg
   real(rk) :: t, wall_tr, wall_sk, wall_bio, wall_tot
   integer(kind=8) :: c0, c1, crate, cstart
   integer :: nsteps, istep, nout, j, b, q, ncell_used
   real(rk), allocatable :: tot0(:,:), tot1(:,:), m0(:), m1(:), wv(:,:,:)
   ! jsasaki 2026-11-22: review r1 #5 #11: record pieces of a step; per-box boundary budgets
   real(rk), allocatable :: tr_change(:), sk_change(:), bio_change(:), mass_start(:)
   real(rk), allocatable :: br0(:,:), bi0(:,:), bo0(:,:), bp0(:,:), bv0(:,:), bx0(:,:)   ! jsasaki 2026-11-22: review r2 #4: bx0
   real(rk) :: tend, tp1, dtp, bnd
   integer :: ir
   character(len=64), allocatable :: names(:)
   logical, allocatable :: nrd(:), npd(:)
   logical :: ok
   character(len=512) :: line
   character(len=16) :: tail   ! jsasaki 2026-11-22: muse-ersem-box review r4 #6: the bed-hook column

   allocate(type_box_driver::driver)
   call fabm_initialize_library()

   cfg = 'box.nml'
   if (command_argument_count() >= 1) call get_command_argument(1, cfg)
#ifdef BOX_MUSE
   ! jsasaki 2026-11-22: muse-ersem-box: MPI start; the bed ranks serve their column and stop inside
   call muse_mpi_start(cfg)
#endif
   call logmsg('------------------------------------------------------------------------')
   call logmsg('FABM box driver; configuration: '//trim(cfg))
   call read_config(cfg)

   call open_operator(operator_file, exchange_file)
   write (line, '(a,i0,a,i0,a,i0,a,i0,a,i0,a)') 'operator: ', nbox, ' boxes, ', nlayer, ' layer slots, ', nlink, &
      ' links (', nobc, ' open boundary), ', nriver, ' rivers'
   call logmsg(trim(line))
   if (len_trim(start) > 0) then
      t_start = datetime_to_model_time(start)
   else
      t_start = rec_time(1)
   end if
   if (len_trim(stop) > 0) then
      t_stop = datetime_to_model_time(stop)
   else
      t_stop = rec_time(nrec + 1)
   end if
   if (t_start < rec_time(1) - 1.0e-6_rk .or. t_stop > rec_time(nrec+1) + 1.0e-6_rk .or. .not. t_stop > t_start) &
      call fatal('fabm_box', 'start/stop must lie inside the operator period and stop > start')
   ! jsasaki 2026-11-22: review r2 #6: a final partial step reaches the exact stop (no multiple of dt_bio required)
   nsteps = ceiling((t_stop - t_start)/dt_bio - time_tol/dt_bio)
   if (nsteps < 1) call fatal('fabm_box', 'stop must be later than start')
   nout = nint(output_interval/dt_bio)
   call logmsg('period: '//model_time_string(t_start)//' to '//model_time_string(t_stop))
   write (line, '(a,f10.2,a,i0,a,i0,a,a,a,a)') 'dt_bio = ', dt_bio, ' s, steps = ', nsteps, ', ode_method = ', &
      ode_method, ', closure = ', trim(closure), ', vertical_closure = ', trim(vertical_closure)
   call logmsg(trim(line))

   ! geometry and environment at the start
   call read_initial_volume(t_start)
   allocate(thick(nlayer, nbox), zdepth(nlayer, nbox), pres(nlayer, nbox), hcol(nbox))
   call load_record(record_of_time(t_start))
   call update_geometry()
   ncell_used = sum(kbot)

   ! FABM
#ifdef BOX_MUSE
   ! jsasaki 2026-11-22: muse-ersem-box: the diagnostics the bed reads (bed PAR, TA) must be computed
   if (benthic_model == 'muse') call muse_extra_diagnostics(benthic_config, output_diagnostics)
#endif
   call init_fabm(fabm_yaml, dt_bio, ode_method, adaptive_dt, min_dt_fraction, repair_state, env_names, env_values, &
                  output_diagnostics)
   allocate(names(n_int), nrd(n_int), npd(n_int))
   do j = 1, n_int
      names(j) = model%interior_state_variables(j)%name
      nrd(j) = model%interior_state_variables(j)%no_river_dilution
      npd(j) = model%interior_state_variables(j)%no_precipitation_dilution
   end do
   call init_bc(names, nrd, bc_file, obc_default, river_default, obc_names, obc_values, river_names, river_values)
   call init_transport(n_int, npd, closure, vertical_closure, max_courant, max_substeps)
   t_model = t_start
   call initialize_state()
   if (len_trim(init_file) > 0) call read_init_file(init_file)
#ifdef BOX_MUSE
   ! jsasaki 2026-11-22: muse-ersem-box review r1 #1: the receivers start empty (the bed ranks hold the initial bed)
   if (benthic_model == 'muse') call muse_clear_receivers(benthic_config)
   ! jsasaki 2026-11-22: muse-ersem-box review r2 #2: a MUSE run never replaces an earlier output file
   if (benthic_model == 'muse') call muse_preflight(benthic_config, output_file)
#endif
   call link_state_global()
   !---> jsasaki 2026-11-22: review r1 #5 #6 #8 #11 #12: the initial state is validated; every biological step is
   ! split at record boundaries so that transport, sinking and FABM each use the forcing of the record they lie in;
   ! budgets per box (incl. the operator's volume corrections); diagnostics refreshed at the output state
   call validate_initial()
   call compute_weights()   ! jsasaki 2026-11-22: review r2 (r1 #6): prepare() only after the state is validated
   call prepare()

   allocate(tot0(nbox, ncq), tot1(nbox, ncq), m0(numc), m1(numc), wv(nlayer, nbox, n_int))
   allocate(tr_change(numc), sk_change(numc), bio_change(numc), mass_start(numc))
   allocate(br0(nbox, n_int), bi0(nbox, n_int), bo0(nbox, n_int), bp0(nbox, n_int), bv0(nbox, n_int))
   allocate(bx0(nbox, n_int))   ! jsasaki 2026-11-22: review r2 #4
   tr_change = 0.0_rk; sk_change = 0.0_rk; bio_change = 0.0_rk
   call state_mass(cc, mass_start)
   call compute_totals(cc, tot0)

   call init_output(output_file, output_budgets, 'box driver run: '//trim(cfg))
   sync_every = output_sync_every   ! jsasaki 2026-11-22: box-ersem M5: output sync interval
   bud_total0 = sum(tot0, dim=1)
   record_fluxes = output_budgets
   call refresh_outputs(t_start)
   call write_output(t_start, tot0)
#ifdef BOX_MUSE
   ! jsasaki 2026-11-22: muse-ersem-box: the bed columns start from the initial bottom water
   if (benthic_model == 'muse') call muse_init(benthic_config, t_start, benthic_interval*dt_bio)
#endif

   ! ------------------------------------------------------------------------------------------------ time loop
   wall_tr = 0.0_rk; wall_sk = 0.0_rk; wall_bio = 0.0_rk
   call system_clock(cstart, crate)
   do istep = 1, nsteps
      t = t_start + (istep - 1)*dt_bio
      tend = min(t_start + istep*dt_bio, t_stop)   ! jsasaki 2026-11-22: review r2 #6: partial final step
      if (istep == nsteps) tend = t_stop
      do while (t < tend - time_tol)
         ! the piece of this step inside one record
         ir = record_of_time(t)
         tp1 = min(tend, rec_time(ir + 1))
         dtp = tp1 - t

         ! 1. transport
         call system_clock(c0)
         call state_mass(cc, m0)
         call compute_totals(cc, tot0)
         br0 = tbud_river; bi0 = tbud_obc_in; bo0 = tbud_obc_out; bp0 = tbud_pe; bv0 = tbud_vc
         bx0 = tbud_ex   ! jsasaki 2026-11-22: review r2 #4
         if (transport) call transport_interval(t, dtp, n_int, cc(:, 1:n_int))
         if (check_finite_used(cc) /= 0) call fatal('fabm_box', 'non-finite state after transport')
         call load_record(ir)
         call update_geometry()
         call state_mass(cc, m1)
         tr_change = tr_change + (m1 - m0)
         call compute_totals(cc, tot1)
         bud(:, :, it_transport) = bud(:, :, it_transport) + (tot1 - tot0)
         do q = 1, ncq
            do b = 1, nbox
               bud(b, q, it_river)   = bud(b, q, it_river)   + sum(w_int(q, :)*(tbud_river(b, :) - br0(b, :)))
               bud(b, q, it_obc_in)  = bud(b, q, it_obc_in)  + sum(w_int(q, :)*(tbud_obc_in(b, :) - bi0(b, :)))
               bud(b, q, it_obc_out) = bud(b, q, it_obc_out) + sum(w_int(q, :)*(tbud_obc_out(b, :) - bo0(b, :)))
               bud(b, q, it_pe)      = bud(b, q, it_pe)      + sum(w_int(q, :)*(tbud_pe(b, :) - bp0(b, :)))
               bud(b, q, it_vcorr)   = bud(b, q, it_vcorr)   + sum(w_int(q, :)*(tbud_vc(b, :) - bv0(b, :)))
               ! jsasaki 2026-11-22: review r2 #4: internal link transfers, booked independently of the inventory
               bud(b, q, it_exchange) = bud(b, q, it_exchange) + sum(w_int(q, :)*(tbud_ex(b, :) - bx0(b, :)))
            end do
         end do
         call system_clock(c1)
         wall_tr = wall_tr + real(c1 - c0, rk)/crate

         ! 2. sinking
         if (sinking) then
            call system_clock(c0)
            m0 = m1
            tot0 = tot1
            t_model = t
            call link_state_global()
            call prepare()
            call vertical_movement(wv)
            call sinking_step(dtp, n_int, cc(:, 1:n_int), wv)
            if (check_finite_used(cc) /= 0) call fatal('fabm_box', 'non-finite state after sinking')
            call state_mass(cc, m1)
            sk_change = sk_change + (m1 - m0)
            call compute_totals(cc, tot1)
            bud(:, :, it_sinking) = bud(:, :, it_sinking) + (tot1 - tot0)
            call system_clock(c1)
            wall_sk = wall_sk + real(c1 - c0, rk)/crate
         end if

         ! 3. FABM
         call system_clock(c0)
         m0 = m1
         tot0 = tot1
         call bio_step(t, dtp)
         call state_mass(cc, m1)
         bio_change = bio_change + (m1 - m0)
         call compute_totals(cc, tot1)
         bud(:, :, it_bio) = bud(:, :, it_bio) + (tot1 - tot0)
         bud(:, :, it_surface) = sflux_cq
         bud(:, :, it_bottom) = bflux_cq
         bud(:, :, it_repair) = rep_cq
         call system_clock(c1)
         wall_bio = wall_bio + real(c1 - c0, rk)/crate
         t = tp1
      end do

      ! 4. benthic hook (MUSE)
      ! jsasaki 2026-11-22: muse-ersem-box: the MUSE bed step (from the previous bed step to tend; also at the last step)
      if (benthic_model == 'muse' .and. (mod(istep, benthic_interval) == 0 .or. istep == nsteps)) then
#ifdef BOX_MUSE
         call muse_step(tend)
#endif
      else if (benthic_model /= 'none' .and. mod(istep, benthic_interval) == 0) then
         call benthic_step(benthic_interval*dt_bio, tend, ok)
         if (.not. ok) call fatal('fabm_box', 'benthic_step failed')
      end if

      if (mod(istep, nout) == 0 .or. istep == nsteps) then
         call compute_totals(cc, tot1)
         ! jsasaki 2026-11-22: review r2 #7: forcing and geometry of the record valid at the output time (at the
         ! operator's final endpoint the last record); the integrated volume is kept
         call load_record(record_of_time(tend))
         call update_geometry()
         call refresh_outputs(tend)
         call write_output(tend, tot1)
#ifdef BOX_MUSE
         ! jsasaki 2026-11-22: muse-ersem-box: the bed columns write their flux records (MUSE flux.csv per box)
         if (benthic_model == 'muse') call muse_output(tend)
#endif
      end if
      if (mod(istep, max(1, nsteps/10)) == 0) then
         write (line, '(a,a,a,i3,a)') '  ', model_time_string(tend), '  ', nint(100.0*istep/nsteps), ' %'
         call logmsg(trim(line))
      end if
   end do
   !<--- jsasaki 2026-11-22
   call system_clock(c1)
   wall_tot = real(c1 - cstart, rk)/crate
   call close_output()

   ! ------------------------------------------------------------------------------------------------ report
   call logmsg('------------------------------------------------------------------------')
   call report_bio_statistics()
   write (line, '(a,i0,a,i0,a,i0,a,i0)') 'transport: record pieces = ', n_pieces_total, ', sub-steps = ', &
      n_substeps_total, ', largest sub-step count = ', max_substeps_used, ', positivity retries = ', n_retries_total
   call logmsg(trim(line))
   if (check_volume .and. nvol_checks > 0) then
      write (line, '(a,es10.3,a,i0,a)') 'volume: max |V_driver - V_file|/V_file = ', max_volume_drift, ' over ', &
         nvol_checks, ' record boundaries'
      call logmsg(trim(line))
   end if
   !---> jsasaki 2026-11-22: review r1 #8 #11: boundary terms incl. volume corrections; per-box budgets in the file
   call state_mass(cc, m1)
   call logmsg('mass budget per state variable (domain; interior units*m3, bed/surface units*m2):')
   line = '  name                      start          end            transport-bnd  transport-res  sinking'// &
          '        bio'
   ! jsasaki 2026-11-22: muse-ersem-box review r4 #6: + the change in the bed steps (harvest and write-back)
#ifdef BOX_MUSE
   if (benthic_model == 'muse') line = trim(line)//'            bed-hook'
#endif
   call logmsg(trim(line))
   do j = 1, numc
      if (j <= n_int) then
         bnd = sum(tbud_river(:, j)) + sum(tbud_obc_in(:, j)) - sum(tbud_obc_out(:, j)) + sum(tbud_pe(:, j)) + &
               sum(tbud_vc(:, j))
         write (line, '(2x,a24,6es15.6)') names(j), mass_start(j), m1(j), bnd, tr_change(j) - bnd, sk_change(j), &
            bio_change(j)
      else
         write (line, '(2x,a24,2es15.6,30x,2es15.6)') state_label(j), mass_start(j), m1(j), sk_change(j), bio_change(j)
      end if
      !---> jsasaki 2026-11-22: muse-ersem-box review r4 #6
#ifdef BOX_MUSE
      if (benthic_model == 'muse') then
         write (tail, '(es15.6)') muse_mass_bed(j)
         line = line(1:116)//tail
      end if
#endif
      !<--- jsasaki 2026-11-22
      call logmsg(trim(line))
   end do
   ! jsasaki 2026-11-22: muse-ersem-box review r4 #6: the header names the bed_exchange column of the MUSE bed
   if (ncq > 0) then
      call logmsg('conserved quantities (domain, units*m3): start, end, boundary(river+obc_in-obc_out+pe+vcorr), '// &
                  'transport residual, sinking, bio, surface, bottom, repair (MUSE bed: + bed_exchange)')
      call compute_totals(cc, tot1)
      do q = 1, ncq
         bnd = sum(bud(:, q, it_river)) + sum(bud(:, q, it_obc_in)) - sum(bud(:, q, it_obc_out)) + &
               sum(bud(:, q, it_pe)) + sum(bud(:, q, it_vcorr))
         write (line, '(2x,a24,9es13.5)') cq_names(q), bud_total0(q), sum(tot1(:, q)), bnd, &
            sum(bud(:, q, it_transport)) - bnd, sum(bud(:, q, it_sinking)), sum(bud(:, q, it_bio)), &
            sum(bud(:, q, it_surface)), sum(bud(:, q, it_bottom)), sum(bud(:, q, it_repair))
         !---> jsasaki 2026-11-22: muse-ersem-box review r4 #6: + the bed-step change (column bed_exchange)
#ifdef BOX_MUSE
         if (benthic_model == 'muse') then
            write (tail, '(es13.5)') sum(bud(:, q, it_bed))
            line = line(1:143)//tail
         end if
#endif
         !<--- jsasaki 2026-11-22
         call logmsg(trim(line))
      end do
   end if
   !<--- jsasaki 2026-11-22
#ifdef BOX_MUSE
   ! jsasaki 2026-11-22: muse-ersem-box: the domain budget with the bed (the per-variable table above excludes it)
   if (benthic_model == 'muse') then
      call compute_totals(cc, tot1)
      ! jsasaki 2026-11-22: muse-ersem-box review r1 #5: independently booked terms (boundary, air-sea, repair)
      call muse_report(bud_total0, sum(tot1, dim=1), sum(bud(:, :, it_transport), dim=1), &
                       sum(bud(:, :, it_sinking), dim=1), sum(bud(:, :, it_bio), dim=1), &
                       sum(bud(:, :, it_river) + bud(:, :, it_obc_in) - bud(:, :, it_obc_out) + bud(:, :, it_pe) + &
                           bud(:, :, it_vcorr), dim=1), sum(bud(:, :, it_surface), dim=1), &
                       sum(bud(:, :, it_repair), dim=1))
   end if
#endif
   write (line, '(a,f10.3,a,f10.3,a,f10.3,a,f10.3,a)') 'wall clock: total ', wall_tot, ' s (transport ', wall_tr, &
      ' s, sinking ', wall_sk, ' s, FABM ', wall_bio, ' s)'
   call logmsg(trim(line))
   write (line, '(a,i0,a,f12.4,a,f12.4,a)') 'cost per cell-step (', ncell_used, ' cells): FABM ', &
      1.0e6_rk*wall_bio/(real(nsteps, rk)*ncell_used), ' us, total ', 1.0e6_rk*wall_tot/(real(nsteps, rk)*ncell_used), ' us'
   call logmsg(trim(line))
   ! the cost of one FABM evaluation is the benchmark that does not depend on halving or on the ODE scheme
   write (line, '(a,i0,a,f8.3,a,f12.4,a)') 'FABM right-hand sides: ', n_rhs_evals, ' (', &
      real(n_rhs_evals, rk)/nsteps, ' per step); cost per cell and evaluation: ', &
      1.0e6_rk*wall_bio/(real(max(n_rhs_evals, 1_8), rk)*ncell_used), ' us'
   call logmsg(trim(line))
   call close_operator()
#ifdef BOX_MUSE
   ! jsasaki 2026-11-22: muse-ersem-box: the bed ranks save their state (state_out) and stop; MPI ends
   if (benthic_model == 'muse') then
      call muse_finish(.true.)
   else
      call muse_mpi_end()
   end if
#endif
   call logmsg('fabm_box: done')

contains

   subroutine update_geometry()
      integer :: b, k
      real(rk) :: z, p, r
      do b = 1, nbox
         thick(:, b) = vol(:, b)/area(b)
         z = 0.0_rk
         p = 0.0_rk
         do k = nlayer, kb(b), -1
            r = rho(k, b)
            if (r < 500.0_rk) r = 1000.0_rk + r     ! sigma-type density anomaly
            zdepth(k, b) = z + 0.5_rk*thick(k, b)
            pres(k, b) = p + 0.5_rk*r*9.81_rk*thick(k, b)*1.0e-4_rk
            z = z + thick(k, b)
            p = p + r*9.81_rk*thick(k, b)*1.0e-4_rk
         end do
         do k = 1, kb(b) - 1
            thick(k, b) = 1.0_rk
            zdepth(k, b) = z
            pres(k, b) = p
         end do
         hcol(b) = z
      end do
   end subroutine

   character(len=64) function state_label(j)
      integer, intent(in) :: j
      if (j <= n_int + n_bt) then
         state_label = model%bottom_state_variables(j - n_int)%name
      else
         state_label = model%surface_state_variables(j - n_int - n_bt)%name
      end if
   end function

   subroutine read_init_file(path)
      ! initial state by FABM variable name: interior (box, layer) [CDL order, layer 1 = surface], bed/surface (box)
      character(len=*), intent(in) :: path
      integer :: ncid, iv, ios, j, b, l
      real(rk) :: a2(nlayer, nbox), a1(nbox)
      call nccheck(nf90_open(path, nf90_nowrite, ncid), 'open '//trim(path))
      do j = 1, numc
         if (j <= n_int) then
            ios = nf90_inq_varid(ncid, trim(names(j)), iv)
            if (ios /= nf90_noerr) cycle
            call nccheck(nf90_get_var(ncid, iv, a2), 'init '//trim(names(j)))
            do b = 1, nbox
               do l = 1, kbot(b)
                  cc(cell(nlayer + 1 - l, b), j) = a2(l, b)
               end do
            end do
         else
            ios = nf90_inq_varid(ncid, trim(state_label(j)), iv)
            if (ios /= nf90_noerr) cycle
            call nccheck(nf90_get_var(ncid, iv, a1), 'init '//trim(state_label(j)))
            do b = 1, nbox
               if (j <= n_int + n_bt) then
                  cc(cell(kb(b), b), j) = a1(b)
               else
                  cc(cell(nlayer, b), j) = a1(b)
               end if
            end do
         end if
         if (j <= n_int) then
            call logmsg('  initial state from '//trim(path)//': '//trim(names(j)))
         else
            call logmsg('  initial state from '//trim(path)//': '//trim(state_label(j)))
         end if
      end do
      call nccheck(nf90_close(ncid), 'close '//trim(path))
   end subroutine

   subroutine nccheck(status, where)
      integer,          intent(in) :: status
      character(len=*), intent(in) :: where
      if (status /= nf90_noerr) call fatal('fabm_box', trim(where)//': '//trim(nf90_strerror(status)))
   end subroutine

end program fabm_box
