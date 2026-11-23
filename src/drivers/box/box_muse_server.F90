! Box driver for FABM: one MUSE bed column per MPI rank (ranks 1..nbox; rank b = box b). muse-ersem-box,
! TB-FVCOM box-ersem/docs/muse_ersem_box.md section 5.
!
! The MUSE engine (muse/src/muse_engine.F90; here the s51c6 snapshot docs/carb_s10m/rev51/source) keeps ONE column in
! module variables, so each column lives in its own process. The coupling follows MUSE's fabm0d host (engine x,
! host/fabm0d_muse/sed_host_x.F90 x_init/x_step): the mapped bottom water is MUSE's water unknown (layer height = the
! bottom cell's height), the harvested deposition becomes MUSE's deposition flux over the step, MUSE's own water
! processes are off. Shadow water of the species without a host variable: SO4 and Ca reset to seawater, N2 removed and
! counted, escaped Fe2 oxidised by the bottom-water O2 and returned to the bed as Fe(III) (as sed_host_x fe_ox_w).
module box_muse_server

   use mpi
   use box_muse_cfg, only: mrk, maxm, maxt, tag_init, tag_step, tag_out, tag_fin, tag_reply, read_muse_cfg, &
                           map_species, dep_species, dep_fraction, state_in, state_out, cfg_out_dir => out_dir, &
                           reset_so4, remove_n2, fe_ox, nmap, ndep, noi, oi_name, len_init, len_step, len_reply, &
                           res_species, er_max_rel, nres, &
                           book_so4, off_blk, nblk   ! jsasaki 2026-11-23: sulfur_unification.md 4.3
   use muse_engine

   implicit none

   private
   public muse_server_run

   integer :: ksp(maxm) = 0, kdep(maxt, maxm) = 0, kres(maxm) = 0
   real(rk) :: ores(maxm) = 0._rk, res_tot(maxm) = 0._rk
   integer :: ucpl_g = -1   ! jsasaki 2026-11-22: review r1 #9: the coupling ledger unit
   real(rk) :: rec_d = 0._rk   ! jsasaki 2026-11-22: review r2 #7: start of the forcing record of the last bed step (d)
   real(rk) :: dep_base0(64) = 0._rk, inv0x(7) = 0._rk
   real(rk) :: n2_out = 0._rk, so4_in = 0._rk, ca_in = 0._rk, fe_back = 0._rk, feox_o2 = 0._rk, feox_ta = 0._rk
   real(rk) :: so4_acc_prev = 0._rk   ! jsasaki 2026-11-23: acc(iSO4) at the end of the previous bed step (book_so4)

contains

   subroutine muse_server_run(comm, rank, cfg_path)
      integer,          intent(in) :: comm, rank
      character(len=*), intent(in) :: cfg_path
      integer :: ierr, st(MPI_STATUS_SIZE), u, ios, m, k, ibox, hdr(2)
      logical :: ok
      character(len=512) :: msg
      character(len=1024) :: bdir
      character(len=1024) :: sfile   ! jsasaki 2026-11-22: review r1 #4 #8: state and shadow files
      logical :: ex                  ! jsasaki 2026-11-22: review r1 #4
      integer :: ucpl                ! jsasaki 2026-11-22: review r1 #9: coupling ledger file
      real(rk) :: hw_old             ! jsasaki 2026-11-22: review r1 #8
      real(rk) :: tr4(4)             ! jsasaki 2026-11-22: review r2 #3: C N P Si transferred from ERSEM
      real(rk), allocatable :: v(:), r(:)
      real(rk) :: dt_bed, so4sw, tsec, dtd, t0d, amt, fe, fox, o2a, inv(7)
      logical :: have_state, done

      call read_muse_cfg(cfg_path, ok, msg)
      if (.not. ok) call die('box_muse server: '//trim(msg))
      ! MUSE's own groups (as sed_host_x x_init)
      open(newunit=u, file=trim(cfg_path), status='old', action='read', iostat=ios)
      if (ios /= 0) call die('box_muse server: cannot open '//trim(cfg_path))
      read(u, nml=column, iostat=ios); if (ios /= 0) call die('box_muse server: namelist &column')
      rewind(u); read(u, nml=params, iostat=ios); if (ios /= 0) call die('box_muse server: namelist &params')
      if (has_group(u, 'carbonate')) then
         rewind(u); read(u, nml=carbonate, iostat=ios); if (ios /= 0) call die('box_muse server: &carbonate')
      end if
      if (has_group(u, 'burial_porosity')) then
         rewind(u); read(u, nml=burial_porosity, iostat=ios); if (ios /= 0) call die('box_muse server: &burial_porosity')
      end if
      if (has_group(u, 'om_init_ersem')) then
         rewind(u); read(u, nml=om_init_ersem, iostat=ios); if (ios /= 0) call die('box_muse server: &om_init_ersem')
      end if
      if (has_group(u, 'mpb')) then
         rewind(u); read(u, nml=mpb, iostat=ios); if (ios /= 0) call die('box_muse server: &mpb')
      end if
      if (has_group(u, 'benthos')) then
         rewind(u); read(u, nml=benthos, iostat=ios); if (ios /= 0) call die('box_muse server: &benthos')
      end if
      if (has_group(u, 'seagrass')) then
         rewind(u); read(u, nml=seagrass, iostat=ios); if (ios /= 0) call die('box_muse server: &seagrass')
      end if
      if (has_group(u, 'process47')) then
         rewind(u); read(u, nml=process47, iostat=ios); if (ios /= 0) call die('box_muse server: &process47')
      end if
      close(u)

      ! initial message from rank 0: box index, state flag; hw, T, S, PAR, dt_bed, mapped water, initial values
      allocate(v(len_init()))
      call MPI_Recv(hdr, 2, MPI_INTEGER, 0, tag_init, comm, st, ierr)
      call MPI_Recv(v, len_init(), MPI_DOUBLE_PRECISION, 0, tag_init, comm, st, ierr)
      ibox = hdr(1); have_state = hdr(2) == 1
      if (ibox /= rank) call die('box_muse server: box index differs from the rank')
      dt_bed = v(5)

      ! the host provides the water (MUSE's water processes off), as sed_host_x
      hw = v(1); water_mode = 'box'; tau_d = 0._rk; k_o2 = 0._rk; k_co2 = 0._rk; water_o2_k = 0._rk
      salinity = v(3); cpar%salinity = salinity
      external_forcing = .true.; ext_temp = v(2); ext_par = v(4)
      dt_s = dt_bed; t_end_d = dt_bed / 86400._rk; out_dt_h = dt_bed / 3600._rk; spinup_d = 0._rk
      profile_days = -1._rk
      !---> jsasaki 2026-11-22: review r1 #4: a run never replaces an earlier one; the files to be saved at the end
      ! must not exist yet (checked before the run, not at its end)
      if (len_trim(state_out) > 0) then
         write(sfile, '(a,"/box_",i3.3,".state")') trim(state_out), ibox
         inquire(file=trim(sfile), exist=ex)
         if (ex) call die('box_muse server: '//trim(sfile)//' exists: use a new run directory')
      end if
      write(bdir, '(a,"/box_",i3.3)') trim(cfg_out_dir), ibox
      inquire(file=trim(bdir)//'/flux.csv', exist=ex)
      if (ex) call die('box_muse server: '//trim(bdir)//' holds an earlier run: use a new run directory')
      !<--- jsasaki 2026-11-22
      out_dir = bdir
      call execute_command_line('mkdir -p "'//trim(bdir)//'"', exitstat=ios)
      if (ios /= 0) call die('box_muse server: cannot create '//trim(bdir))
      open(newunit=ulog, file=trim(bdir)//'/run.log', status='new', iostat=ios)   ! jsasaki 2026-11-22: r3 #1
      if (ios /= 0) call die('box_muse server: cannot open '//trim(bdir)//'/run.log')

      ! the initial bed: a state of an earlier run, or ERSEM's benthic state of this box (values < 0: keep the namelist)
      if (have_state) then
         write(init_file, '(a,"/box_",i3.3,".state")') trim(state_in), ibox
      else
         init_file = ''
         call set_oi(v(5 + nmap + 1:5 + nmap + noi))
      end if
      write(ulog, nml=column); write(ulog, nml=params); write(ulog, nml=carbonate); write(ulog, nml=burial_porosity)
      write(ulog, nml=om_init_ersem); write(ulog, nml=mpb); write(ulog, nml=benthos); write(ulog, nml=seagrass)
      write(ulog, nml=process47)
      write(ulog, '(a,i0,a,f8.4,a,f8.3,a,f8.3,a,f8.1,a)') 'box driver bed column ', ibox, ': hw ', hw, ' m, T ', &
         ext_temp, ' C, S ', salinity, ', bed step ', dt_bed, ' s'
      if (have_state) write(ulog, '(a)') 'initial bed: '//trim(init_file)
      call validate()
      call validate44()

      do m = 1, nmap
         ksp(m) = species_index(map_species(m))
         if (is_solid(ksp(m))) call die('box_muse server: solid '//trim(map_species(m))//' cannot be mapped')
      end do
      if (any([iSO4, iCa, iN2, iFe2] == 0)) call die('box_muse server: species indices')
      do m = 1, nres
         kres(m) = species_index(res_species(m))
         if (.not. is_solid(kres(m))) call die('box_muse server: resuspension of a solute '//trim(res_species(m)))
      end do
      do m = 1, ndep
         do k = 1, maxt
            kdep(k, m) = 0
            if (dep_species(k, m) /= '') kdep(k, m) = species_index(dep_species(k, m))
         end do
      end do

      call setup()
      dep_base0(1:nspec) = dep
      call initial_state()
      !---> jsasaki 2026-11-22: review r1 #2: ERSEM's Q7 starts in MUSE's slow class (OMs/ONs/OPs), the class its
      ! deposition goes to; the engine's om_init route puts it into OMr (with q6_split(3) = 0 OMr holds only Q7)
      if (.not. have_state) then
         if (trim(om_init) /= 'ersem' .or. q6_split(3) /= 0._rk) &
            call die('box_muse server: the Q7 -> OMs start needs om_init = ersem and q6_split(3) = 0')
         c(:, iOMs) = c(:, iOMs) + c(:, iOMr); c(:, iOMr) = 0._rk
         c(:, iONs) = c(:, iONs) + c(:, iONr); c(:, iONr) = 0._rk
         c(:, iOPs) = c(:, iOPs) + c(:, iOPr); c(:, iOPr) = 0._rk
         write(ulog, '(a)') 'initial ERSEM Q7 moved from OMr/ONr/OPr to OMs/ONs/OPs (the class of its deposition)'
      end if
      !<--- jsasaki 2026-11-22
      so4sw = 28240._rk * salinity / 35._rk * 1.025_rk
      w(iSO4) = so4sw; w(iCa) = calcium_seawater(salinity); w(iN2) = 0._rk; w(iFe2) = 0._rk
      !---> jsasaki 2026-11-22: review r1 #8: the shadow Fe2 of a saved run is carried across the restart (mmol m-2)
      if (have_state) then
         write(sfile, '(a,"/box_",i3.3,".shadow")') trim(state_in), ibox
         open(newunit=u, file=trim(sfile), status='old', action='read', iostat=ios)
         if (ios /= 0) call die('box_muse server: cannot open '//trim(sfile))
         read(u, *) fe
         close(u)
         w(iFe2) = fe / hw
         write(ulog, '(a,es14.6,a)') 'shadow Fe2 from the saved run: ', fe, ' mmol m-2'
      end if
      !<--- jsasaki 2026-11-22
      do m = 1, nmap
         w(ksp(m)) = v(5 + m)
      end do
      call reset_budgets(inv0x)
      open(newunit=uflux, file=trim(bdir)//'/flux.csv', status='new', iostat=ios)   ! jsasaki 2026-11-22: r3 #1
      if (ios /= 0) call die('box_muse server: cannot create '//trim(bdir)//'/flux.csv')
      call write_flux_header()
      acc = 0._rk; acc_last = 0._rk; t_d = 0._rk; t_out_last = 0._rk
      so4_acc_prev = 0._rk   ! jsasaki 2026-11-23
      call write_flux(0._rk, .true.)
      !---> jsasaki 2026-11-22: review r1 #9: flux.csv holds MUSE's sediment-interface fluxes and the end-of-bed-step
      ! state; the coupling's own transfers (shadow water, Fe2 oxidation in the water, resuspension) are in coupling.csv
      open(newunit=ucpl, file=trim(bdir)//'/coupling.csv', status='new', iostat=ios)   ! jsasaki 2026-11-22: r3 #1
      if (ios /= 0) call die('box_muse server: cannot create '//trim(bdir)//'/coupling.csv')
      ucpl_g = ucpl
      write(ucpl, '(a)', advance='no') 'time_d,hw_m,N2_removed_N,SO4_supplied_S,Ca_supplied,Fe2_to_Fe3,Fe2ox_O2_debit,'// &
         'Fe2ox_TA_debit,shadow_Fe2'
      do m = 1, nres
         write(ucpl, '(a)', advance='no') ',resusp_'//trim(res_species(m))
      end do
      ! jsasaki 2026-11-22: review r2 #7 #8: the forcing record and the exchange of every mapped species; no comment in
      ! the header (units and conventions: box-ersem/docs/muse_ersem_box.md section 3)
      write(ucpl, '(a)', advance='no') ',forcing_record_d'
      do m = 1, nmap
         write(ucpl, '(a)', advance='no') ',exch_'//trim(map_species(m))
      end do
      write(ucpl, '(a)') ''
      call write_coupling(0._rk)
      !<--- jsasaki 2026-11-22
      inv = inventories()
      !---> jsasaki 2026-11-22: review r2 #3: the initialisation ledger: C, N, P, Si transferred from ERSEM's bed state
      ! (organic matter, calcite, pore-water Si, fauna) against MUSE's initial inventory; the difference is MUSE's analytic
      ! start (pore water DIC, NO3, NH4, PO4, Fe-bound P, diagnostic bacteria), recorded before the budget baseline
      tr4 = -1._rk
      if (.not. have_state) then
         tr4(1) = q6_c + q7_c + q1_c + max(bl2_c, 0._rk) + y2_c + y4_c
         tr4(2) = q6_n + q7_n + q1_n + y2_c * bp%f_qn(1) + y4_c * bp%f_qn(2)
         tr4(3) = q6_p + q7_p + q1_p + y2_c * bp%f_qp(1) + y4_c * bp%f_qp(2)
         tr4(4) = q6_s + max(si_inv, 0._rk)
         write(ulog, '(a,4es14.6)') 'initialisation ledger (mmol m-2): C N P Si transferred from ERSEM:', tr4
         write(ulog, '(a,4es14.6)') 'initialisation ledger (mmol m-2): C N P Si of the MUSE start:       ', inv(1:4)
         write(ulog, '(a,4es14.6)') 'initialisation ledger (mmol m-2): MUSE analytic start (difference):  ', inv(1:4) - tr4
      end if
      call MPI_Send([inv, tr4], 11, MPI_DOUBLE_PRECISION, 0, tag_reply, comm, ierr)
      !<--- jsasaki 2026-11-22
      deallocate(v)

      allocate(v(len_step()), r(len_reply()))
      done = .false.
      do while (.not. done)
         call MPI_Probe(0, MPI_ANY_TAG, comm, st, ierr)
         select case (st(MPI_TAG))
         case (tag_step)
            call MPI_Recv(v, len_step(), MPI_DOUBLE_PRECISION, 0, tag_step, comm, st, ierr)
            tsec = v(1); dtd = v(2) / 86400._rk; t0d = tsec / 86400._rk
            rec_d = v(8 + nmap + ndep) / 86400._rk   ! jsasaki 2026-11-22: review r2 #7
            ! jsasaki 2026-11-22: review r1 #8: the shadow Fe2 stock (mmol m-2) is kept when the water height changes
            hw_old = hw
            call set_water_height(v(3))
            w(iFe2) = w(iFe2) * hw_old / hw
            ext_temp = v(4); salinity = v(5); cpar%salinity = salinity; ext_par = v(6)
            do m = 1, nmap
               w(ksp(m)) = v(6 + m)
            end do
            ! the deposition harvested by the host over this step (mmol m-2) as a flux, as sed_host_x x_step
            dep = dep_base0(1:nspec)
            do m = 1, ndep
               amt = v(6 + nmap + m)
               do k = 1, maxt
                  if (kdep(k, m) > 0) dep(kdep(k, m)) = dep(kdep(k, m)) + dep_fraction(k, m) * amt / dtd
               end do
            end do
            ! shadow water: seawater SO4 and Ca (supply counted), escaped Fe2 back to the bed as Fe(III)
            if (reset_so4) then
               so4sw = 28240._rk * salinity / 35._rk * 1.025_rk
               ! jsasaki 2026-11-22: review r2 #5: the supply is the new stock minus the old stock (heights differ)
               so4_in = so4_in + so4sw * hw - w(iSO4) * hw_old; w(iSO4) = so4sw
               ca_in = ca_in + calcium_seawater(salinity) * hw - w(iCa) * hw_old; w(iCa) = calcium_seawater(salinity)
            end if
            if (fe_ox .and. w(iFe2) > 0._rk) then
               fe = w(iFe2) * hw                          ! mmol Fe m-2 in the shadow water
               o2a = max(w(iO2), 0._rk) * hw
               fox = min(fe, 2._rk * o2a)                 ! at most half of the water O2 (0.25 O2 per Fe)
               w(iFe2) = w(iFe2) - fox / hw
               w(iO2) = w(iO2) - 0.25_rk * fox / hw
               w(iTA) = w(iTA) - 2._rk * fox / hw
               dep(iFe3) = dep(iFe3) + fox / dtd
               fe_back = fe_back + fox; feox_o2 = feox_o2 + 0.25_rk * fox; feox_ta = feox_ta + 2._rk * fox
            end if
            call mineral_deposition(dep)
            ! resuspension (ERSEM's law, ported): v_er (m d-1) x the top cell's bulk concentration, from the step's start
            do m = 1, nres
               ores(m) = 0._rk
               if (v(7 + nmap + ndep) <= 0._rk) cycle
               ores(m) = min(v(7 + nmap + ndep) * c(1, kres(m)) * dtd, &
                             er_max_rel * dtd * sum(dz * c(:, kres(m))), c(1, kres(m)) * dz(1))
               ores(m) = max(ores(m), 0._rk)
               c(1, kres(m)) = c(1, kres(m)) - ores(m) / dz(1)
            end do
            call advance(t0d, dtd, .false.)
            if (remove_n2) then
               n2_out = n2_out + w(iN2) * hw; w(iN2) = 0._rk
            end if
            istep_now = istep_now + 1
            t_d = t0d + dtd
            inv = inventories()
            r(1:nmap) = w(ksp(1:nmap))
            r(nmap + 1:2*nmap) = acc(ksp(1:nmap)) + acc_plant(ksp(1:nmap))
            r(2*nmap + 1:2*nmap + 7) = inv
            r(2*nmap + 8:2*nmap + 11) = [n2_out, so4_in, ca_in, fe_back]
            r(2*nmap + 12:2*nmap + 13) = [feox_o2, feox_ta]
            r(2*nmap + 14) = real(nsplit_used, rk)
            r(2*nmap + 15) = merge(1._rk, 0._rk, all(abs(c) <= huge(1._rk)) .and. all(abs(w) <= huge(1._rk)))
            r(2*nmap + 16:2*nmap + 15 + nres) = ores(1:nres)
            !---> jsasaki 2026-11-23: the boundary block (sulfur_unification.md 4.3; bed_spinup.md 5.7): so4_book = this
            ! step's increment of the engine's sulfate interface export (positive bed -> water, mmol S m-2) when book_so4
            ! is set; ext_in and bur reserved for the bed spin-up design (zero here)
            r(off_blk() + 1:off_blk() + nblk) = 0._rk
            if (len_trim(book_so4) > 0) then
               r(off_blk() + 1) = (acc(iSO4) + acc_plant(iSO4)) - so4_acc_prev
               so4_acc_prev = acc(iSO4) + acc_plant(iSO4)
            end if
            !<--- jsasaki 2026-11-23
            res_tot(1:nres) = res_tot(1:nres) + ores(1:nres)
            call MPI_Send(r, len_reply(), MPI_DOUBLE_PRECISION, 0, tag_reply, comm, ierr)
         case (tag_out)
            call MPI_Recv(v, len_step(), MPI_DOUBLE_PRECISION, 0, tag_out, comm, st, ierr)
            if (t_d > t_out_last) then
               call write_flux(t_d, .false.)
               call write_coupling(t_d)   ! jsasaki 2026-11-22: review r1 #9
            end if
         case (tag_fin)
            call MPI_Recv(v, len_step(), MPI_DOUBLE_PRECISION, 0, tag_fin, comm, st, ierr)
            if (v(1) > 0.5_rk .and. len_trim(state_out) > 0) then
               write(sfile, '(a,"/box_",i3.3,".state")') trim(state_out), ibox
               call execute_command_line('mkdir -p "'//trim(state_out)//'"', exitstat=ios)
               call save_state(trim(sfile))
               write(ulog, '(a)') 'state saved: '//trim(sfile)
               !---> jsasaki 2026-11-22: review r1 #8: the shadow Fe2 stock is saved with the bed (mmol m-2)
               write(sfile, '(a,"/box_",i3.3,".shadow")') trim(state_out), ibox
               open(newunit=u, file=trim(sfile), status='new', action='write', iostat=ios)
               if (ios /= 0) call die('box_muse server: cannot create '//trim(sfile))
               write(u, '(es25.17)') w(iFe2) * hw
               close(u)
               !<--- jsasaki 2026-11-22
            end if
            write(ulog, '(a,4es14.6)') 'shadow water totals (mmol m-2): N2 removed (N), SO4 supplied (S), Ca supplied, '// &
               'Fe2 returned as Fe(III):', n2_out, so4_in, ca_in, fe_back
            write(ulog, '(a,i0)') 'MUSE split steps: ', nsplit_used
            if (nres > 0) write(ulog, '(a,*(1x,a,es14.6))') 'resuspended to the water (mmol m-2; removed from the top '// &
               'cell, so the column budget below shows them as its residual):', &
               (trim(res_species(m)), res_tot(m), m = 1, nres)
            call budget_report(inv0x, .true.)
            close(uflux); close(ulog)
            close(ucpl)   ! jsasaki 2026-11-22: review r1 #9
            call MPI_Send([1._rk], 1, MPI_DOUBLE_PRECISION, 0, tag_reply, comm, ierr)
            done = .true.
         case default
            call die('box_muse server: unknown message tag')
         end select
      end do
   end subroutine

   ! jsasaki 2026-11-22: review r1 #9: new routine, the coupling ledger record
   subroutine write_coupling(td)
      real(rk), intent(in) :: td
      integer :: m
      write(ucpl_g, '(f12.6,8(",",es16.8e3))', advance='no') td, hw, n2_out, so4_in, ca_in, fe_back, feox_o2, feox_ta, &
         w(iFe2) * hw
      do m = 1, nres
         write(ucpl_g, '(",",es16.8e3)', advance='no') res_tot(m)
      end do
      ! jsasaki 2026-11-22: review r2 #7: forcing record start (d since the run start) and the cumulative exchange of
      ! every mapped species into the water (mmol m-2; O2 and TA without the Fe2-oxidation debits above)
      write(ucpl_g, '(",",f12.6)', advance='no') rec_d
      do m = 1, nmap
         write(ucpl_g, '(",",es16.8e3)', advance='no') acc(ksp(m)) + acc_plant(ksp(m))
      end do
      write(ucpl_g, '(a)') ''
   end subroutine

   subroutine set_oi(x)
      ! ERSEM's benthic state of this box -> MUSE's &om_init_ersem and &benthos values (mmol m-2, m); < 0 = keep
      real(rk), intent(in) :: x(noi)
      integer :: i
      do i = 1, noi
         if (x(i) < 0._rk) cycle
         select case (trim(oi_name(i)))
         case ('q6_c'); q6_c = x(i)
         case ('q6_n'); q6_n = x(i)
         case ('q6_p'); q6_p = x(i)
         case ('q6_s'); q6_s = x(i)
         case ('q6_pen'); q6_pen = x(i)
         case ('q6_n_pen'); q6_n_pen = x(i)
         case ('q6_p_pen'); q6_p_pen = x(i)
         case ('q6_s_pen'); q6_s_pen = x(i)
         case ('q7_c'); q7_c = x(i)
         case ('q7_n'); q7_n = x(i)
         case ('q7_p'); q7_p = x(i)
         case ('q7_pen'); q7_pen = x(i)
         case ('q7_n_pen'); q7_n_pen = x(i)
         case ('q7_p_pen'); q7_p_pen = x(i)
         case ('q1_c'); q1_c = x(i)
         case ('q1_n'); q1_n = x(i)
         case ('q1_p'); q1_p = x(i)
         case ('bl2_c'); bl2_c = x(i)
         case ('si_inv'); si_inv = x(i)
         case ('y2_c'); y2_c = x(i)
         case ('y4_c'); y4_c = x(i)
         end select
      end do
   end subroutine

   integer function species_index(name) result(kk)
      character(len=*), intent(in) :: name
      integer :: i
      kk = 0
      do i = 1, nspec
         if (trim(spec_name(i)) == trim(name)) kk = i
      end do
      if (kk == 0) call die('box_muse server: unknown MUSE species '//trim(name))
   end function

end module box_muse_server
