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
                           book_so4, off_blk, nblk, &   ! jsasaki 2026-11-23: sulfur_unification.md 4.3
                           rec_forcing, bed_box_dir, tag_save, &   ! jsasaki 2026-11-23: bed_spinup.md 4.2-5.3
                           bed_snap_days, &   ! jsasaki 2026-11-23: bed_spinup.md 5.3
                           bed_hold_dir   ! jsasaki 2026-11-24: bed_spinup.md 5.3 option (b)
#ifdef FABM_BOX_MUSE_FLUFF
   use box_muse_cfg, only: fluff_on, continuing, pairs, npair, particle_cfg, nroutes, route_target
   use box_fluff_protocol
#endif
   use muse_engine, engine_hold_acc => hold_acc

   implicit none

   private
   public muse_server_run

   integer :: ksp(maxm) = 0, kdep(maxt, maxm) = 0, kres(maxm) = 0
#ifdef MUSE_DOM_CNP
   logical :: carbon_only
   integer, parameter :: slr_np(4) = [iDONSL, iDOPSL, iDONR, iDOPR]
#endif
   real(rk) :: ores(maxm) = 0._rk, res_tot(maxm) = 0._rk
   integer :: ucpl_g = -1   ! jsasaki 2026-11-22: review r1 #9: the coupling ledger unit
   real(rk) :: rec_d = 0._rk   ! jsasaki 2026-11-22: review r2 #7: start of the forcing record of the last bed step (d)
#ifdef MUSE_GCLASS
   ! jsasaki 2026-12-14: deposition uses engine state positions, independent of accepted47 diagnostic IDs.
   real(rk) :: dep_base0(nspec) = 0._rk, inv0x(7) = 0._rk
#else
   real(rk) :: dep_base0(64) = 0._rk, inv0x(7) = 0._rk
#endif
   real(rk) :: n2_out = 0._rk, so4_in = 0._rk, ca_in = 0._rk, fe_back = 0._rk, feox_o2 = 0._rk, feox_ta = 0._rk
   real(rk) :: so4_acc_prev = 0._rk   ! jsasaki 2026-11-23: acc(iSO4) at the end of the previous bed step (book_so4)
   ! jsasaki 2026-11-24: bed_spinup.md 5.3 option (b): the held POC classes and their given profiles
   real(rk), allocatable :: hold_c(:, :)
   integer :: hold_id(6) = 0
   real(rk) :: hold_acc(6) = 0._rk   ! jsasaki 2026-11-24: held change since the last record (mmol m-2)

#ifdef FABM_BOX_MUSE_FLUFF
   character(8), parameter :: shadow_id='SHADOW03'
   character(1024) :: diagnostic_headers(6)=''
#endif
contains

#ifdef FABM_BOX_MUSE_FLUFF
#include "box_fluff_column.inc"
#endif
   subroutine muse_server_run(comm, rank, cfg_path)
      integer,          intent(in) :: comm, rank
      character(len=*), intent(in) :: cfg_path
      integer :: ierr, st(MPI_STATUS_SIZE), u, ios, m, k, ibox, hdr(3)   ! jsasaki 2026-11-23: bed_spinup.md 5.2: hdr(3) replay flag
      !---> jsasaki 2026-11-23: TB-FVCOM box-ersem bed_spinup.md 4.2-5.2: per-box bed configuration, recording, saves
      real(rk) :: f_fe_in = 0._rk, er_fac = 1._rk, bur_prev(7) = 0._rk, bur_now(7)
      real(rk) :: next_snap = -1._rk   ! jsasaki 2026-11-23: bed_spinup.md 5.3: time of the next bed snapshot (d)
      character(len=1024) :: snapdir   ! jsasaki 2026-11-23: bed_spinup.md 5.3
      integer :: urec = -1
      logical :: replay
      !<--- jsasaki 2026-11-23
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

#ifdef FABM_BOX_MUSE_FLUFF
      character(layout_size) :: layout
      integer :: negotiated,seq
      real(rk), allocatable :: credits(:)
      real(rk) :: stock0(5,nfl),wet0
      type(fluff_flux) :: before
      logical :: hold_segment
#endif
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
#ifdef FABM_BOX_MUSE_FLUFF
      call read_fluff(u,cfg_path(:index(cfg_path,'/',back=.true.)))
      call require_fl(allocated(layer).eqv.fluff_on,'activation changed')
      if (fluff_on) then
         layer%cfg%fast=particle_cfg%fast
         call fluff_check(layer%cfg)
         do m=1,nroutes
            do k=1,maxt
               if (route_target(k,m)/='') seq=species_index(route_target(k,m))
            end do
         end do
      end if
#endif
      close(u)

      ! initial message from rank 0: box index, state flag; hw, T, S, PAR, dt_bed, mapped water, initial values
#ifdef FABM_BOX_MUSE_FLUFF
      ! Probe preserves the disabled wire. A peer cannot silently select the other protocol.
      call MPI_Probe(0,MPI_ANY_TAG,comm,st,ierr)
      call require_fl((st(MPI_TAG)==tag_layout).eqv.fluff_on,'protocol mismatch')
      if (fluff_on) call server_hello(layer%cfg,negotiated,layout)
#endif
      allocate(v(len_init()))
      call MPI_Recv(hdr, 3, MPI_INTEGER, 0, tag_init, comm, st, ierr)   ! jsasaki 2026-11-23: + replay flag
      call MPI_Recv(v, len_init(), MPI_DOUBLE_PRECISION, 0, tag_init, comm, st, ierr)
      ibox = hdr(1); have_state = hdr(2) == 1
      replay = hdr(3) == 1   ! jsasaki 2026-11-23: bed_spinup.md 5.2: the replay driver names the box explicitly
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         call require_fl(negotiated==ibox.and.(have_state.eqv.(state_in/='')),'wrong opening identity')
         call check_init(v)
         if (replay) rec_forcing=.false.
         if (continuing) call require_fl(spinup_d==0,'continuation excludes spin-up')
      end if
#endif
      if (ibox /= rank .and. .not. replay) call die('box_muse server: box index differs from the rank')
      !---> jsasaki 2026-11-23: bed_spinup.md 4.2-4.3: the per-box bed configuration, read on every launch before setup
      if (len_trim(bed_box_dir) > 0) call read_bed_box(ibox, f_fe_in)
      !<--- jsasaki 2026-11-23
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
      !---> jsasaki 2026-11-23: bed_spinup.md 4.2: the constant reactive Fe(III) input (mmol Fe m-2 d-1) with the base
      ! deposition, and the erosion velocity rescaled from the legacy encoding density (1 - 0.75) 2650 kg m-3 to this
      ! column's top-cell dry bulk density (both only with bed_box_dir)
      if (len_trim(bed_box_dir) > 0) then
         dep_base0(iFe3) = dep_base0(iFe3) + f_fe_in
         er_fac = (1._rk - 0.75_rk) * 2650._rk / ((1._rk - phiz(1)) * rho_s * 1000._rk)
         write(ulog, '(a,es14.6,a,f10.6)') 'bed_box: reactive Fe(III) input ', f_fe_in, ' mmol m-2 d-1; erosion factor ', er_fac
      end if
      !<--- jsasaki 2026-11-23
#ifdef FABM_BOX_MUSE_FLUFF
      ! initial_state adds lab_c *after* loading sediment. The verified bed
      ! already owns its pore DOM, both for a seed and for a continuation.
      if (fluff_on.and.have_state) then
         write(ulog, '(a,es14.6)') 'Loaded bed, suppressing configured lab_c (mmol C m-2): ',lab_c
         lab_c=0._rk
      end if
#endif
      call initial_state()
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on.and..not.have_state) call verify_constructor(v(6+nmap:5+nmap+noi))
#endif
      !---> jsasaki 2026-11-22: review r1 #2: ERSEM's Q7 starts in MUSE's slow class (OMs/ONs/OPs), the class its
      ! deposition goes to; the engine's om_init route puts it into OMr (with q6_split(3) = 0 OMr holds only Q7)
      ! jsasaki 2026-11-23: bed_spinup.md 4.3: with om_init = toc (the given POC profile of the per-box configuration)
      ! there is no ERSEM Q7 to move
      if (.not. have_state .and. trim(om_init) /= 'toc') then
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
#ifdef FABM_BOX_MUSE_FLUFF
         ! The paired shadow is read after the native budget reset below.
         if (.not.continuing) then
#endif
            open(newunit=u, file=trim(sfile), status='old', action='read', iostat=ios)
            if (ios /= 0) call die('box_muse server: cannot open '//trim(sfile))
            read(u, *) fe
            close(u)
            w(iFe2) = fe / hw
            write(ulog, '(a,es14.6,a)') 'shadow Fe2 from the saved run: ', fe, ' mmol m-2'
#ifdef FABM_BOX_MUSE_FLUFF
         end if
#endif
      end if
      !<--- jsasaki 2026-11-22
      do m = 1, nmap
         w(ksp(m)) = v(5 + m)
      end do
#ifdef MUSE_DOM_CNP
      ! valid_dom_maps guarantees either all four nutrient maps or none.
      ! Host water supersedes the checkpoint water, including these temporary slots.
      carbon_only = .not. any(ksp(:nmap) == iDONSL)
      if (carbon_only) w(slr_np) = 0._rk
#endif
      ! jsasaki 2026-11-24: bed_spinup.md 5.3 option (b): the given POC profiles, applied before the budget baseline
      if (len_trim(bed_hold_dir) > 0) then
         call hold_load(ibox)
         call hold_apply('load')
      end if
      call reset_budgets(inv0x)
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         if (continuing) then
            call shadow_file(sfile,ibox,.false.,next_snap)
         else if (bed_snap_days>0) then
            next_snap=bed_snap_days
         end if
         allocate(credits(npair+credit_extra))
         call migrate(v,credits)
      end if
      if (.not.fluff_on) call open_outputs()
#else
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
#endif
      inv = inventories()
#ifdef FABM_BOX_MUSE_FLUFF
      ! tr4 describes construction only. Live transfers have separate credits.
      if (fluff_on) inv=credits(npair+5:)
#endif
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
#ifdef FABM_BOX_MUSE_FLUFF
      ! The reply, recording and coupled baseline include migrated live stock.
      if (fluff_on) inv=inventory_with_fluff()
#endif
      call MPI_Send([inv, tr4], 11, MPI_DOUBLE_PRECISION, 0, tag_reply, comm, ierr)
      !<--- jsasaki 2026-11-22
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         call MPI_Send(credits,size(credits),MPI_DOUBLE_PRECISION,0,tag_credit,comm,ierr)
         call await_commit()
         call open_outputs()
         if (.not.have_state) then
            call save_state(trim(bdir)//'/opening.state')
            call shadow_file(trim(bdir)//'/opening.shadow',ibox,.true.,next_snap)
         end if
      end if
#endif
      !---> jsasaki 2026-11-23: bed_spinup.md 5.1: recording of every message the bed receives (stream, float64): a
      ! header [len_init, len_step, nmap, ndep, hdr(1:3)], the init message, then per event [tag, v(1:len_step)]
      if (rec_forcing) then
         open(newunit=urec, file=trim(bdir)//'/forcing.bin', access='stream', form='unformatted', status='new', iostat=ios)
         if (ios /= 0) call die('box_muse server: cannot create '//trim(bdir)//'/forcing.bin')
#ifdef FABM_BOX_MUSE_FLUFF
         if (fluff_on) then
            call init_header(urec,layout,hdr,v,[inv,tr4],credits)
         else
#endif
            write(urec) real([len_init(), len_step(), nmap, ndep, hdr(1), hdr(2), hdr(3)], rk), v
#ifdef FABM_BOX_MUSE_FLUFF
         end if
#endif
      end if
      bur_prev = species_elements(bur_acc)
      !<--- jsasaki 2026-11-23
      deallocate(v)

      allocate(v(len_step()), r(len_reply()))
      done = .false.
      do while (.not. done)
         call MPI_Probe(0, MPI_ANY_TAG, comm, st, ierr)
#ifdef FABM_BOX_MUSE_FLUFF
         if (fluff_on.and.st(MPI_TAG)==tag_sequence) then
            call MPI_Recv(seq,1,MPI_INTEGER,0,tag_sequence,comm,st,ierr)
            call require_fl(seq==sequence+1,'sequence gap')
            sequence=seq
            call MPI_Probe(0,tag_step,comm,st,ierr)
         else if (fluff_on.and.st(MPI_TAG)==tag_step) then
            call require_fl(.false.,'missing sequence')
         end if
#endif
         select case (st(MPI_TAG))
         case (tag_step)
            call MPI_Recv(v, len_step(), MPI_DOUBLE_PRECISION, 0, tag_step, comm, st, ierr)
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) then
               call check_request(v,dt_bed)
               layer%accepted=fluff_flux()
               before=layer%total
               stock0=layer%stock
               wet0=layer%wet
               hold_segment=v(3)==0
            else
#endif
               if (rec_forcing) write(urec) real(tag_step, rk), v   ! jsasaki 2026-11-23: bed_spinup.md 5.1
#ifdef FABM_BOX_MUSE_FLUFF
            end if
#endif
            tsec = v(1); dtd = v(2) / 86400._rk; t0d = tsec / 86400._rk
            rec_d = v(8 + nmap + ndep) / 86400._rk   ! jsasaki 2026-11-22: review r2 #7
            ! jsasaki 2026-11-22: review r1 #8: the shadow Fe2 stock (mmol m-2) is kept when the water height changes
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) then
               if (hold_segment) goto 210
            end if
#endif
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
               ! jsasaki 2026-11-23: bed_spinup.md 4.3: er_fac rescales the velocity to this column's density (1 by default)
               ores(m) = min(er_fac * v(7 + nmap + ndep) * c(1, kres(m)) * dtd, &
                             er_max_rel * dtd * sum(dz * c(:, kres(m))), c(1, kres(m)) * dz(1))
               ores(m) = max(ores(m), 0._rk)
               c(1, kres(m)) = c(1, kres(m)) - ores(m) / dz(1)
            end do
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) call stage_offers(v)
#endif
            call advance(t0d, dtd, .false.)
#ifdef MUSE_DOM_CNP
            ! In carbon-only mode each temporary slot started empty. Transfer its
            ! entire net export to R1 at the same height, before snapshots or replies.
            if (carbon_only) then
               w(iDON) = w(iDON) + w(iDONSL) + w(iDONR)
               w(iDOP) = w(iDOP) + w(iDOPSL) + w(iDOPR)
               w(slr_np) = 0._rk
            end if
#endif
            if (remove_n2) then
               n2_out = n2_out + w(iN2) * hw; w(iN2) = 0._rk
            end if
#ifdef FABM_BOX_MUSE_FLUFF
210         continue
#endif
            istep_now = istep_now + 1
            t_d = t0d + dtd
            ! jsasaki 2026-11-24: bed_spinup.md 5.3 option (b): the given POC is held after every bed step
            if (len_trim(bed_hold_dir) > 0) call hold_apply('step')
            !---> jsasaki 2026-11-23: bed_spinup.md 5.3: a bed state snapshot every bed_snap_days days (save_state only:
            ! output, the state is not changed); the first at bed_snap_days after the first step's start
#ifdef FABM_BOX_MUSE_FLUFF
            if (.not.fluff_on) call snapshot()
#else
            if (bed_snap_days > 0._rk) then
               if (next_snap < 0._rk) next_snap = t0d + bed_snap_days
               if (t_d >= next_snap - 1e-6_rk * dtd) then
                  write(snapdir, '(a,"/box_",i3.3,"/snap")') trim(cfg_out_dir), ibox
                  call execute_command_line('mkdir -p "'//trim(snapdir)//'"', exitstat=ios)
                  if (ios /= 0) call die('box_muse server: cannot create '//trim(snapdir))
                  write(sfile, '(a,"/snap_",f0.4,".state")') trim(snapdir), t_d
                  call save_state(trim(adjustl(sfile)))
                  do while (next_snap <= t_d + 1e-6_rk * dtd)
                     next_snap = next_snap + bed_snap_days
                  end do
               end if
            end if
#endif
            !<--- jsasaki 2026-11-23
            inv = inventories()
            r(1:nmap) = w(ksp(1:nmap))
#ifdef MUSE_DOM_CNP
            r(nmap + 1:2*nmap) = mapped_exchange(ksp(1:nmap))
#else
            r(nmap + 1:2*nmap) = acc(ksp(1:nmap)) + acc_plant(ksp(1:nmap))
#endif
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
            !---> jsasaki 2026-11-23: bed_spinup.md 5.7: ext_in = this step's external input by element (the reactive
            ! Fe(III) input; the inert mineral carries no element), bur = this step's burial export by element
            ! (accepted-substep transfers of the engine, bur_acc); both zero without bed_box_dir / burial
            r(off_blk() + 7) = f_fe_in * dtd
            bur_now = species_elements(bur_acc)
            r(off_blk() + 9:off_blk() + 15) = bur_now - bur_prev
            bur_prev = bur_now
            !<--- jsasaki 2026-11-23
            res_tot(1:nres) = res_tot(1:nres) + ores(1:nres)
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) call make_receipt(v,r,before,stock0,wet0)
#endif
            call MPI_Send(r, len_reply(), MPI_DOUBLE_PRECISION, 0, tag_reply, comm, ierr)
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) then
               call await_commit()
               accepted_s=v(1)+v(2)
               if (rec_forcing) call event(urec,tag_step,v,r)
               call snapshot()
            end if
#endif
         case (tag_out)
            ! The host also sends tag_out for the last short interval of a
            ! completed window. A checkpoint-only tag_fin leaves it open.
            call MPI_Recv(v, len_step(), MPI_DOUBLE_PRECISION, 0, tag_out, comm, st, ierr)
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) then
               call require_fl(v(1)==accepted_s.and.all(v(2:)==0),'output clock')
               if (rec_forcing) call event(urec,tag_out,v)
            else
#endif
               if (rec_forcing) write(urec) real(tag_out, rk), v   ! jsasaki 2026-11-23: bed_spinup.md 5.1
#ifdef FABM_BOX_MUSE_FLUFF
            end if
#endif
            if (t_d > t_out_last) then
               call write_flux(t_d, .false.)
               call write_coupling(t_d)   ! jsasaki 2026-11-22: review r1 #9
            end if
         case (tag_fin)
            call MPI_Recv(v, len_step(), MPI_DOUBLE_PRECISION, 0, tag_fin, comm, st, ierr)
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) call require_fl(v(1)==1 .and.all(v(2:)==0),'invalid tag_fin')
#endif
            if (rec_forcing) then   ! jsasaki 2026-11-23: bed_spinup.md 5.1 (newunit units are negative)
#ifdef FABM_BOX_MUSE_FLUFF
               if (fluff_on) then
                  call event(urec,tag_fin,v)
               else
#endif
                  write(urec) real(tag_fin, rk), v
#ifdef FABM_BOX_MUSE_FLUFF
               end if
#endif
               close(urec)
            end if
            if (v(1) > 0.5_rk .and. len_trim(state_out) > 0) then
               write(sfile, '(a,"/box_",i3.3,".state")') trim(state_out), ibox
               call execute_command_line('mkdir -p "'//trim(state_out)//'"', exitstat=ios)
               call save_state(trim(sfile))
               write(ulog, '(a)') 'state saved: '//trim(sfile)
               !---> jsasaki 2026-11-22: review r1 #8: the shadow Fe2 stock is saved with the bed (mmol m-2)
               write(sfile, '(a,"/box_",i3.3,".shadow")') trim(state_out), ibox
#ifdef FABM_BOX_MUSE_FLUFF
               if (fluff_on) then
                  call shadow_file(sfile,ibox,.true.,next_snap)
               else
#endif
               open(newunit=u, file=trim(sfile), status='new', action='write', iostat=ios)
               if (ios /= 0) call die('box_muse server: cannot create '//trim(sfile))
               write(u, '(es25.17)') w(iFe2) * hw
               close(u)
#ifdef FABM_BOX_MUSE_FLUFF
               end if
#endif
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
         !---> jsasaki 2026-11-23: bed_spinup.md 5.2-5.3: a non-terminating save of the current bed (state and shadow Fe2)
         ! into <state_out>/save_<label>/ (label = nint(v(1))); the run continues; no reply
         case (tag_save)
            call MPI_Recv(v, len_step(), MPI_DOUBLE_PRECISION, 0, tag_save, comm, st, ierr)
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) call require_fl(v(1)==sequence.and.sequence<=999999 .and.all(v(2:)==0),'invalid tag_save')
#endif
            if (len_trim(state_out) == 0) call die('box_muse server: tag_save needs state_out')
            ! jsasaki 2026-11-24: bed_spinup.md 5.3 option (b): at a cycle end (label < 1000) the POC is reset to the
            ! given profiles before the save, so the next cycle and the save hold the given POC
            if (len_trim(bed_hold_dir) > 0 .and. nint(v(1)) < 1000) call hold_apply('cycle end')
            write(bdir, '(a,"/save_",i6.6)') trim(state_out), nint(v(1))
            call execute_command_line('mkdir -p "'//trim(bdir)//'"', exitstat=ios)
            if (ios /= 0) call die('box_muse server: cannot create '//trim(bdir))
            write(sfile, '(a,"/box_",i3.3,".state")') trim(bdir), ibox
            call save_state(trim(sfile))
            write(sfile, '(a,"/box_",i3.3,".shadow")') trim(bdir), ibox
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) then
               call shadow_file(sfile,ibox,.true.,next_snap)
            else
#endif
            open(newunit=u, file=trim(sfile), status='new', action='write', iostat=ios)
            if (ios /= 0) call die('box_muse server: cannot create '//trim(sfile))
            write(u, '(es25.17)') w(iFe2) * hw
            close(u)
#ifdef FABM_BOX_MUSE_FLUFF
            end if
#endif
#ifdef FABM_BOX_MUSE_FLUFF
            if (fluff_on) then
               if (rec_forcing) call event(urec,tag_save,v)
               call MPI_Send([1._rk],1,MPI_DOUBLE_PRECISION,0,tag_reply,comm,ierr)
            end if
#endif
            write(ulog, '(a,f14.6,a)') 'state saved at t = ', t_d, ' d: '//trim(bdir)
         !<--- jsasaki 2026-11-23
         case default
            call die('box_muse server: unknown message tag')
         end select
      end do
#ifdef FABM_BOX_MUSE_FLUFF
   contains
      subroutine open_outputs()
         open(newunit=uflux, file=trim(bdir)//'/flux.csv', status='new', iostat=ios)   ! jsasaki 2026-11-22: r3 #1
         if (ios /= 0) call die('box_muse server: cannot create '//trim(bdir)//'/flux.csv')
         call write_flux_header()
         ! A first flux row also advances all native interval baselines.
         if (.not.continuing) then
            acc = 0._rk; acc_last = 0._rk; t_d = 0._rk; t_out_last = 0._rk
            so4_acc_prev = 0._rk
            call write_flux(t_d, .true.)
         end if
         if (fluff_on) call native_headers()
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
         if (.not.continuing) call write_coupling(t_d)
         !<--- jsasaki 2026-11-22
      end subroutine
      subroutine snapshot()
         if (bed_snap_days > 0._rk) then
            if (.not.fluff_on.and.next_snap < 0._rk) next_snap = t0d + bed_snap_days
            if (t_d >= next_snap - 1e-6_rk * dtd) then
               write(snapdir, '(a,"/box_",i3.3,"/snap")') trim(cfg_out_dir), ibox
               call execute_command_line('mkdir -p "'//trim(snapdir)//'"', exitstat=ios)
               if (ios /= 0) call die('box_muse server: cannot create '//trim(snapdir))
               write(sfile, '(a,"/snap_",f0.4,".state")') trim(snapdir), t_d
               call save_state(trim(adjustl(sfile)))
               do while (next_snap <= t_d + 1e-6_rk * dtd)
                  next_snap = next_snap + bed_snap_days
               end do
            end if
         end if
      end subroutine
#endif
   end subroutine

   ! jsasaki 2026-11-23: new routine (bed_spinup.md 4.2-4.3): the per-box bed configuration <bed_box_dir>/box_NNN.cfg,
   ! namelist &bed_box: MAR (g cm-2 yr-1), rho_s (g cm-3), the porosity curve (phi_top, phi_deep, phi_scale m), the
   ! constant inert-mineral supply im_flux (g m-2 d-1) and the reactive Fe(III) input f_fe (mmol Fe m-2 d-1); a key left
   ! out keeps the muse namelist value (f_fe: 0). Read on every launch, before validate() and setup().
   !---> jsasaki 2026-11-24: bed_spinup.md 5.3 option (b): hold the given POC (new routines). hold_load reads the
   ! profiles of OMs, OMr, ONs, ONr, OPs, OPr (bulk mmol m-3) from <bed_hold_dir>/box_NNN.state.
   ! jsasaki 2026-12-14: hold_apply sets these common fields and writes the change of each class
   ! (mmol m-2, new - old) to run.log. Only these six species are touched; every rate law is unchanged.
   subroutine hold_load(ibox)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      integer, intent(in) :: ibox
      character(len=1100) :: hf
      character(len=1024) :: hl
      integer :: uh, n1, n2, i, k
      real(rk), allocatable :: dzh(:), row(:)
#ifdef MUSE_GCLASS
      ! jsasaki 2026-12-14: match load_state. The base ends at livSi. G2 stays free during the G3/G4 hold.
      character(len=4096) :: record
#ifdef MUSE_DOM_CNP
      integer, parameter :: widths(*) = [livSi, livSi + (iOPm - iOMm + 1), iDOPR, nspec]
#else
      integer, parameter :: widths(*) = [livSi, nspec]
#endif
#endif
      write(hf, '(a,"/box_",i3.3,".state")') trim(bed_hold_dir), ibox
      open(newunit=uh, file=trim(hf), status='old', action='read', iostat=ios)
      if (ios /= 0) call die('box_muse server: cannot open the hold file '//trim(hf))
      read(uh, '(a)', iostat=ios) hl
      read(uh, *, iostat=ios) n1, n2
#ifdef MUSE_GCLASS
      if (ios /= 0) call die('box_muse server: unreadable hold file counts')
      if (n1 /= nz .or. .not. any(n2 == widths)) call die('box_muse server: incompatible G-class hold file layout')
      allocate(dzh(nz), row(n2))
#elif defined(MUSE_DOM_CNP)
      ! The six held POC indices are common to both layouts. Read exactly the file width.
      if (ios /= 0 .or. n1 /= nz .or. (n2 /= 50 .and. n2 /= nspec)) &
         call die('box_muse server: hold file needs matching grid and 50 or 56 species')
      allocate(dzh(nz), row(n2))
#else
      if (ios /= 0 .or. n1 /= nz .or. n2 /= nspec) call die('box_muse server: hold file grid or species count differs')
      allocate(dzh(nz), row(nspec))
#endif
      read(uh, *, iostat=ios) dzh
      if (ios /= 0) call die('box_muse server: hold file grid unreadable')
      if (maxval(abs(dzh - dz)) > 1e-12_rk * maxval(dz)) call die('box_muse server: hold file grid differs')
      allocate(hold_c(nz, 6))
      hold_id = [iOMs, iOMr, iONs, iONr, iOPs, iOPr]
      do i = 1, nz
#ifdef MUSE_GCLASS
         ! jsasaki 2026-12-14: a short record must never borrow concentrations from the next layer.
         call read_record(uh, record, ios)
         if (ios /= 0 .or. ntokens(record) /= n2) call die('box_muse server: hold row differs from declared nspec')
         read(record, *, iostat=ios) row
#else
         read(uh, *, iostat=ios) row
#endif
         if (ios /= 0) call die('box_muse server: hold file concentrations unreadable')
         do k = 1, 6
            hold_c(i, k) = row(hold_id(k))
         end do
      end do
      close(uh)
      if (.not. all(ieee_is_finite(hold_c))) call die('box_muse server: hold profiles not finite')
      write(ulog, '(a)') 'POC held at the profiles of '//trim(hf)
   end subroutine

   subroutine hold_apply(when)
      ! when = 'step': after every bed step (review hold r1 #1: the stocks are held during the integration, the
      ! reaction and transport terms stay active); the change is accumulated and written at the next cycle end
      character(len=*), intent(in) :: when
      real(rk) :: dd(6)
      integer :: k
      do k = 1, 6
         dd(k) = sum((hold_c(:, k) - c(:, hold_id(k))) * dz)
         c(:, hold_id(k)) = hold_c(:, k)
      end do
      hold_acc = hold_acc + dd
      if (when == 'step') return
      write(ulog, '(a,f14.6,a,6es14.5)') 'POC held ('//when//') at t = ', t_d, &
         ' d, booked change since the last record OMs OMr ONs ONr OPs OPr (mmol m-2): ', hold_acc
      hold_acc = 0._rk
   end subroutine
   !<--- jsasaki 2026-11-24

   subroutine read_bed_box(ibox, f_fe_out)
      integer,  intent(in)  :: ibox
      real(rk), intent(out) :: f_fe_out
      real(rk) :: f_fe
      character(len=1024) :: fn
      integer :: u, ios
      ! jsasaki 2026-11-23: + the given start (om_init 'toc': TOC profile in mg C g-1 and its class split; the Fe/S
      ! solids fes_init, fes2_init, fes2_scale, fe3_scale), used on a fresh launch only
      namelist /bed_box/ mar, rho_s, phi_top, phi_deep, phi_scale, im_flux, f_fe, om_init, toc_top, toc_deep, toc_scale, &
                         toc_ff, toc_fs, fes_init, fes2_init, fes2_scale, fe3_scale
      f_fe = 0._rk
      write(fn, '(a,"/box_",i3.3,".cfg")') trim(bed_box_dir), ibox
      open(newunit=u, file=trim(fn), status='old', action='read', iostat=ios)
      if (ios /= 0) call die('box_muse server: cannot open '//trim(fn))
      read(u, nml=bed_box, iostat=ios)
      close(u)
      if (ios /= 0) call die('box_muse server: namelist &bed_box in '//trim(fn))
      if (.not. (f_fe >= 0._rk .and. f_fe < huge(1._rk))) call die('box_muse server: &bed_box f_fe must be >= 0')
      f_fe_out = f_fe
   end subroutine

#ifdef MUSE_DOM_CNP
   ! Match the concentration credit in both the host reconciliation and coupling.csv.
   ! Keep the engine's own interface fluxes separate by species.
   elemental real(rk) function mapped_exchange(k) result(amount)
      integer, intent(in) :: k
      amount = acc(k) + acc_plant(k)
      if (.not. carbon_only) return
      select case (k)
      case (iDON)
         amount = amount + acc(iDONSL) + acc_plant(iDONSL) + acc(iDONR) + acc_plant(iDONR)
      case (iDOP)
         amount = amount + acc(iDOPSL) + acc_plant(iDOPSL) + acc(iDOPR) + acc_plant(iDOPR)
      end select
   end function

#endif
   ! jsasaki 2026-11-22: review r1 #9: new routine, the coupling ledger record
   subroutine write_coupling(td)
      real(rk), intent(in) :: td
      integer :: m
#ifdef FABM_BOX_MUSE_FLUFF
      real(rk) :: exchange(nspec)
      if (fluff_on) exchange=accepted_exchange()
#endif
      write(ucpl_g, '(f12.6,8(",",es16.8e3))', advance='no') td, hw, n2_out, so4_in, ca_in, fe_back, feox_o2, feox_ta, &
         w(iFe2) * hw
      do m = 1, nres
         write(ucpl_g, '(",",es16.8e3)', advance='no') res_tot(m)
      end do
      ! jsasaki 2026-11-22: review r2 #7: forcing record start (d since the run start) and the cumulative exchange of
      ! every mapped species into the water (mmol m-2; O2 and TA without the Fe2-oxidation debits above)
      write(ucpl_g, '(",",f12.6)', advance='no') rec_d
      do m = 1, nmap
#ifdef FABM_BOX_MUSE_FLUFF
         if (fluff_on) then
            write(ucpl_g, '(",",es16.8e3)', advance='no') exchange(ksp(m))
            cycle
         end if
#endif
#ifdef MUSE_DOM_CNP
         write(ucpl_g, '(",",es16.8e3)', advance='no') mapped_exchange(ksp(m))
#else
         write(ucpl_g, '(",",es16.8e3)', advance='no') acc(ksp(m)) + acc_plant(ksp(m))
#endif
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
      ! jsasaki 2026-12-14: spec_name is the engine's name_x in state order for all three maps.
      ! The same lookup rejects OMm/ONm/OPm as unknown species when MUSE_GCLASS is off.
      character(len=*), intent(in) :: name
      integer :: i
      kk = 0
      do i = 1, nspec
         if (trim(spec_name(i)) == trim(name)) kk = i
      end do
      if (kk == 0) call die('box_muse server: unknown MUSE species '//trim(name))
   end function

end module box_muse_server
