! Box driver for FABM: configuration of the MUSE bed (muse-ersem-box; TB-FVCOM box-ersem/docs/muse_ersem_box.md).
! The namelist &box_muse sits in the MUSE configuration file (box_run%benthic_config), next to MUSE's own groups
! (&column, &params, ...). Rank 0 (the box driver) and every bed rank read it.
module box_muse_cfg
#ifdef FABM_BOX_MUSE_FLUFF
   use sed_fluff, only: fluff_state, fluff_config, fluff_read, fluff_check, fluff_dom_required, fl_units, fl_elements
#endif
   implicit none

   public

   integer, parameter :: mrk = selected_real_kind(15, 300)
#ifdef MUSE_GCLASS
   ! jsasaki 2026-12-14: a single harvested pool can feed all four particulate classes.
   integer, parameter :: maxm = 32, maxt = 4, maxq = 8
#else
   integer, parameter :: maxm = 32, maxt = 3, maxq = 8
#endif
   integer, parameter :: tag_init = 1, tag_step = 2, tag_out = 3, tag_fin = 4, tag_reply = 5
   integer, parameter :: tag_save = 6   ! jsasaki 2026-11-23: bed_spinup.md 5.2: a non-terminating save of the bed

   ! dissolved exchange: MUSE species <-> host variable of the bottom cell (an interior state or diagnostic), the
   ! host units -> mmol m-3 factor, and optionally a host state that receives the increment instead (map_water is
   ! then a diagnostic that acts as a state variable, e.g. ERSEM's O3_TA whose sources go to O3_bioalk)
   character(len=64) :: map_species(maxm) = '', map_water(maxm) = '', map_delta(maxm) = ''
   real(mrk) :: map_scale(maxm) = 1.0_mrk
   ! deposition receivers (host bottom states, emptied every bed step) -> MUSE species with fractions
   character(len=64) :: dep_pool(maxm) = ''
   real(mrk) :: dep_scale(maxm) = 1.0_mrk
   character(len=8) :: dep_species(maxt, maxm) = ''
   real(mrk) :: dep_fraction(maxt, maxm) = 0.0_mrk
   ! bed PAR: an interior diagnostic of the host (W m-2) read in the bottom cell; '' = 0
   character(len=64) :: par_diag = 'light_parEIR'
   ! jsasaki 2026-11-22: review r2 #6: the attenuation coefficient (m-1) that turns the bottom layer's mean PAR into the
   ! PAR at the sediment surface: E_bed = E_mean x / expm1(x), x = Kd h ('' = use the layer mean)
   character(len=64) :: kd_diag = 'light_xEPS'
   ! jsasaki 2026-11-22: review r3 #5: an interior diagnostic booked over the accepted FABM stages as a source of one
   ! conserved quantity (units of the quantity per m3 per s after book_scale), e.g. ERSEM's pelagic denitrification
   character(len=64) :: book_diag = '', book_cq = ''
   real(mrk) :: book_scale = 0.0_mrk
   ! jsasaki 2026-11-22: review r3 #7: the full ERSEM bed inventory of the init file per element: variable, element
   ! (1 C, 2 N, 3 P, 4 Si) and the factor to mmol of the element per m2 (e.g. mg C -> 1/12.011, fixed N:C quotas)
   integer, parameter :: maxsrc = 64
   character(len=64) :: src_name(maxsrc) = ''
   integer :: src_elem(maxsrc) = 0
   ! jsasaki 2026-11-22: review r4 #5: ERSEM's historical N2 record counted in its total_nitrogen (not a bed stock;
   ! reported with the net N adjustment against the full aggregate), mmol N m-2 after src_n2_weight
   character(len=64) :: src_n2_name = ''
   real(mrk) :: src_n2_weight = 1.0_mrk
   real(mrk) :: src_weight(maxsrc) = 0.0_mrk
   ! budgets: host conserved quantities and the MUSE element (1 C, 2 N, 3 P, 4 Si, 5 S, 6 Fe, 7 Ca) of each
   character(len=64) :: cq_name(maxq) = ''
   integer :: cq_element(maxq) = 0
   ! initial bed: ERSEM benthic states by box from this NetCDF file (the driver's init file); '' = the MUSE namelist
   ! values for every box. state_in: directory with box_NNN.state of an earlier run (replaces both)
   character(len=1024) :: bed_init_file = '', state_in = '', state_out = '', out_dir = 'muse_out'
   ! shadow water of the MUSE species without a host variable
   logical :: reset_so4 = .true.       ! SO4, Ca reset to seawater at the bottom salinity every bed step
   logical :: remove_n2 = .true.       ! N2 removed every bed step (denitrified N leaves the system)
   logical :: fe_ox = .true.           ! escaped Fe2 oxidised (0.25 O2, -2 TA per Fe) and returned as Fe(III)
   ! relative mismatch of the per-step reconciliations that stops the run
   real(mrk) :: check_tol = 1.0e-9_mrk
   ! resuspension (ERSEM benthic_erosion + benthic_column_particulate_matter 'resuspension', ported): erosion rate
   ! v_er = er_m max(0, tau/rho - er_vcr^2) / (1000 (1 - er_porosity) 2650) 86400 (m d-1); the flux of each listed MUSE
   ! solid is v_er x its bulk concentration in the top cell, capped at er_max_rel (d-1) x its column inventory and at
   ! the top cell's content; it goes to res_water (host units per mmol: res_scale) in the bottom cell
   character(len=8)  :: res_species(maxm) = ''
   character(len=64) :: res_water(maxm) = ''
   real(mrk) :: res_scale(maxm) = 1.0_mrk
   real(mrk) :: er_m = 100.0_mrk, er_vcr = 0.02_mrk, er_porosity = 0.75_mrk, er_max_rel = 4.0_mrk
   !---> jsasaki 2026-12-12: TB-FVCOM box-ersem docs/spring_t57.md 18.10: optional per-box excess bed stress (NetCDF
   ! tau_exc (rec, box), Pa, on the operator's record clock: the area mean over the box's nodes of max(tau_max - tau_ce,
   ! 0) of the combined wave-current stress, made offline). When given, the erosion rate uses tau_exc/rho in place of
   ! max(0, taub/rho - er_vcr^2); '' (default) = the law above, unchanged
   character(len=1024) :: ero_file = ''
   !<--- jsasaki 2026-12-12
   ! jsasaki 2026-11-23: TB-FVCOM box-ersem/docs/sulfur_unification.md section 5: the host interior state that receives the
   ! bed's per-step sulfate interface increment acc(iSO4) (mmol S m-2 / cell height), e.g. 'pel_sulfur_SO4a'; '' = legacy
   character(len=64) :: book_so4 = ''
   ! jsasaki 2026-11-23: TB-FVCOM box-ersem bed_spinup.md 4.2-5.1: recording of the bed messages (forcing.bin) and the
   ! per-box bed configuration directory (box_NNN.cfg); defaults off
   logical :: rec_forcing = .false.
   ! jsasaki 2026-11-23: bed_spinup.md 5.3: a bed state snapshot (save_state) every bed_snap_days days of the run into
   ! muse_out/box_NNN/snap/ (for the time-depth plots); 0 (default) = off
   real(mrk) :: bed_snap_days = 0.0_mrk
   ! jsasaki 2026-11-24: bed_spinup.md 5.3 option (b): directory of box_NNN.state holding the given POC profiles (OMs,
   ! OMr, ONs, ONr, OPs, OPr); the bed is reset to them at load and at every cycle-end save; empty (default) = off
   character(len=1024) :: bed_hold_dir = ''
   character(len=1024) :: bed_box_dir = ''
   ! jsasaki 2026-11-23: one fixed boundary block at the end of every bed reply, shared with the bed spin-up design
   ! (box-ersem/docs/bed_spinup.md section 5.7): so4_book, ext_in(1:7), bur(1:7) (mmol m-2 per step; elements C, N,
   ! P, Si, S, Fe, Ca); zero when the features are off
   integer, parameter :: nblk = 15

#ifdef FABM_BOX_MUSE_FLUFF
   type particle_pair
      integer :: slot, element, bottom=0, mobile_id=0, pigment=0
      character(64) :: source, collector, mobile, units, mobile_units
      real(mrk) :: scale, inverse
   end type
   type(particle_pair), allocatable :: pairs(:)
   type(fluff_config) :: particle_cfg
   logical :: fluff_on=.false., continuing=.false.
   integer :: npair=0, nroutes=0
   character(1024) :: selected_cfg=''
   character(64) :: bypass_pool(maxm)='', route_pool(maxm)
   character(8) :: route_target(maxt,maxm)
   real(mrk) :: route_fraction(maxt,maxm), route_scale(maxm)
   integer :: dom_only(9)=0
   character(16), parameter :: solute(17)=[character(16)::'O2','NO3','NH4','PO4','Si','H2S','DIC','TA', &
      'DOC','DON','DOP','DOCSL','DONSL','DOPSL','DOCR','DONR','DOPR']
   character(16), parameter :: host_sol(17)=[character(16)::'O2_o','N3_n','N4_n','N1_p','N5_s','pel_sulfur_H2S', &
      'O3_c','O3_TA','R1_c','R1_n','R1_p','R2_c','R2_n','R2_p','R3_c','R3_n','R3_p']
   character(16), parameter :: sol_units(17)=[character(16)::'mmol O_2/m^3','mmol N/m^3','mmol N/m^3', &
      'mmol P/m^3','mmol Si/m^3','mmol S/m^3','mmol C/m^3','mmol/m^3', &
      'mg C/m^3','mmol N/m^3','mmol P/m^3','mg C/m^3','mmol N/m^3','mmol P/m^3','mg C/m^3','mmol N/m^3','mmol P/m^3']
   character(8), parameter :: currency(5)=[character(8)::'mg C','mmol N','mmol P','mmol Si','umol Fe']
   integer :: fluff_save_steps=0
   character(32) :: fluff_window_end=''  ! UTC end of the full run when stop cuts a leg short
   namelist /box_muse/ bypass_pool,fluff_save_steps,fluff_window_end
#endif
   namelist /box_muse/ map_species, map_water, map_delta, map_scale, dep_pool, dep_scale, dep_species, dep_fraction, &
                       par_diag, kd_diag, book_diag, book_cq, book_scale, src_name, src_elem, src_weight, &
                       src_n2_name, src_n2_weight, &   ! jsasaki 2026-11-22: review r4 #5
                       cq_name, cq_element, bed_init_file, &
                       state_in, state_out, out_dir, reset_so4, &
                       remove_n2, fe_ox, check_tol, res_species, res_water, res_scale, er_m, er_vcr, er_porosity, &
                       er_max_rel, &
                       ero_file, &   ! jsasaki 2026-12-12: spring_t57.md 18.10
                       book_so4, &   ! jsasaki 2026-11-23: sulfur_unification.md section 5
                       rec_forcing, bed_box_dir, &   ! jsasaki 2026-11-23: bed_spinup.md 4.2-5.1
                       bed_snap_days, &   ! jsasaki 2026-11-23: bed_spinup.md 5.3
                       bed_hold_dir   ! jsasaki 2026-11-24: bed_spinup.md 5.3 option (b)

   private :: box_muse   ! Avoid exporting the namelist into the module of the same name.
   integer :: nmap = 0, ndep = 0, ncqm = 0, nres = 0

   ! per-box initial values sent to a bed rank (ERSEM -> MUSE &om_init_ersem / &benthos), in this order
   integer, parameter :: noi = 21
   character(len=16), parameter :: oi_name(noi) = [character(len=16) :: 'q6_c', 'q6_n', 'q6_p', 'q6_s', 'q6_pen', &
      'q6_n_pen', 'q6_p_pen', 'q6_s_pen', 'q7_c', 'q7_n', 'q7_p', 'q7_pen', 'q7_n_pen', 'q7_p_pen', 'q1_c', 'q1_n', &
      'q1_p', 'bl2_c', 'si_inv', 'y2_c', 'y4_c']

contains

   subroutine read_muse_cfg(path, ok, msg)
      use muse_engine, only: has_group
#ifdef MUSE_GCLASS
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#endif
      character(len=*), intent(in)  :: path
      logical,          intent(out) :: ok
      character(len=*), intent(out) :: msg
      integer :: u, ios, m
#ifdef FABM_BOX_MUSE_FLUFF
      type(fluff_state), allocatable :: tmp
      if (selected_cfg/='') then
         ok=path==selected_cfg
         msg=''
         if (.not.ok) msg='MUSE configuration changed after selection'
         return
      end if
#endif
      ok = .false.
      open (newunit=u, file=trim(path), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         msg = 'cannot open the MUSE configuration '//trim(path)
         return
      end if
      read (u, nml=box_muse, iostat=ios)
      if (has_group(u,'fluff')) then
#ifdef FABM_BOX_MUSE_FLUFF
         call fluff_read(u,tmp,path(:index(path,'/',back=.true.)))
         fluff_on=allocated(tmp)
         if (fluff_on) particle_cfg=tmp%cfg
#else
         if (requested(u)) then
            close(u)
            msg='enabled &fluff requires FABM_BOX_MUSE_FLUFF=ON'
            return
         end if
#endif
      end if
      close (u)
      if (ios /= 0) then
         msg = 'error reading namelist box_muse in '//trim(path)
         return
      end if
      nmap = count(map_species /= '')
      ndep = count(dep_pool /= '')
      ncqm = count(cq_name /= '')
      nres = count(res_species /= '')
      if (any(res_species(1:nres) == '') .or. count(res_water /= '') /= nres) then
         msg = 'box_muse: res_species and res_water must be equally long, without gaps'
         return
      end if
      if (len_trim(ero_file) > 0 .and. nres == 0) then   ! jsasaki 2026-12-12: spring_t57.md 18.10
         msg = 'box_muse: ero_file needs res_species (nothing would be resuspended)'
         return
      end if
      if (any(map_species(1:nmap) == '') .or. count(map_water /= '') /= nmap) then
         msg = 'box_muse: map_species and map_water must be equally long, without gaps'
         return
      end if
      if (any(dep_pool(1:ndep) == '') .or. any(cq_name(1:ncqm) == '')) then
         msg = 'box_muse: gaps in dep_pool or cq_name'
         return
      end if
#ifdef MUSE_DOM_CNP
      if (.not. valid_dom_maps(msg)) return
#endif
      do m = 1, nmap
         if (.not. (map_scale(m) > 0.0_mrk)) then
            msg = 'box_muse: map_scale must be > 0'
            return
         end if
      end do
      do m = 1, ndep
#ifdef MUSE_GCLASS
         ! jsasaki 2026-12-14: a split must conserve one harvest without negative or unassigned shares.
         if (any(.not. ieee_is_finite(dep_fraction(:, m))) .or. any(dep_fraction(:, m) < 0._mrk) .or. &
             any(dep_species(:, m) == '' .and. dep_fraction(:, m) /= 0._mrk)) then
            msg = 'box_muse: invalid deposition fractions or missing species for '//trim(dep_pool(m))
            return
         end if
#endif
         if (abs(sum(dep_fraction(:, m), mask=dep_species(:, m) /= '') - 1.0_mrk) > 1.0e-12_mrk) then
            msg = 'box_muse: the deposition fractions of '//trim(dep_pool(m))//' must sum to 1'
            return
         end if
      end do
      if (any(cq_element(1:ncqm) < 1) .or. any(cq_element(1:ncqm) > 7)) then
         msg = 'box_muse: cq_element must be 1..7'
         return
      end if
      ! jsasaki 2026-11-23: sulfur_unification.md 4.3: the sulfate booking needs the shadow reset and an unmapped SO4
      if (len_trim(book_so4) > 0 .and. (.not. reset_so4 .or. any(map_species(1:nmap) == 'SO4'))) then
         msg = 'box_muse: book_so4 needs reset_so4 = .true. and SO4 absent from map_species'
         return
      end if
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) then
         if (.not.build_tables(msg)) return
      else if (any(bypass_pool/='')) then
         msg='bypass_pool requires enabled fluff'
         return
      end if
      selected_cfg=path
#endif
      ok = .true.
      msg = ''
   end subroutine

#ifdef MUSE_DOM_CNP
   logical function valid_dom_maps(msg) result(valid)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use sed_network_x, only: name_x, solid_x
      character(len=*), intent(out) :: msg
      character(len=5), parameter :: bed(9) = [character(len=5) :: &
         'DOC', 'DON', 'DOP', 'DOCSL', 'DONSL', 'DOPSL', 'DOCR', 'DONR', 'DOPR']
      character(len=4), parameter :: water(9) = ['R1_c','R1_n','R1_p','R2_c','R2_n','R2_p','R3_c','R3_n','R3_p']
      character(len=64) :: dest(maxm)
      logical :: mapped(9)
      real(mrk) :: scale
      integer :: m, j

      valid = .false.
      mapped = .false.
      dest = merge(map_delta, map_water, map_delta /= '')
      do m = 1, nmap
         if (.not. any(name_x == map_species(m) .and. .not. solid_x)) then
            msg = 'box_muse: unknown or solid mapped species '//trim(map_species(m))
            return
         end if
         if (map_water(m) == '' .or. .not. ieee_is_finite(map_scale(m))) then
            msg = 'box_muse: missing water variable or non-finite scale for '//trim(map_species(m))
            return
         end if
         if (any(map_species(:m-1) == map_species(m))) then
            msg = 'box_muse: duplicate map_species '//trim(map_species(m))
            return
         end if
         if (any(map_water(:m-1) == map_water(m)) .or. any(dest(:m-1) == dest(m))) then
            msg = 'box_muse: duplicate water map or increment destination for '//trim(map_water(m))
            return
         end if
         do j = 1, size(bed)
            if (map_species(m) /= bed(j) .and. map_water(m) /= water(j) .and. dest(m) /= water(j)) cycle
            if (map_species(m) /= bed(j) .or. map_water(m) /= water(j) .or. map_delta(m) /= '') then
               msg = 'box_muse: expected '//trim(bed(j))//' mapped directly to '//water(j)
               return
            end if
            scale = merge(1._mrk/12.011_mrk, 1._mrk, mod(j-1,3) == 0)
            if (abs(map_scale(m)-scale) > 1.e-12_mrk) then
               msg = 'box_muse: invalid scale for '//trim(bed(j))//' (C requires 1/12.011, N and P require 1)'
               return
            end if
            mapped(j) = .true.
         end do
      end do
      if (.not. all(mapped([1,2,3,4,7])) .or. (count(mapped) /= 5 .and. count(mapped) /= 9)) then
         msg = 'box_muse: MUSE_DOM_CNP needs R1 CNP and both R2 and R3 mapped as full CNP triplets or both C-only'
         return
      end if
      valid = .true.
   end function
#endif

#ifdef FABM_BOX_MUSE_FLUFF
#include "box_fluff_tables.inc"
#else
   ! Pre-fluff engines have no sed_fluff module. Accept the complete disabled
   ! namelist without opening a water file, including enabled after other keys.
   logical function requested(u)
      integer, intent(in) :: u
      integer :: ios
      logical :: enabled,return_fast
      character(256) :: water_file,water_only(6),law,incorporation,erosion,initial,budget,live_mode
      real(mrk) :: h_fluff,sd,d_inter,er,max_rel,tau_ce_fluff,source_depth,stress_pa,initial_number
      real(mrk) :: initial_c(16),initial_n(16),initial_p(16),initial_si(16),initial_fe(16)
      namelist /fluff/ enabled,water_only,law,h_fluff,incorporation,sd,d_inter,erosion,er,max_rel,tau_ce_fluff, &
         initial,source_depth,initial_c,initial_n,initial_p,initial_si,initial_fe,initial_number,budget,water_file, &
         stress_pa,return_fast,live_mode
      enabled=.false.
      rewind(u)
      read(u,nml=fluff,iostat=ios)
      requested=enabled.or.ios/=0
   end function
#endif

   ! message lengths (reals)
   integer function len_init()
      len_init = 5 + nmap + noi   ! hw, T, S, PAR, dt_bed, mapped water, initial values
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) len_init=len_init+npair+1
#endif
   end function
   integer function len_step()
      ! t, dt, hw, T, S, PAR, mapped water, harvested deposition, erosion rate, forcing record start
      ! jsasaki 2026-11-22: review r2 #7: + the start time of the forcing record (s since the run start)
      len_step = 8 + nmap + ndep
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) len_step=len_step+npair+3
#endif
   end function
   integer function len_reply()
      ! w(nmap), cumulative exchange acc(nmap), inventories(7), exports(4), Fe-ox O2 and TA (cumulative), nsplit, ok,
      ! resuspended amounts of this step (nres, mmol m-2)
      ! jsasaki 2026-11-23: + the boundary block (nblk; sulfur_unification.md 4.3, bed_spinup.md 5.7)
      len_reply = 2*nmap + 7 + 4 + 2 + 2 + nres + nblk
#ifdef FABM_BOX_MUSE_FLUFF
      if (fluff_on) len_reply=len_reply+2*npair+26
#endif
   end function
   ! jsasaki 2026-11-23: offset of the boundary block in the reply (so4_book at off_blk() + 1, ext_in at + 2..8, bur at
   ! + 9..15)
   integer function off_blk()
      off_blk = 2*nmap + 15 + nres
   end function

end module box_muse_cfg
