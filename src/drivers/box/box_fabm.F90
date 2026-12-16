! Box driver for FABM: FABM coupling (initialisation, environment, right-hand side, ODE step with the validity
! policy of the 0-D driver, conserved quantities, vertical movement, MUSE extension points).
!
! State layout: cc(0:ncell-1, numc), cell c = (b-1)*nlayer + k-1 (box_shared), columns 1..n_int interior,
! n_int+1..n_int+n_bt bottom (held at the bottom cell of each box), then surface (held at the surface cell).
! Entries that are not used (slots below the bed; bottom/surface columns off their cell) hold unused_value (1) so
! that Patankar schemes, which divide by the state, see a harmless positive number; they are never output.
! Rates from FABM are per second; the ODE step uses dt in seconds (no per-day scaling anywhere in the host).

#undef REALTYPE
#undef _ZERO_
#undef _ONE_
#define REALTYPE real(rk)
#define _ZERO_ 0._rk
#define _ONE_  1._rk

module box_fabm

   use fabm
   use fabm_types, only: output_none, type_model_list_node, type_global_standard_variable, &   ! jsasaki 2026-11-23: + box_step_length
                         type_interior_standard_variable, &   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2: shear variables
                         type_horizontal_standard_variable    ! jsasaki 2026-12-12: spring_t57.md 18.11: box_bed_stress_excess
   use box_shared
   use box_config, only: gate_trace, ledger_names, ledger_names_opt, ledger_hz_names, ledger_hz_names_opt, &   ! jsasaki 2026-11-23: sulfur_unification.md G3
                         ledger_face_states, ledger_face_states_opt, ledger_face_layer   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2

   implicit none

   private
   ! jsasaki 2026-11-22: review r1 #6 #12: validate_initial, refresh_outputs
   public validate_initial, refresh_outputs, compute_weights   ! jsasaki 2026-11-22: review r2: compute_weights
   public init_fabm, initialize_state, bio_step, link_state_global, prepare, vertical_movement, compute_totals, state_mass, &
          check_finite_used, benthic_step, report_bio_statistics
   public model, n_int, n_bt, n_sf, numc, ncq, cc, w_int, w_bt, w_sf, cq_names, cq_units, t_model
#ifdef FABM_BOX_MUSE_FLUFF
   public link_state, linked_state_valid, t_step, stage, stage_t0, stage_h, in_step, stage_bad
   public sflux_acc, bflux_acc, led_acc, led_hz_acc, led_face_before
   public rep_box_count, n_substep_events, n_clip_events, n_invalid, n_nonfinite, max_depth, smallest_dt
#endif
   public rep_mass, rep_cq, sflux_cq, bflux_cq, record_fluxes
   public rep_box_mass   ! jsasaki 2026-11-22: box-ersem PFT niche budget: per-box repair booking in main
   public ledger_face_begin, ledger_face_end   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
   ! MUSE extension points (design 5.4)
   public bottom_slot, bottom_cell_index, bottom_cell_thickness, bottom_cell_volume, bed_area, interior_index, &
          bottom_cell_value, set_bottom_cell_value

   class (type_fabm_model), pointer, save :: model => null()
   integer :: n_int = 0, n_bt = 0, n_sf = 0, numc = 0, ncq = 0
   real(rk), allocatable, target :: cc(:,:)               ! (0:ncell-1, numc)
   real(rk), allocatable, target :: bt_work(:,:), sf_work(:,:)
   real(rk), allocatable :: w_int(:,:), w_bt(:,:), w_sf(:,:)   ! conserved-quantity weights (ncq, n)
   character(len=64), allocatable :: cq_names(:), cq_units(:)
   real(rk), target :: yearday = 0.0_rk, days_in_year = 365.0_rk, calendar_year = 1970.0_rk
   ! jsasaki 2026-11-23: sulfur_unification.md 4.2: the length (s) of the trial being evaluated, 0 outside a trial;
   ! linked only when a model requests the scalar 'box_step_length' (ERSEM sulfur_cycle isw_law = 1)
   real(rk), target :: box_step_len = 0.0_rk
   integer :: utrace = 0   ! jsasaki 2026-11-23: G3 gate trace unit
   logical :: trace_open = .false.   ! jsasaki 2026-11-23: newunit units are negative, so a flag marks the open trace
   real(rk) :: t_model = 0.0_rk
   real(rk) :: t_step = 0.0_rk
   integer(kind=8), public :: n_rhs_evals = 0
   integer :: ode = 1
   logical :: adaptive = .true., repair = .false.
   real(rk) :: dt_nominal = 600.0_rk, min_fraction = 1.0e-6_rk

   ! constants linked by name (&box_env)
   type type_const_field
      real(rk), allocatable :: a3(:,:)
      real(rk), allocatable :: a2(:)
      real(rk), pointer :: s => null()
   end type
   type (type_const_field), allocatable, target :: consts(:)

   ! statistics and signed repair mass
   integer(kind=8) :: n_substep_events = 0, n_clip_events = 0, n_invalid = 0, n_nonfinite = 0
   integer(kind=8), public :: n_euler_fallback = 0   ! jsasaki 2026-11-22: review r2 #1
   integer :: ode_run = 1
   integer :: max_depth = 0
   real(rk) :: smallest_dt = huge(1.0_rk)
   real(rk), allocatable :: rep_mass(:)     ! (numc) signed mass added by repairs (interior: units*m3; bed: units*m2*m2)
   ! jsasaki 2026-11-22: box-ersem closure section 11: per box and variable: repairs that changed it, signed mass
   integer(kind=8), allocatable :: rep_box_count(:,:)
   real(rk), allocatable :: rep_box_mass(:,:)
   !---> jsasaki 2026-11-22: review r1 #10 #11: per-box repair and interface budgets, stage-weighted fluxes
   real(rk), allocatable :: rep_cq(:,:)     ! (nbox, ncq) signed conserved quantity added by repairs
   ! net surface and bottom sources of the conserved quantities, integrated with the stage weights of the scheme
   real(rk), allocatable :: sflux_cq(:,:), bflux_cq(:,:)       ! (nbox, ncq), accepted trials only
   real(rk), allocatable :: sflux_acc(:,:), bflux_acc(:,:)     ! (nbox, ncq), the current trial
   logical :: record_fluxes = .false.
   !---> jsasaki 2026-11-22: muse-ersem-box review r3 #5: an interior diagnostic booked over the accepted stages like the
   ! interface fluxes (e.g. ERSEM's pelagic denitrification B1_fdenit as a nitrogen sink): book_cum(b) = integral of
   ! book_rate_scale x sum(V x diagnostic) dt over the accepted trials; off (idiag_book = 0) by default
   integer, public :: idiag_book = 0
   real(rk), public :: book_rate_scale = 0.0_rk
   real(rk), allocatable, public :: book_acc(:), book_cum(:)
   !<--- jsasaki 2026-11-22
   !---> jsasaki 2026-11-28: TB-FVCOM box-ersem docs/aggregation_sinking.md 5.2: the accepted-stage ledger. Series i of each
   ! group is the cumulative amount per box area from the run start: interior diagnostics (rate per day x accepted stage length
   ! in days, volume-weighted V/A), bottom diagnostics (rate per day x stage length), the sinking-step inventory change of the
   ! listed states below the face, and the cumulative MUSE receiver harvest. Index 0 = a name the model does not have (an *_opt
   ! entry): booked and written as a structural zero. All counts are 0 (nothing booked, nothing written) unless configured.
   integer, public :: led_n = 0, led_hz_n = 0, led_face_n = 0, harv_n = 0
   character(len=128), allocatable, public :: led_name(:), led_hz_name(:), led_face_name(:)
   character(len=64),  allocatable, public :: harv_name(:)
   character(len=128), allocatable, public :: led_units(:), led_hz_units(:), led_face_units(:), harv_units(:)
   integer, allocatable :: led_idx(:), led_hz_idx(:), led_face_idx(:)
   real(rk), allocatable, public :: led_cum(:,:), led_hz_cum(:,:), led_face_cum(:,:), harv_cum(:,:)   ! (nbox, n) / (n, nbox)
   real(rk), allocatable :: led_acc(:,:), led_hz_acc(:,:), led_face_before(:,:)
   !<--- jsasaki 2026-11-28
   ! stage bookkeeping of the explicit schemes (Euler, midpoint RK2, classical RK4 of the GOTM template)
   logical  :: in_step = .false., stage_bad = .false.
   integer  :: stage = 0
   real(rk) :: stage_t0 = 0.0_rk, stage_h = 0.0_rk
   real(rk), allocatable :: stage_offset(:), stage_weight(:)
   !<--- jsasaki 2026-11-22

contains

#include "ode_solvers_template.F90"

   ! ===============================================================================================================
   subroutine init_fabm(yaml, dt, ode_method, adaptive_dt, min_dt_fraction, repair_state, env_names, env_values, &
                        diag_names)
      character(len=*), intent(in) :: yaml
      real(rk),         intent(in) :: dt, min_dt_fraction
      integer,          intent(in) :: ode_method
      logical,          intent(in) :: adaptive_dt, repair_state
      character(len=*), intent(in) :: env_names(:), diag_names(:)
      real(rk),         intent(in) :: env_values(:)
      integer :: i, j, b, n
      type (type_fabm_interior_variable_id)   :: iid
      type (type_fabm_horizontal_variable_id) :: hid
      type (type_fabm_scalar_variable_id)     :: sid
      logical :: all_diag
      logical :: shear_rate_given, need_sq, need_eps, need_rate   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2

      shear_rate_given = .false.   ! jsasaki 2026-11-28
      ode = ode_method
      adaptive = adaptive_dt
      repair = repair_state
      dt_nominal = dt
      min_fraction = min_dt_fraction

      model => fabm_create_model(trim(yaml))
      n_int = size(model%interior_state_variables)
      n_bt  = size(model%bottom_state_variables)
      n_sf  = size(model%surface_state_variables)
      numc  = n_int + n_bt + n_sf
      ncq   = size(model%conserved_quantities)
      call logmsg('FABM: interior/bottom/surface state variables: ')
      write (stdout, '(3x,3(i0,1x),a,i0)') n_int, n_bt, n_sf, ' conserved quantities: ', ncq

      call model%set_domain(nlayer, nbox, seconds_per_time_unit=1.0_rk)
      call model%set_bottom_index(kb)

      allocate(cc(0:ncell-1, numc), bt_work(nbox, n_bt), sf_work(nbox, n_sf))
      cc = unused_value
      bt_work = 0.0_rk
      sf_work = 0.0_rk
      call link_state_global()

      ! environment from the box operator (box_shared arrays, slot order)
      call model%link_interior_data(fabm_standard_variables%temperature, temp)
      call model%link_interior_data(fabm_standard_variables%practical_salinity, salt)
      call model%link_interior_data(fabm_standard_variables%density, rho)
      call model%link_interior_data(fabm_standard_variables%cell_thickness, thick)
      call model%link_interior_data(fabm_standard_variables%depth, zdepth)
      call model%link_interior_data(fabm_standard_variables%pressure, pres)
      call model%link_horizontal_data(fabm_standard_variables%surface_downwelling_shortwave_flux, swrad)
      call model%link_horizontal_data(fabm_standard_variables%wind_speed, wind)
      call model%link_horizontal_data(fabm_standard_variables%bottom_stress, taub)
      call model%link_horizontal_data(fabm_standard_variables%surface_air_pressure, pair)
      call model%link_horizontal_data(fabm_standard_variables%surface_temperature, sst)
      call model%link_horizontal_data(fabm_standard_variables%latitude, lat)
      call model%link_horizontal_data(fabm_standard_variables%longitude, lon)
      call model%link_horizontal_data(fabm_standard_variables%bottom_depth, hcol)
      call model%link_horizontal_data(fabm_standard_variables%bottom_depth_below_geoid, hcol)
      call model%link_scalar(fabm_standard_variables%number_of_days_since_start_of_the_year, yearday)
      call model%link_scalar(fabm_standard_variables%number_of_days_in_year, days_in_year)
      call model%link_scalar(fabm_standard_variables%calendar_year, calendar_year)

      ! user constants by name (&box_env); later links take precedence over the operator environment
      n = count(len_trim(env_names) > 0)
      allocate(consts(n))
      j = 0
      do i = 1, size(env_names)
         if (len_trim(env_names(i)) == 0) cycle
         j = j + 1
         iid = model%get_interior_variable_id(trim(env_names(i)))
         if (associated(iid%variable)) then
            allocate(consts(j)%a3(nlayer, nbox))
            consts(j)%a3 = env_values(i)
            call model%link_interior_data(iid, consts(j)%a3, source=data_source_user)   ! jsasaki 2026-11-22: review r1 #9
            call logmsg('  constant (interior) '//trim(env_names(i)))
            cycle
         end if
         hid = model%get_horizontal_variable_id(trim(env_names(i)))
         if (associated(hid%variable)) then
            allocate(consts(j)%a2(nbox))
            consts(j)%a2 = env_values(i)
            call model%link_horizontal_data(hid, consts(j)%a2, source=data_source_user)   ! jsasaki 2026-11-22: review r1 #9
            call logmsg('  constant (horizontal) '//trim(env_names(i)))
            cycle
         end if
         !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: the constant shear rate (module phyto_aggregation, shear_source 2)
         ! is found by its standard name
         if (trim(env_names(i)) == 'box_shear_rate') then
            iid = model%get_interior_variable_id(type_interior_standard_variable(name='box_shear_rate', units='s-1'))
            if (associated(iid%variable)) then
               allocate(consts(j)%a3(nlayer, nbox))
               consts(j)%a3 = env_values(i)
               call model%link_interior_data(iid, consts(j)%a3, source=data_source_user)
               call logmsg('  constant (interior) box_shear_rate')
               shear_rate_given = .true.
               cycle
            end if
         end if
         !<--- jsasaki 2026-11-28
         sid = model%get_scalar_variable_id(trim(env_names(i)))
         if (associated(sid%variable)) then
            allocate(consts(j)%s)
            consts(j)%s = env_values(i)
            call model%link_scalar(sid, consts(j)%s, source=data_source_user)   ! jsasaki 2026-11-22: review r1 #9
            call logmsg('  constant (scalar) '//trim(env_names(i)))
            cycle
         end if
         call fatal('init_fabm', 'box_env: no FABM variable named '//trim(env_names(i)))
      end do

      !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: the turbulence source mode (file, constant or none). The model's
      ! dependencies are resolved here, before model%start: a model that asks for shear in the mode "none" stops with an
      ! explicit message, and so does a shear file that no model asks for
      shear_rate_given = any(env_names == 'box_shear_rate')
      iid = model%get_interior_variable_id(type_interior_standard_variable(name='box_shear_sqrt_dissipation', units='m s-3/2'))
      need_sq = associated(iid%variable)
      iid = model%get_interior_variable_id(type_interior_standard_variable(name='box_shear_dissipation', units='m2 s-3'))
      need_eps = associated(iid%variable)
      iid = model%get_interior_variable_id(type_interior_standard_variable(name='box_shear_rate', units='s-1'))
      need_rate = associated(iid%variable)
      if (need_sq .neqv. need_eps) call fatal('init_fabm', 'a model asks for only one of box_shear_sqrt_dissipation, '// &
         'box_shear_dissipation')
      if (need_sq .and. .not. shear_active) call fatal('init_fabm', 'a model asks for the shear moments '// &
         '(box_shear_sqrt_dissipation, box_shear_dissipation) but no shear_file is given (turbulence source mode: none)')
      if (need_rate .and. .not. shear_rate_given) call fatal('init_fabm', 'a model asks for box_shear_rate but &box_env '// &
         'has no constant of that name (turbulence source mode: none)')
      if (need_sq .and. need_rate) call fatal('init_fabm', 'models ask for both the shear moments and box_shear_rate: one '// &
         'turbulence source mode per run')
      if (shear_active .and. .not. need_sq) call fatal('init_fabm', 'shear_file is given but no model asks for the shear moments')
      if (shear_active) then
         call model%link_interior_data(type_interior_standard_variable(name='box_shear_sqrt_dissipation', units='m s-3/2'), shear_sqrt)
         call model%link_interior_data(type_interior_standard_variable(name='box_shear_dissipation', units='m2 s-3'), shear_eps)
         call logmsg('  shear moments linked from the shear file (piecewise constant per operator record)')
      end if
      !---> jsasaki 2026-12-12: spring_t57.md 18.11: the excess bed stress of the settled phytoplankton (ERSEM phyto_bed)
      hid = model%get_horizontal_variable_id(type_horizontal_standard_variable(name='box_bed_stress_excess', units='Pa'))
#ifdef FABM_BOX_MUSE_FLUFF
      if ((associated(hid%variable).or.muse_uses_excess).and..not.bed_excess_active) &
         call fatal('init_fabm','a model asks for box_bed_stress_excess but no bed_excess_file is given')
      if (bed_excess_active.and..not.(associated(hid%variable).or.muse_uses_excess)) &
         call fatal('init_fabm','bed_excess_file is given but no model asks for box_bed_stress_excess')
      if (associated(hid%variable).and.muse_uses_excess) call fatal('init_fabm','second particle erosion owner')
      if (associated(hid%variable)) then
#else
      if (associated(hid%variable) .and. .not. bed_excess_active) call fatal('init_fabm', 'a model asks for '// &
         'box_bed_stress_excess but no bed_excess_file is given')
      if (bed_excess_active .and. .not. associated(hid%variable)) call fatal('init_fabm', 'bed_excess_file is given but '// &
         'no model asks for box_bed_stress_excess')
      if (bed_excess_active) then
#endif
         call model%link_horizontal_data(type_horizontal_standard_variable(name='box_bed_stress_excess', units='Pa'), tau_exc_fluff)
         call logmsg('  box_bed_stress_excess linked from the bed excess file (piecewise constant per operator record)')
      end if
      !<--- jsasaki 2026-12-12
      call init_ledger()
      !<--- jsasaki 2026-11-28

      ! diagnostics to save
      all_diag = any(diag_names == 'all')
      do i = 1, size(model%interior_diagnostic_variables)
         if (all_diag .or. any(diag_names == model%interior_diagnostic_variables(i)%name)) then
            if (model%interior_diagnostic_variables(i)%output /= output_none) &
               model%interior_diagnostic_variables(i)%save = .true.
         end if
      end do
      do i = 1, size(model%horizontal_diagnostic_variables)
         if (all_diag .or. any(diag_names == model%horizontal_diagnostic_variables(i)%name)) then
            if (model%horizontal_diagnostic_variables(i)%output /= output_none) &
               model%horizontal_diagnostic_variables(i)%save = .true.
         end if
      end do

      !---> jsasaki 2026-11-23: sulfur_unification.md 4.2: the host step length for models that integrate their own
      ! stiff terms over the step (ERSEM sulfur_cycle isw_law = 1); explicit Euler only (the extents are the step's)
      sid = model%get_scalar_variable_id(type_global_standard_variable(name='box_step_length', units='s'))
      if (associated(sid%variable)) then
         if (ode_method /= 1) call fatal('init_fabm', 'box_step_length (sulfur isw_law = 1) needs ode_method = 1')
         call model%link_scalar(sid, box_step_len)
         call logmsg('  host step length linked: box_step_length')
      end if
      !<--- jsasaki 2026-11-23

      call model%start()

      !---> jsasaki 2026-11-22: review r1 #10 #11: per-box budgets; stage times and weights of the scheme
      allocate(rep_mass(numc), rep_cq(nbox, ncq), sflux_cq(nbox, ncq), bflux_cq(nbox, ncq), sflux_acc(nbox, ncq), &
               bflux_acc(nbox, ncq))
      rep_mass = 0.0_rk; rep_cq = 0.0_rk; sflux_cq = 0.0_rk; bflux_cq = 0.0_rk; sflux_acc = 0.0_rk; bflux_acc = 0.0_rk
      call set_scheme(ode)   ! jsasaki 2026-11-22: review r2 #1: also used by the Euler fallback
      !<--- jsasaki 2026-11-22
      ! jsasaki 2026-11-22: box-ersem closure section 11: repairs per box and state variable (count, signed mass)
      allocate(rep_box_count(nbox, numc), rep_box_mass(nbox, numc))
      rep_box_count = 0; rep_box_mass = 0.0_rk
      allocate(cq_names(ncq), cq_units(ncq))
      do i = 1, ncq
         cq_names(i) = model%conserved_quantities(i)%name
         cq_units(i) = model%conserved_quantities(i)%units
      end do

      ! report the module time-scales: the host never rescales rates (the 86400x unit defect class, review 6)
      call logmsg('FABM rates are per second; the host integrates them with dt in seconds (no per-day scaling).')
      call report_module_time_units()
   end subroutine init_fabm

   subroutine report_module_time_units()
      ! the time unit (self%dt) each model instance declares its rates in; FABM converts them to per second.
      ! Printed so that a module whose rates are declared per day without setting dt (the 86400x defect class of
      ! ERSEM dom_decay/pom_decay before rates_per_day) is visible at start-up.
      type (type_model_list_node), pointer :: node
      integer :: nday, nsec
      character(len=1024) :: others
      character(len=256) :: line
      nday = 0; nsec = 0; others = ''
      node => model%root%children%first
      do while (associated(node))
         if (node%model%dt == 86400.0_rk) then
            nday = nday + 1
         else if (node%model%dt == 1.0_rk) then
            nsec = nsec + 1
            if (len_trim(others) < 900) others = trim(others)//' '//trim(node%model%name)
         else
            write (line, '(a,a,g0,a)') trim(node%model%name), '(dt=', node%model%dt, ')'
            if (len_trim(others) < 900) others = trim(others)//' '//trim(line)
         end if
         node => node%next
      end do
      write (line, '(a,i0,a,i0,a)') 'model time units: ', nday, ' instances per day (dt = 86400 s), ', nsec, &
         ' per second (dt = 1 s):'
      call logmsg(trim(line)//trim(others))
   end subroutine

   !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: the accepted-stage ledger (all lists empty = off)
   subroutine init_ledger()
      integer :: i, j, n, nopt
      character(len=128) :: nm
      logical :: opt, found

      ! interior diagnostics: names first, then the optional ones
      n = count(len_trim(ledger_names) > 0)
      nopt = count(len_trim(ledger_names_opt) > 0)
      led_n = n + nopt
      allocate(led_name(led_n), led_idx(led_n), led_units(led_n))
      do i = 1, led_n
         opt = i > n
         call pick_name(ledger_names, ledger_names_opt, i, n, nm)
         led_name(i) = nm
         led_idx(i) = 0
         led_units(i) = 'n/a (structural zero)'
         found = .false.
         do j = 1, size(model%interior_diagnostic_variables)
            if (model%interior_diagnostic_variables(j)%name == trim(nm)) then
               if (model%interior_diagnostic_variables(j)%output == output_none) &
                  call fatal('init_ledger', 'ledger diagnostic '//trim(nm)//' cannot be stored (output_none)')
               model%interior_diagnostic_variables(j)%save = .true.
               led_idx(i) = j
               led_units(i) = integrated_units(model%interior_diagnostic_variables(j)%units)
               found = .true.
            end if
         end do
         if (.not. found) then
            if (.not. opt) call fatal('init_ledger', 'ledger_names: no interior diagnostic '//trim(nm))
            call logmsg('ledger: '//trim(nm)//' is not in the model: structural zero')
         end if
      end do
      allocate(led_cum(nbox, led_n), led_acc(nbox, led_n))
      led_cum = 0.0_rk; led_acc = 0.0_rk

      ! bottom (horizontal) diagnostics
      n = count(len_trim(ledger_hz_names) > 0)
      nopt = count(len_trim(ledger_hz_names_opt) > 0)
      led_hz_n = n + nopt
      allocate(led_hz_name(led_hz_n), led_hz_idx(led_hz_n), led_hz_units(led_hz_n))
      do i = 1, led_hz_n
         opt = i > n
         call pick_name(ledger_hz_names, ledger_hz_names_opt, i, n, nm)
         led_hz_name(i) = nm
         led_hz_idx(i) = 0
         led_hz_units(i) = 'n/a (structural zero)'
         found = .false.
         do j = 1, size(model%horizontal_diagnostic_variables)
            if (model%horizontal_diagnostic_variables(j)%name == trim(nm)) then
               if (model%horizontal_diagnostic_variables(j)%output == output_none) &
                  call fatal('init_ledger', 'ledger diagnostic '//trim(nm)//' cannot be stored (output_none)')
               model%horizontal_diagnostic_variables(j)%save = .true.
               led_hz_idx(i) = j
               led_hz_units(i) = integrated_units(model%horizontal_diagnostic_variables(j)%units)
               found = .true.
            end if
         end do
         if (.not. found) then
            if (.not. opt) call fatal('init_ledger', 'ledger_hz_names: no horizontal diagnostic '//trim(nm))
            call logmsg('ledger: '//trim(nm)//' is not in the model: structural zero')
         end if
      end do
      allocate(led_hz_cum(nbox, led_hz_n), led_hz_acc(nbox, led_hz_n))
      led_hz_cum = 0.0_rk; led_hz_acc = 0.0_rk

      ! interior states booked in the sinking step
      n = count(len_trim(ledger_face_states) > 0)
      nopt = count(len_trim(ledger_face_states_opt) > 0)
      led_face_n = n + nopt
      allocate(led_face_name(led_face_n), led_face_idx(led_face_n), led_face_units(led_face_n))
      do i = 1, led_face_n
         opt = i > n
         call pick_name(ledger_face_states, ledger_face_states_opt, i, n, nm)
         led_face_name(i) = nm
         led_face_idx(i) = 0
         led_face_units(i) = 'n/a (structural zero)'
         found = .false.
         do j = 1, size(model%interior_state_variables)
            if (model%interior_state_variables(j)%name == trim(nm)) then
               led_face_idx(i) = j
               led_face_units(i) = integrated_units(model%interior_state_variables(j)%units)
               found = .true.
            end if
         end do
         if (.not. found) then
            if (.not. opt) call fatal('init_ledger', 'ledger_face_states: no interior state '//trim(nm))
            call logmsg('ledger: '//trim(nm)//' is not in the model: structural zero')
         end if
      end do
      if (led_face_n > 0 .and. ledger_face_layer >= nlayer) &
         call fatal('init_ledger', 'ledger_face_layer must be smaller than the number of layer slots')
      allocate(led_face_cum(nbox, led_face_n), led_face_before(nbox, led_face_n))
      led_face_cum = 0.0_rk; led_face_before = 0.0_rk
      if (led_n + led_hz_n + led_face_n > 0) &
         call logmsg('ledger: accepted-stage booking of the listed diagnostics and the sinking-face inventory change is ON')
   end subroutine init_ledger

   function integrated_units(u) result(r)   ! jsasaki 2026-11-28: review r1 #2: units of a ledger series: the rate per day x day, volume rates x m (per area)
      character(len=*), intent(in) :: u
      character(len=128) :: r
      integer :: n, k
      r = trim(u)
      n = len_trim(r)
      if (n >= 2) then
         if (r(n-1:n) == '/d') r = r(1:n-2)
      end if
      k = index(r, '/m^3')
      if (k > 0) r = r(1:k-1)//'/m^2'//r(k+4:)
   end function integrated_units

   subroutine pick_name(names, names_opt, i, n, nm)
      ! the i-th ledger name: the first n from the required list, the rest from the optional list
      character(len=*), intent(in)  :: names(:), names_opt(:)
      integer,          intent(in)  :: i, n
      character(len=*), intent(out) :: nm
      integer :: k, cnt
      nm = ''
      if (i <= n) then
         cnt = 0
         do k = 1, size(names)
            if (len_trim(names(k)) > 0) then
               cnt = cnt + 1
               if (cnt == i) then
                  nm = names(k)
                  return
               end if
            end if
         end do
      else
         cnt = 0
         do k = 1, size(names_opt)
            if (len_trim(names_opt(k)) > 0) then
               cnt = cnt + 1
               if (cnt == i - n) then
                  nm = names_opt(k)
                  return
               end if
            end if
         end do
      end if
   end subroutine pick_name

   subroutine ledger_book_stage(wst)
      ! one stage of an explicit trial: stage-weighted sums of the listed diagnostics (rates per day) per box
      real(rk), intent(in) :: wst
      real(rk), pointer :: pd(:,:), ph(:)
      integer :: i, b
      do i = 1, led_n
         if (led_idx(i) == 0) cycle
         pd => model%get_interior_diagnostic_data(led_idx(i))
         if (.not. associated(pd)) call fatal('ledger_book_stage', 'no data for ledger diagnostic '//trim(led_name(i)))
         do b = 1, nbox
            led_acc(b, i) = led_acc(b, i) + wst*sum(vol(kb(b):nlayer, b)*pd(kb(b):nlayer, b))/area(b)
         end do
      end do
      do i = 1, led_hz_n
         if (led_hz_idx(i) == 0) cycle
         ph => model%get_horizontal_diagnostic_data(led_hz_idx(i))
         if (.not. associated(ph)) call fatal('ledger_book_stage', 'no data for ledger diagnostic '//trim(led_hz_name(i)))
         led_hz_acc(:, i) = led_hz_acc(:, i) + wst*ph(1:nbox)
      end do
   end subroutine ledger_book_stage

   subroutine ledger_face_inventory(inv)
      ! inventory per box area of the listed states below the face (layers counted from the surface: the ledger_face_layer
      ! layers above the face are excluded): sum(thickness x concentration) over the slots kb .. nlayer - ledger_face_layer
      real(rk), intent(out) :: inv(nbox, led_face_n)
      integer :: i, b, k0, k1, k
      inv = 0.0_rk
      do i = 1, led_face_n
         if (led_face_idx(i) == 0) cycle
         do b = 1, nbox
            k0 = kb(b)
            k1 = nlayer - ledger_face_layer
            do k = k0, k1
               inv(b, i) = inv(b, i) + thick(k, b)*cc(cell(k, b), led_face_idx(i))
            end do
         end do
      end do
   end subroutine ledger_face_inventory

   subroutine ledger_face_begin()
      if (led_face_n > 0) call ledger_face_inventory(led_face_before)
   end subroutine ledger_face_begin

   subroutine ledger_face_end()
      real(rk) :: after(nbox, led_face_n)
      if (led_face_n == 0) return
      call ledger_face_inventory(after)
      led_face_cum = led_face_cum + (after - led_face_before)
   end subroutine ledger_face_end
   !<--- jsasaki 2026-11-28

   ! ---------------------------------------------------------------------------------------------------------------
   subroutine initialize_state()
      integer :: b
      call link_state_global()
      do b = 1, nbox
         call model%initialize_interior_state(kb(b), nlayer, b)
      end do
      do b = 1, nbox
         call model%initialize_bottom_state(b)
         call model%initialize_surface_state(b)
      end do
      call store_horizontal(cc)
      call fill_unused(cc)
      ! jsasaki 2026-11-22: review r2 (r1 #6): the weights are computed by the host after validate_initial
   end subroutine

   ! ---------------------------------------------------------------------------------------------------------------
   subroutine link_state_global()
      call link_state(cc)
   end subroutine

   subroutine link_state(c)
      ! interior: FABM points straight into c; bottom/surface: copied to the work arrays at the bottom/surface cell
      real(rk), target, intent(in) :: c(nlayer, nbox, numc)
      integer :: b
      call model%link_all_interior_state_data(c(:, :, 1:n_int))
      do b = 1, nbox
         if (n_bt > 0) bt_work(b, :) = c(kb(b), b, n_int+1:n_int+n_bt)
         if (n_sf > 0) sf_work(b, :) = c(nlayer, b, n_int+n_bt+1:numc)
      end do
      call model%link_all_bottom_state_data(bt_work)
      call model%link_all_surface_state_data(sf_work)
   end subroutine

   subroutine store_horizontal(c)
      ! copy the bottom/surface work arrays back into the state (after FABM initialised or repaired them)
      real(rk), intent(inout) :: c(nlayer, nbox, numc)
      integer :: b
      do b = 1, nbox
         if (n_bt > 0) c(kb(b), b, n_int+1:n_int+n_bt) = bt_work(b, :)
         if (n_sf > 0) c(nlayer, b, n_int+n_bt+1:numc) = sf_work(b, :)
      end do
   end subroutine

   subroutine fill_unused(c)
      real(rk), intent(inout) :: c(nlayer, nbox, numc)
      integer :: b, k
      do b = 1, nbox
         do k = 1, nlayer
            if (k < kb(b)) c(k, b, :) = unused_value
            if (k /= kb(b)) c(k, b, n_int+1:n_int+n_bt) = unused_value
            if (k /= nlayer) c(k, b, n_int+n_bt+1:numc) = unused_value
         end do
      end do
   end subroutine

   ! ---------------------------------------------------------------------------------------------------------------
   subroutine prepare()
      ! update the time scalars and let FABM prepare its inputs (light, column integrals, diagnostics)
      integer :: y, m, d
      real(rk) :: secs
      call model_time_to_calendar(t_model, y, m, d, secs, yearday, days_in_year)
      calendar_year = y
      call model%prepare_inputs(t_model, y, m, d, secs)
   end subroutine

   ! ---------------------------------------------------------------------------------------------------------------
   subroutine get_rhs(first, numc_, ni, c, rhs)
      logical,  intent(in)  :: first
      integer,  intent(in)  :: numc_, ni
      real(rk), intent(in)  :: c(0:ni, 1:numc_)
      real(rk), intent(out) :: rhs(0:ni, 1:numc_)
      call rhs_impl(c, rhs)
   end subroutine

   !---> jsasaki 2026-11-22: review r1 #5 #6 #10: stage-aware right-hand side. Inside an ODE step the k-th
   ! evaluation is the k-th stage of the scheme: FABM gets the stage's true time (zenith angle, schedules), a stage
   ! state other than the first must itself be admissible (else the trial is rejected before FABM is called),
   ! and the interface fluxes of the conserved quantities are integrated with the scheme's own stage weights.
   subroutine rhs_impl(c, rhs)
      real(rk), target, intent(in) :: c(nlayer, nbox, numc)
      real(rk), intent(out) :: rhs(nlayer, nbox, numc)
      real(rk) :: fpel(n_int), fsf(n_sf), fben(n_bt), dy(nlayer, n_int), wst
#ifdef FABM_BOX_MUSE_FLUFF
      real(rk) :: number_before
#endif
      integer :: b, n, k0, q
      logical :: ok
      rhs = 0.0_rk
      n_rhs_evals = n_rhs_evals + 1
      wst = 0.0_rk
      if (in_step) then
         stage = stage + 1
         if (stage > size(stage_offset)) call fatal('rhs_impl', 'more stages than the scheme declares')
         t_model = stage_t0 + stage_offset(stage)*stage_h
         wst = stage_weight(stage)
      end if
      call link_state(c)
      if (in_step .and. stage > 1) then
         ok = linked_state_valid(c)
         if (.not. ok) then
            ! inadmissible stage: do not evaluate FABM on it; the trial is rejected after the solver returns
            stage_bad = .true.
            return
         end if
      end if
      call prepare()
      do b = 1, nbox
         k0 = kb(b)
         n = nlayer - k0 + 1
         fpel = 0.0_rk
         fsf = 0.0_rk
         call model%get_surface_sources(b, fpel, fsf)
         rhs(nlayer, b, 1:n_int) = rhs(nlayer, b, 1:n_int) + fpel/thick(nlayer, b)
         if (n_sf > 0) rhs(nlayer, b, n_int+n_bt+1:numc) = fsf
         if (record_fluxes .and. in_step) then
            do q = 1, ncq
               sflux_acc(b, q) = sflux_acc(b, q) + wst*area(b)*(sum(w_int(q, :)*fpel) + sum(w_sf(q, :)*fsf))
            end do
         end if
         fpel = 0.0_rk
         fben = 0.0_rk
#ifdef FABM_BOX_MUSE_FLUFF
         if (aggregate_count_id>0) number_before=fpel(aggregate_count_id)
#endif
         call model%get_bottom_sources(b, fpel, fben)
#ifdef FABM_BOX_MUSE_FLUFF
         if (aggregate_count_id>0) fben(count_bottom_id)=fben(count_bottom_id)+number_before-fpel(aggregate_count_id)
#endif
         rhs(k0, b, 1:n_int) = rhs(k0, b, 1:n_int) + fpel/thick(k0, b)
         if (n_bt > 0) rhs(k0, b, n_int+1:n_int+n_bt) = fben
         if (record_fluxes .and. in_step) then
            do q = 1, ncq
               bflux_acc(b, q) = bflux_acc(b, q) + wst*area(b)*(sum(w_int(q, :)*fpel) + sum(w_bt(q, :)*fben))
            end do
         end if
         dy(1:n, :) = 0.0_rk
         call model%get_interior_sources(k0, nlayer, b, dy(1:n, :))
         rhs(k0:nlayer, b, 1:n_int) = rhs(k0:nlayer, b, 1:n_int) + dy(1:n, :)
      end do
      call model%finalize_outputs()
      !---> jsasaki 2026-11-22: muse-ersem-box review r3 #5: the booked interior diagnostic of this stage
      if (idiag_book > 0 .and. record_fluxes .and. in_step) then
         block
            real(rk), pointer :: pd(:,:)
            pd => model%get_interior_diagnostic_data(idiag_book)
            do b = 1, nbox
               book_acc(b) = book_acc(b) + wst*book_rate_scale*sum(vol(kb(b):nlayer, b)*pd(kb(b):nlayer, b))
            end do
         end block
      end if
      !<--- jsasaki 2026-11-22
      if (led_n + led_hz_n > 0 .and. record_fluxes .and. in_step) call ledger_book_stage(wst)   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
   end subroutine rhs_impl
   !<--- jsasaki 2026-11-22

   subroutine get_ppdd(first, numc_, ni, c, pp, dd)
      logical,  intent(in)  :: first
      integer,  intent(in)  :: numc_, ni
      real(rk), intent(in)  :: c(0:ni, 1:numc_)
      real(rk), intent(out) :: pp(0:ni, 1:numc_, 1:numc_), dd(0:ni, 1:numc_, 1:numc_)
      call ppdd_impl(c, pp, dd)
   end subroutine

   subroutine ppdd_impl(c, pp, dd)
      ! production/destruction matrices for the Patankar schemes; surface fluxes (which FABM provides only as
      ! rates) enter the diagonal as a pure source (> 0) or a pure sink (< 0)
      real(rk), target, intent(in) :: c(nlayer, nbox, numc)
      real(rk), intent(out) :: pp(nlayer, nbox, numc, numc), dd(nlayer, nbox, numc, numc)
      real(rk) :: fpel(n_int), fsf(n_sf), ppi(nlayer, n_int, n_int), ddi(nlayer, n_int, n_int)
      real(rk) :: ppb(numc, numc), ddb(numc, numc)
      integer :: b, n, k0, j, ks
      pp = 0.0_rk
      n_rhs_evals = n_rhs_evals + 1
      dd = 0.0_rk
      call link_state(c)
      call prepare()
      do b = 1, nbox
         k0 = kb(b)
         n = nlayer - k0 + 1
         fpel = 0.0_rk
         fsf = 0.0_rk
         call model%get_surface_sources(b, fpel, fsf)
         do j = 1, n_int
            if (fpel(j) > 0.0_rk) then
               pp(nlayer, b, j, j) = pp(nlayer, b, j, j) + fpel(j)/thick(nlayer, b)
            else
               dd(nlayer, b, j, j) = dd(nlayer, b, j, j) - fpel(j)/thick(nlayer, b)
            end if
         end do
         do j = 1, n_sf
            ks = n_int + n_bt + j
            if (fsf(j) > 0.0_rk) then
               pp(nlayer, b, ks, ks) = pp(nlayer, b, ks, ks) + fsf(j)
            else
               dd(nlayer, b, ks, ks) = dd(nlayer, b, ks, ks) - fsf(j)
            end if
         end do
         ppb = 0.0_rk
         ddb = 0.0_rk
         call model%get_bottom_sources(b, ppb, ddb, n_int)
         ppb(1:n_int, :) = ppb(1:n_int, :)/thick(k0, b)
         ddb(1:n_int, :) = ddb(1:n_int, :)/thick(k0, b)
         pp(k0, b, :, :) = pp(k0, b, :, :) + ppb
         dd(k0, b, :, :) = dd(k0, b, :, :) + ddb
         ppi(1:n, :, :) = 0.0_rk
         ddi(1:n, :, :) = 0.0_rk
         call model%get_interior_sources(k0, nlayer, b, ppi(1:n, :, :), ddi(1:n, :, :))
         pp(k0:nlayer, b, 1:n_int, 1:n_int) = pp(k0:nlayer, b, 1:n_int, 1:n_int) + ppi(1:n, :, :)
         dd(k0:nlayer, b, 1:n_int, 1:n_int) = dd(k0:nlayer, b, 1:n_int, 1:n_int) + ddi(1:n, :, :)
      end do
      call model%finalize_outputs()
   end subroutine ppdd_impl

   ! ---------------------------------------------------------------------------------------------------------------
   integer function check_finite_used(c)
      ! first non-finite used entry (column index), or 0
      real(rk), intent(in) :: c(nlayer, nbox, numc)
      integer :: b, k, j
      check_finite_used = 0
      do j = 1, numc
         do b = 1, nbox
            do k = kb(b), nlayer
               if (j > n_int .and. j <= n_int + n_bt .and. k /= kb(b)) cycle
               if (j > n_int + n_bt .and. k /= nlayer) cycle
               if (c(k, b, j) /= c(k, b, j) .or. abs(c(k, b, j)) > huge(1.0_rk)) then
                  check_finite_used = j
                  return
               end if
            end do
         end do
      end do
   end function

   logical function state_is_valid()
      ! validity WITHOUT repair; never modifies the state
      ! jsasaki 2026-11-22: review r1 #6: the checks are shared with the stage test (linked_state_valid)
      call link_state_global()
      state_is_valid = linked_state_valid(cc)
      if (.not. state_is_valid) n_invalid = n_invalid + 1
   end function

   logical function linked_state_valid(c)
      ! finiteness of c and FABM's range checks of the state currently linked to FABM (which must be c)
      real(rk), intent(in) :: c(nlayer, nbox, numc)
      logical :: ok
      integer :: b
      linked_state_valid = .false.
      if (check_finite_used(c) /= 0) then
         n_nonfinite = n_nonfinite + 1
         return
      end if
      first_muted_message = ''
      mute_log = .true.
      ok = .true.
      do b = 1, nbox
         call model%check_interior_state(kb(b), nlayer, b, .false., ok)
         if (.not. ok) exit
      end do
      if (ok) then
         do b = 1, nbox
            call model%check_bottom_state(b, .false., ok)
            if (.not. ok) exit
            call model%check_surface_state(b, .false., ok)
            if (.not. ok) exit
         end do
      end if
      mute_log = .false.
      linked_state_valid = ok
   end function

   subroutine repair_now()
      ! clip with FABM's repair, counting the signed mass that the repair created (never silent)
      ! jsasaki 2026-11-22: review r1 #3 #11: only a finite state is repaired; signed amounts kept per box
      real(rk) :: m0(numc), m1(numc), t0(nbox, ncq), t1(nbox, ncq)
      real(rk) :: mb0(nbox, numc), mb1(nbox, numc)   ! jsasaki 2026-11-22: section 11: per-box repair statistics
      logical :: ok
      integer :: b
      if (check_finite_used(cc) /= 0) then
         call report_invalid(cc, 1.0_rk)
         call fatal('repair_now', 'a non-finite state cannot be repaired (it would put Inf/NaN into the budgets): '// &
            trim(state_name(check_finite_used(cc))))
      end if
      call state_mass(cc, m0)
      call state_mass_box(cc, mb0)   ! jsasaki 2026-11-22: section 11
      call compute_totals(cc, t0)
      call link_state_global()
      do b = 1, nbox
         call model%check_interior_state(kb(b), nlayer, b, .true., ok)
         call model%check_bottom_state(b, .true., ok)
         call model%check_surface_state(b, .true., ok)
      end do
      call store_horizontal(cc)
      call state_mass(cc, m1)
      call compute_totals(cc, t1)
      rep_mass = rep_mass + (m1 - m0)
      rep_cq = rep_cq + (t1 - t0)
      !---> jsasaki 2026-11-22: section 11: per box and variable
      call state_mass_box(cc, mb1)
      where (mb1 /= mb0) rep_box_count = rep_box_count + 1
      rep_box_mass = rep_box_mass + (mb1 - mb0)
      !<--- jsasaki 2026-11-22
      n_clip_events = n_clip_events + 1
   end subroutine

   ! ---------------------------------------------------------------------------------------------------------------
   subroutine bio_step(t, dt)
      ! advance the FABM state by dt (s) at model time t; adaptive halving instead of clipping (0-D driver policy)
      real(rk), intent(in) :: t, dt
      integer :: j
      t_model = t
      t_step = t
      if (adaptive) then
         call integrate_step(dt, 0)
      else
         call one_step(t, dt)
         call commit_fluxes(dt)   ! jsasaki 2026-11-22: review r1 #10: accepted trial
         ! jsasaki 2026-11-22: review r1 #3 #6: a non-finite trial or an inadmissible stage is never repaired
         if (stage_bad .or. check_finite_used(cc) /= 0) call fatal('bio_step', 'the step produced a non-finite '// &
            'state or evaluated FABM at an inadmissible stage; set adaptive_dt = .true.')
         if (.not. state_is_valid()) then
            if (.not. repair) call fatal('bio_step', 'state variable values are invalid and repair is not allowed. '// &
               'Set adaptive_dt = .true. to retry the step at dt/2 (keeps the scheme and creates no mass), or '// &
               'repair_state = .true. to clip (the repaired mass is counted and reported).')
            call repair_now()
            if (.not. state_is_valid()) call fatal('bio_step', 'the repaired state is still invalid')
         end if
      end if
      j = check_finite_used(cc)
      if (j /= 0) call fatal('bio_step', 'a state variable became NaN or Inf: '//trim(state_name(j)))
      t_model = t + dt
      call link_state_global()
   end subroutine bio_step

   subroutine one_step(t0, h)
      ! one trial of the ODE scheme from model time t0 over h (stage bookkeeping for rhs_impl)
      ! jsasaki 2026-11-22: review r1 #5 #10: stage times and stage-weighted interface fluxes
      real(rk), intent(in) :: t0, h
      in_step = .true.
      stage = 0
      stage_t0 = t0
      stage_h = h
      stage_bad = .false.
      if (record_fluxes) then
         sflux_acc = 0.0_rk
         bflux_acc = 0.0_rk
         if (idiag_book > 0) book_acc = 0.0_rk   ! jsasaki 2026-11-22: muse-ersem-box review r3 #5
         if (led_n > 0) led_acc = 0.0_rk         ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
         if (led_hz_n > 0) led_hz_acc = 0.0_rk
      end if
      if (len_trim(gate_trace) > 0) call trace_trial(t0, h, 0)   ! jsasaki 2026-11-23: G3 trace, pre-state
      box_step_len = h   ! jsasaki 2026-11-23: sulfur_unification.md 4.2
      call ode_solver(ode, numc, ncell-1, h, cc, get_rhs, get_ppdd)
      box_step_len = 0.0_rk   ! jsasaki 2026-11-23
      if (len_trim(gate_trace) > 0) call trace_trial(t0, h, 1)   ! jsasaki 2026-11-23: G3 trace, post-state
      in_step = .false.
      if (stage /= size(stage_offset) .and. .not. stage_bad) call fatal('one_step', 'unexpected number of stages')
      call fill_unused(cc)
      call link_state_global()
   end subroutine

   !---> jsasaki 2026-11-23: TB-FVCOM box-ersem/docs/sulfur_unification.md G3: test-only trace of every FABM trial:
   ! one line per trial and phase (0 = before, 1 = after): t0, h, phase, then all interior states of the bottom and
   ! surface slots of box 1. A trial whose successor starts from the same time and the same pre-state was rejected.
   subroutine trace_trial(t0, h, phase)
      real(rk), intent(in) :: t0, h
      integer, intent(in) :: phase
      integer :: j, ios
      if (.not. trace_open) then
         trace_open = .true.
         open(newunit=utrace, file=trim(gate_trace), status='new', action='write', iostat=ios)
         if (ios /= 0) call fatal('trace_trial', 'cannot create '//trim(gate_trace))
         write(utrace, '(a)', advance='no') 't0,h,phase'
         do j = 1, n_int
            write(utrace, '(a)', advance='no') ',bot_'//trim(model%interior_state_variables(j)%name)
         end do
         do j = 1, n_int
            write(utrace, '(a)', advance='no') ',sfc_'//trim(model%interior_state_variables(j)%name)
         end do
         write(utrace, '(a)') ''
      end if
      write(utrace, '(es25.17,",",es25.17,",",i1)', advance='no') t0, h, phase
      do j = 1, n_int
         write(utrace, '(",",es25.17)', advance='no') cc(cell(kb(1), 1), j)
      end do
      do j = 1, n_int
         write(utrace, '(",",es25.17)', advance='no') cc(cell(nlayer, 1), j)
      end do
      write(utrace, '(a)') ''
   end subroutine
   !<--- jsasaki 2026-11-23

   subroutine set_scheme(m)
      ! jsasaki 2026-11-22: review r2 #1: scheme and its stage times/weights (switched for the Euler fallback)
      integer, intent(in) :: m
      ode = m
      select case (m)
      case (1)
         stage_offset = (/0.0_rk/)
         stage_weight = (/1.0_rk/)
      case (2)
         stage_offset = (/0.0_rk, 0.5_rk/)
         stage_weight = (/0.0_rk, 1.0_rk/)
      case (3)
         stage_offset = (/0.0_rk, 0.5_rk, 0.5_rk, 1.0_rk/)
         stage_weight = (/1.0_rk/6, 1.0_rk/3, 1.0_rk/3, 1.0_rk/6/)
      case default
         call fatal('set_scheme', 'ode_method must be 1 (Euler), 2 (RK2) or 3 (RK4)')
      end select
   end subroutine

   subroutine commit_fluxes(h)
      ! an accepted trial: add its interface fluxes (stage-weighted rates times h)
      real(rk), intent(in) :: h
      if (record_fluxes) then
         sflux_cq = sflux_cq + h*sflux_acc
         bflux_cq = bflux_cq + h*bflux_acc
         if (idiag_book > 0) book_cum = book_cum + h*book_acc   ! jsasaki 2026-11-22: muse-ersem-box review r3 #5
         !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2: the diagnostics are rates per day; h is in seconds
         if (led_n > 0) led_cum = led_cum + (h/86400.0_rk)*led_acc
         if (led_hz_n > 0) led_hz_cum = led_hz_cum + (h/86400.0_rk)*led_hz_acc
         !<--- jsasaki 2026-11-28
      end if
   end subroutine

   subroutine integrate_step(h, depth0)
      ! Advance by h with the 0-D driver's halving policy, as an adaptive walk instead of a binary recursion: a
      ! rejected sub-step is retried at half its size; an accepted one lets the next sub-step grow back (doubling,
      ! at most to what remains). Only when the size would fall below dt*min_dt_fraction is the step taken and the
      ! state repaired (repair_state), counted with its signed mass, or the run stopped. The recursion of the 0-D
      ! driver re-descended to the minimum size for every sibling half when a sink does not vanish with its own
      ! substrate (2**depth sub-steps per biological step); the walk descends once per occurrence.
      ! jsasaki 2026-11-22: review r1 #3 #6 #10: a trial is rejected when a stage was inadmissible; fluxes are
      ! committed only for accepted trials; a non-finite trial at the floor stops the run instead of being repaired
      real(rk), intent(in) :: h
      integer,  intent(in) :: depth0
      real(rk), allocatable :: c_saved(:,:)
      real(rk) :: done, s
      integer :: depth
      logical :: halved, accepted
      character(len=32) :: hstr

      allocate(c_saved(0:ncell-1, numc))
      done = 0.0_rk
      s = h
      depth = depth0
      halved = .false.
      do while (done < h*(1.0_rk - 1.0e-12_rk))
         s = min(s, h - done)
         c_saved = cc
         call one_step(t_step + done, s)
         accepted = .not. stage_bad
         if (accepted) accepted = state_is_valid()
         if (accepted) then
            call commit_fluxes(s)
            smallest_dt = min(smallest_dt, s)
            max_depth = max(max_depth, depth)
            done = done + s
            if (depth > 0) then
               s = 2.0_rk*s
               depth = depth - 1
            end if
            cycle
         end if
         if (.not. halved) n_substep_events = n_substep_events + 1
         halved = .true.
         if (s*0.5_rk < dt_nominal*min_fraction .or. .not. (s*0.5_rk > 0.0_rk .and. s*0.5_rk < s)) then
            !---> jsasaki 2026-11-22: review r2 #1: at the floor with repair, an RK trial that passed an inadmissible
            ! stage (a pool at its bound with a persistent sink: every RK midpoint is negative) or became non-finite
            ! is retried from the saved state as one Euler step, counted; that trial's fluxes and repair are booked
            if (repair .and. ode > 1 .and. (stage_bad .or. check_finite_used(cc) /= 0)) then
               cc = c_saved
               call link_state_global()
               ode_run = ode
               call set_scheme(1)
               call one_step(t_step + done, s)
               call set_scheme(ode_run)
               n_euler_fallback = n_euler_fallback + 1
            end if
            ! the floor: repair a finite trial without inadmissible stages, or stop
            if (repair .and. .not. stage_bad .and. check_finite_used(cc) == 0) then
               call commit_fluxes(s)
               if (.not. state_is_valid()) call repair_now()
               !<--- jsasaki 2026-11-22
               smallest_dt = min(smallest_dt, s)
               if (.not. state_is_valid()) then
                  call report_invalid(cc, 1.0_rk)
                  call fatal('integrate_step', 'the repaired state is still invalid: '//trim(first_muted_message))
               end if
               done = done + s
               cycle
            end if
            call report_invalid(c_saved, s)
            if (check_finite_used(cc) /= 0) call report_nonfinite_rhs(c_saved)
            write (hstr, '(g0)') s
            call fatal('integrate_step', 'no admissible step exists at dt='//trim(hstr)//' s: halving reached '// &
               'min_dt_fraction and the trial is still invalid, non-finite or passes an inadmissible stage. '// &
               'Latest invalid state: '//trim(first_muted_message))
         end if
         cc = c_saved
         call link_state_global()
         s = 0.5_rk*s
         depth = depth + 1
      end do
      t_model = t_step + h
   end subroutine integrate_step

   subroutine validate_initial()
      ! the initial state (FABM initialisation, yaml values, init_file) must be admissible before anything uses it
      if (.not. state_is_valid()) then
         call report_invalid(cc, 1.0_rk)
         call fatal('validate_initial', 'the initial state is invalid: '//trim(first_muted_message))
      end if
   end subroutine

   subroutine refresh_outputs(t)
      ! diagnostics of the accepted state at time t (the last RHS was evaluated on a trial stage)
      real(rk), intent(in) :: t
      real(rk) :: r(0:ncell-1, numc)
      in_step = .false.
      t_model = t
      call rhs_impl(cc, r)
      n_rhs_evals = n_rhs_evals - 1
      call link_state_global()
   end subroutine

   subroutine report_nonfinite_rhs(c0)
      ! non-finite rates at a finite state: the entries and the environment of their cells
      real(rk), intent(in) :: c0(nlayer, nbox, numc)
      real(rk) :: r(nlayer, nbox, numc)
      integer :: j, b, k, n
      character(len=512) :: line
      if (check_finite_used(c0) /= 0) then
         call logmsg('the state was already non-finite before the step: '//trim(state_name(check_finite_used(c0))))
         return
      end if
      call rhs_impl(c0, r)
      n = 0
      do b = 1, nbox
         do k = kb(b), nlayer
            do j = 1, numc
               if (j > n_int .and. j <= n_int + n_bt .and. k /= kb(b)) cycle
               if (j > n_int + n_bt .and. k /= nlayer) cycle
               if (r(k, b, j) /= r(k, b, j) .or. abs(r(k, b, j)) > huge(1.0_rk)) then
                  n = n + 1
                  if (n <= 12) then
                     write (line, '(a,a,i0,a,i0,a,es12.4,a,6es11.3)') 'non-finite rate of ', trim(state_name(j))//' box ', b, &
                        ' slot ', k, ' value ', c0(k, b, j), ' | T S rho h z p:', temp(k, b), salt(k, b), rho(k, b), &
                        thick(k, b), zdepth(k, b), pres(k, b)
                     call logmsg(trim(line))
                  end if
               end if
            end do
         end do
      end do
      write (line, '(a,i0)') 'non-finite rates in total: ', n
      call logmsg(trim(line))
      call link_state_global()
   end subroutine

   subroutine report_invalid(c0, h)
      ! the entries that left their valid range in the rejected step: value before, after and the implied rate
      real(rk), intent(in) :: c0(nlayer, nbox, numc), h
      real(rk) :: c1(nlayer, nbox, numc), vmin, vmax
      integer :: j, b, k, n
      character(len=256) :: line
      c1 = reshape(cc, (/nlayer, nbox, numc/))
      n = 0
      do j = 1, numc
         if (j <= n_int) then
            vmin = model%interior_state_variables(j)%minimum
            vmax = model%interior_state_variables(j)%maximum
         else if (j <= n_int + n_bt) then
            vmin = model%bottom_state_variables(j - n_int)%minimum
            vmax = model%bottom_state_variables(j - n_int)%maximum
         else
            vmin = model%surface_state_variables(j - n_int - n_bt)%minimum
            vmax = model%surface_state_variables(j - n_int - n_bt)%maximum
         end if
         do b = 1, nbox
            do k = kb(b), nlayer
               if (j > n_int .and. j <= n_int + n_bt .and. k /= kb(b)) cycle
               if (j > n_int + n_bt .and. k /= nlayer) cycle
               if (c1(k, b, j) < vmin .or. c1(k, b, j) /= c1(k, b, j) .or. c1(k, b, j) > vmax) then
                  n = n + 1
                  if (n <= 10) then
                     write (line, '(a,a,i0,a,i0,a,es12.4,a,es12.4,a,es12.4,a)') trim(state_name(j)), ' box ', b, ' slot ', k, ': ', &
                        c0(k, b, j), ' -> ', c1(k, b, j), ' (rate ', (c1(k, b, j) - c0(k, b, j))/h, ' s-1)'
                     call logmsg(trim(line))
                  end if
               end if
            end do
         end do
      end do
   end subroutine

   character(len=64) function state_name(j)
      integer, intent(in) :: j
      if (j <= n_int) then
         state_name = model%interior_state_variables(j)%name
      else if (j <= n_int + n_bt) then
         state_name = model%bottom_state_variables(j - n_int)%name
      else
         state_name = model%surface_state_variables(j - n_int - n_bt)%name
      end if
   end function

   subroutine report_bio_statistics()
      character(len=256) :: line
      integer :: j, b   ! jsasaki 2026-11-22: section 11: b
      write (line, '(a,i0,a,i0,a,es10.3,a)') 'bio step: halved steps = ', n_substep_events, ', deepest halving = ', &
         max_depth, ', smallest dt = ', smallest_dt, ' s'
      call logmsg(trim(line))
      write (line, '(a,i0,a,i0,a,i0)') 'bio step: invalid-state detections = ', n_invalid, ', non-finite = ', &
         n_nonfinite, ', repairs (clipping) = ', n_clip_events
      call logmsg(trim(line))
      ! jsasaki 2026-11-22: review r2 #1: RK trials replaced by an Euler step at the floor
      write (line, '(a,i0)') 'bio step: Euler fallbacks of RK trials at the halving floor = ', n_euler_fallback
      call logmsg(trim(line))
      if (n_clip_events > 0) then
         call logmsg('bio step: WARNING -- the state was repaired; signed mass created by the repairs:')
         do j = 1, numc
            if (rep_mass(j) /= 0.0_rk) then
               write (line, '(4x,a,es14.6)') trim(state_name(j))//' ', rep_mass(j)
               call logmsg(trim(line))
            end if
         end do
         !---> jsasaki 2026-11-22: box-ersem closure section 11: per box (repairs that changed the variable there)
         call logmsg('bio step: repairs per box: variable, box, count, signed mass')
         do j = 1, numc
            do b = 1, nbox
               if (rep_box_count(b, j) > 0) then
                  write (line, '(a,a,1x,i0,1x,i0,es14.6)') 'repair_box ', trim(state_name(j)), b, rep_box_count(b, j), &
                     rep_box_mass(b, j)
                  call logmsg(trim(line))
               end if
            end do
         end do
         !<--- jsasaki 2026-11-22
      end if
      if (len_trim(first_muted_message) > 0) call logmsg('bio step: first invalid state: '//trim(first_muted_message))
   end subroutine

   ! ---------------------------------------------------------------------------------------------------------------
   subroutine compute_weights()
      ! weights of every state variable in every conserved quantity (FABM conserved quantities are weighted sums of
      ! state variables); used for budgets of transported mass. Checked against FABM's own totals for the state.
      real(rk), allocatable, target :: cw(:,:,:), bw(:,:), sw(:,:)
      real(rk), parameter :: pert = 100.0_rk   ! weights are exact for weighted sums; a large step limits round-off
      real(rk) :: ci_save(nlayer, nbox), cb_save(nbox)
      real(rk) :: s(nlayer, ncq), s0(nlayer, ncq), h(ncq), h0(ncq), tfabm(ncq), tw(nbox, ncq), err, scale
      integer :: j, b, k, n
      character(len=256) :: line
      allocate(w_int(ncq, n_int), w_bt(ncq, n_bt), w_sf(ncq, n_sf))
      allocate(cw(nlayer, nbox, n_int), bw(nbox, n_bt), sw(nbox, n_sf))
      ! perturb the actual state by pert per variable (weighted sums are computed in prepare_inputs, so it is
      ! called for every evaluation; a perturbation of a realistic state keeps the models' diagnostics finite)
      call copy_state(cc, cw, bw, sw)
      call model%link_all_interior_state_data(cw)
      call model%link_all_bottom_state_data(bw)
      call model%link_all_surface_state_data(sw)
      n = nlayer - kb(1) + 1
      call prepare()
      call model%get_interior_conserved_quantities(kb(1), nlayer, 1, s0(1:n, :))
      call model%get_horizontal_conserved_quantities(1, h0)
      do j = 1, n_int
         ci_save = cw(:, :, j)
         cw(:, :, j) = cw(:, :, j) + pert
         call prepare()
         call model%get_interior_conserved_quantities(kb(1), nlayer, 1, s(1:n, :))
         w_int(:, j) = (s(n, :) - s0(n, :))/pert
         cw(:, :, j) = ci_save
      end do
      do j = 1, n_bt
         cb_save = bw(:, j)
         bw(:, j) = bw(:, j) + pert
         call prepare()
         call model%get_horizontal_conserved_quantities(1, h)
         w_bt(:, j) = (h - h0)/pert
         bw(:, j) = cb_save
      end do
      do j = 1, n_sf
         cb_save = sw(:, j)
         sw(:, j) = sw(:, j) + pert
         call prepare()
         call model%get_horizontal_conserved_quantities(1, h)
         w_sf(:, j) = (h - h0)/pert
         sw(:, j) = cb_save
      end do
      call link_state_global()
      call prepare()
      ! check: FABM's totals of the actual state against the weights
      tfabm = 0.0_rk
      do b = 1, nbox
         n = nlayer - kb(b) + 1
         call model%get_interior_conserved_quantities(kb(b), nlayer, b, s(1:n, :))
         call model%get_horizontal_conserved_quantities(b, h)
         do k = 1, n
            tfabm = tfabm + vol(kb(b) + k - 1, b)*s(k, :)
         end do
         tfabm = tfabm + area(b)*h
      end do
      call compute_totals(cc, tw)
      call logmsg('Conserved quantities (domain totals at the start; weights checked against FABM):')
      do j = 1, ncq
         scale = max(abs(tfabm(j)), tiny(1.0_rk))
         err = abs(sum(tw(:, j)) - tfabm(j))/scale
         write (line, '(3x,a,es16.8,a,es9.2)') trim(cq_names(j))//' ['//trim(cq_units(j))//' m3]: ', tfabm(j), &
            '  rel. difference of the weighted sum: ', err
         call logmsg(trim(line))
         if (err > 1.0e-10_rk) call logmsg('   WARNING: the conserved quantity is not a linear sum of the states')
      end do
   end subroutine compute_weights

   subroutine copy_state(c, ci, cb, cs)
      real(rk), intent(in)  :: c(nlayer, nbox, numc)
      real(rk), intent(out) :: ci(nlayer, nbox, n_int), cb(nbox, n_bt), cs(nbox, n_sf)
      integer :: b
      ci = c(:, :, 1:n_int)
      do b = 1, nbox
         if (n_bt > 0) cb(b, :) = c(kb(b), b, n_int+1:n_int+n_bt)
         if (n_sf > 0) cs(b, :) = c(nlayer, b, n_int+n_bt+1:numc)
      end do
   end subroutine

   subroutine compute_totals(c, tot)
      ! totals per box of every conserved quantity (interior: concentration * volume; interfaces: * area)
      real(rk), intent(in)  :: c(nlayer, nbox, numc)
      real(rk), intent(out) :: tot(nbox, ncq)
      integer :: b, k, q
      tot = 0.0_rk
      do b = 1, nbox
         do q = 1, ncq
            do k = kb(b), nlayer
               tot(b, q) = tot(b, q) + vol(k, b)*sum(w_int(q, :)*c(k, b, 1:n_int))
            end do
            if (n_bt > 0) tot(b, q) = tot(b, q) + area(b)*sum(w_bt(q, :)*c(kb(b), b, n_int+1:n_int+n_bt))
            if (n_sf > 0) tot(b, q) = tot(b, q) + area(b)*sum(w_sf(q, :)*c(nlayer, b, n_int+n_bt+1:numc))
         end do
      end do
   end subroutine

   ! jsasaki 2026-11-22: box-ersem closure section 11: mass of every state variable per box (as state_mass)
   subroutine state_mass_box(c, m)
      real(rk), intent(in)  :: c(nlayer, nbox, numc)
      real(rk), intent(out) :: m(nbox, numc)
      integer :: b, j
      m = 0.0_rk
      do b = 1, nbox
         do j = 1, n_int
            m(b, j) = sum(vol(kb(b):nlayer, b)*c(kb(b):nlayer, b, j))
         end do
         do j = n_int + 1, n_int + n_bt
            m(b, j) = area(b)*c(kb(b), b, j)
         end do
         do j = n_int + n_bt + 1, numc
            m(b, j) = area(b)*c(nlayer, b, j)
         end do
      end do
   end subroutine

   subroutine state_mass(c, m)
      ! domain mass of every state variable (interior: * volume; bottom/surface: * area)
      real(rk), intent(in)  :: c(nlayer, nbox, numc)
      real(rk), intent(out) :: m(numc)
      integer :: b, j
      m = 0.0_rk
      do b = 1, nbox
         do j = 1, n_int
            m(j) = m(j) + sum(vol(kb(b):nlayer, b)*c(kb(b):nlayer, b, j))
         end do
         do j = n_int + 1, n_int + n_bt
            m(j) = m(j) + area(b)*c(kb(b), b, j)
         end do
         do j = n_int + n_bt + 1, numc
            m(j) = m(j) + area(b)*c(nlayer, b, j)
         end do
      end do
   end subroutine

   ! ---------------------------------------------------------------------------------------------------------------
   subroutine vertical_movement(w)
      ! FABM vertical velocities (m s-1, positive up) of the interior state, slot order; call after prepare()
      real(rk), intent(out) :: w(nlayer, nbox, n_int)
      integer :: b, n
      w = 0.0_rk
      do b = 1, nbox
         n = nlayer - kb(b) + 1
         call model%get_vertical_movement(kb(b), nlayer, b, w(kb(b):nlayer, b, :))
      end do
   end subroutine

   ! ---------------------------------------------------------------------------------------------------------------
   ! MUSE extension points (design 5.4). The benthic model is selected at run time (box_run%benthic_model);
   ! 'none' keeps FABM's own bottom states and never calls benthic_step.
   subroutine benthic_step(dt, t, ok)
      real(rk), intent(in)  :: dt, t
      logical,  intent(out) :: ok
      ok = .true.     ! no-op: the hook a sediment host (MUSE) fills in
   end subroutine

   integer function bottom_slot(b)
      integer, intent(in) :: b
      bottom_slot = kb(b)
   end function

   integer function bottom_cell_index(b)
      integer, intent(in) :: b
      bottom_cell_index = cell(kb(b), b)
   end function

   real(rk) function bottom_cell_thickness(b)
      integer, intent(in) :: b
      bottom_cell_thickness = thick(kb(b), b)
   end function

   real(rk) function bottom_cell_volume(b)
      integer, intent(in) :: b
      bottom_cell_volume = vol(kb(b), b)
   end function

   real(rk) function bed_area(b)
      integer, intent(in) :: b
      bed_area = area(b)
   end function

   integer function interior_index(name)
      character(len=*), intent(in) :: name
      integer :: j
      interior_index = 0
      do j = 1, n_int
         if (model%interior_state_variables(j)%name == name) then
            interior_index = j
            return
         end if
      end do
   end function

   real(rk) function bottom_cell_value(b, j)
      integer, intent(in) :: b, j
      bottom_cell_value = cc(cell(kb(b), b), j)
   end function

   subroutine set_bottom_cell_value(b, j, v)
      integer,  intent(in) :: b, j
      real(rk), intent(in) :: v
      cc(cell(kb(b), b), j) = v
   end subroutine

end module box_fabm
