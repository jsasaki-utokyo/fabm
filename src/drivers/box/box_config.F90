! Box driver for FABM: run configuration (namelist file, default box.nml; first command-line argument overrides).
module box_config

   use box_shared

   implicit none

   public

   integer, parameter :: maxlist = 256

   ! &box_run
   character(len=pathlen) :: operator_file = 'operator.nc'
   character(len=pathlen) :: fabm_yaml = 'fabm.yaml'
   character(len=64)      :: start = ''          ! empty: first operator time
   character(len=64)      :: stop = ''           ! empty: last operator time
   real(rk) :: dt_bio = 600.0_rk                 ! s
   real(rk) :: max_courant = 0.5_rk              ! largest fraction of a cell volume leaving per explicit sub-step (<= 1)
   integer  :: max_substeps = 1048576
   integer  :: ode_method = 1                    ! 1 Euler, 2 RK2, 3 RK4 (jsasaki 2026-11-22: review r1 #2: Patankar refused)
   logical  :: adaptive_dt = .true.              ! halve the biological step on an invalid state (no clipping)
   real(rk) :: min_dt_fraction = 1.0e-6_rk
   logical  :: repair_state = .false.            ! clip only after halving is exhausted; repaired mass is counted
   character(len=16) :: closure = 'net'          ! horizontal: 'net' (per record) | 'twoway'
   character(len=16) :: vertical_closure = 'twoway'
   character(len=pathlen) :: exchange_file = ''  ! optional paired exchange H (variable h_exch)
   character(len=pathlen) :: bc_file = ''        ! optional river/OBC concentrations (NetCDF)
   character(len=pathlen) :: init_file = ''      ! optional initial state (NetCDF, FABM variable names)
   logical  :: transport = .true.                ! water transport on/off (off: closed boxes, FABM only)
   logical  :: sinking = .true.                  ! FABM vertical movement
   character(len=16) :: benthic_model = 'none'   ! MUSE extension point: 'none' = FABM's own bottom states only
   integer  :: benthic_interval = 1              ! call benthic_step every N biological steps
   ! jsasaki 2026-11-22: muse-ersem-box: the MUSE configuration file (&box_muse and MUSE's groups), benthic_model = 'muse'
   character(len=pathlen) :: benthic_config = ''
   !---> jsasaki 2026-11-28: TB-FVCOM box-ersem docs/aggregation_sinking.md 5.2: optional turbulence input of a model that
   ! requests the standard variables box_shear_sqrt_dissipation / box_shear_dissipation (NetCDF of boxtool shear: sqrt_dissipation
   ! and dissipation (rec, box, layer), the operator's record clock); '' = off. A model that requests them without the file (or,
   ! for box_shear_rate, without a &box_env constant) stops the run.
   character(len=pathlen) :: shear_file = ''
   ! jsasaki 2026-12-12: TB-FVCOM box-ersem docs/spring_t57.md 18.11: optional per-box excess bed stress of the settled live
   ! phytoplankton (NetCDF tau_exc_fluff (rec, box), Pa, the operator's record clock and box names), linked as the horizontal
   ! standard variable box_bed_stress_excess (ERSEM phyto_bed, isw_res = 2); '' = off. A model that requests the variable
   ! without the file, or the file without such a model, stops the run.
   character(len=pathlen) :: bed_excess_file = ''
   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2: accepted-stage ledger (all default empty = off, nothing is booked).
   ! ledger_names: interior diagnostics (volume-weighted rate x accepted stage length -> amount per box area); ledger_hz_names:
   ! bottom (horizontal) diagnostics (rate x stage length); ledger_face_states: interior states whose inventory change below
   ! sigma interface ledger_face_layer (layers counted from the surface above the face) is booked in the sinking step.
   ! The *_opt lists may name variables the model does not have (a common ledger schema of runs with and without a
   ! module): they are booked and written as structural zeros. ledger_harvest: cumulative MUSE receiver harvest per box.
   character(len=128) :: ledger_names(maxlist) = '', ledger_names_opt(maxlist) = ''
   character(len=128) :: ledger_hz_names(maxlist) = '', ledger_hz_names_opt(maxlist) = ''
   character(len=128) :: ledger_face_states(maxlist) = '', ledger_face_states_opt(maxlist) = ''
   integer :: ledger_face_layer = 15
   logical :: ledger_harvest = .false.
   !<--- jsasaki 2026-11-28
   logical  :: check_volume = .true.             ! report drift of the integrated volume against the file volume

   ! &box_bc
   character(len=16) :: obc_default = 'zero_gradient'   ! zero_gradient | zero | fail
   character(len=16) :: river_default = 'zero'          ! zero | zero_gradient | fail
   character(len=64) :: obc_names(maxlist) = ''
   real(rk)          :: obc_values(maxlist) = 0.0_rk
   character(len=64) :: river_names(maxlist) = ''
   real(rk)          :: river_values(maxlist) = 0.0_rk

   ! &box_env : constant values for FABM dependencies, by variable name (interior, horizontal or scalar)
   character(len=128) :: env_names(maxlist) = ''
   real(rk)           :: env_values(maxlist) = 0.0_rk

   ! &box_output
   character(len=pathlen) :: output_file = 'box_out.nc'
   real(rk) :: output_interval = 3600.0_rk       ! s, multiple of dt_bio
   character(len=128) :: output_diagnostics(maxlist) = ''   ! names, or 'all'
   logical :: output_budgets = .true.
   ! jsasaki 2026-11-22: box-ersem M5 profile: nf90_sync every output dominated hourly year runs; sync every N
   ! outputs (1 = every output, the previous behaviour; 0 = only when the file is closed)
   integer :: output_sync_every = 1
   ! jsasaki 2026-11-22: box-ersem PFT niche tests (docs/phytoplankton_types.md 11.2): per-box budget CSV of the listed
   ! interior states (default none = off): column inventory and the exclusive per-step increments, per output interval
   character(len=128) :: budget_states(maxlist) = ''
   character(len=pathlen) :: budget_file = 'box_budget.csv'
   ! jsasaki 2026-11-23: TB-FVCOM box-ersem/docs/sulfur_unification.md G3: test-only trace of every FABM trial (time, h,
   ! all interior states of layers 1 and 15 of box 1 before and after); '' = off
   character(len=pathlen) :: gate_trace = ''

   real(rk) :: t_start = 0.0_rk, t_stop = 0.0_rk   ! model time (s since reference)

contains

   subroutine read_config(path)
      character(len=*), intent(in) :: path
      integer :: u, ios
      logical :: exists
      namelist /box_run/ operator_file, fabm_yaml, start, stop, dt_bio, max_courant, max_substeps, ode_method, &
                         adaptive_dt, min_dt_fraction, repair_state, closure, vertical_closure, exchange_file, bc_file, &
                         init_file, transport, sinking, benthic_model, benthic_interval, check_volume, &
                         benthic_config, &   ! jsasaki 2026-11-22: muse-ersem-box
                         shear_file, bed_excess_file, &   ! jsasaki 2026-12-12: spring_t57.md 18.11
                         ledger_names, ledger_names_opt, ledger_hz_names, ledger_hz_names_opt, &
                         ledger_face_states, ledger_face_states_opt, ledger_face_layer, ledger_harvest   ! jsasaki 2026-11-28: aggregation_sinking.md 5.2
      namelist /box_bc/ obc_default, river_default, obc_names, obc_values, river_names, river_values
      namelist /box_env/ env_names, env_values
      ! jsasaki 2026-11-22: box-ersem M5: output_sync_every
      ! jsasaki 2026-11-22: box-ersem PFT niche tests: budget_states, budget_file
      namelist /box_output/ output_file, output_interval, output_diagnostics, output_budgets, output_sync_every, &
                            budget_states, budget_file, &
                            gate_trace   ! jsasaki 2026-11-23: sulfur_unification.md G3

      inquire (file=path, exist=exists)
      if (.not. exists) call fatal('read_config', 'configuration file '//trim(path)//' not found')
      open (newunit=u, file=path, status='old', action='read')
      read (u, nml=box_run, iostat=ios)
      if (ios /= 0) call fatal('read_config', 'error reading namelist box_run in '//trim(path))
      rewind (u)
      read (u, nml=box_bc, iostat=ios)
      if (ios > 0) call fatal('read_config', 'error reading namelist box_bc in '//trim(path))
      rewind (u)
      read (u, nml=box_env, iostat=ios)
      if (ios > 0) call fatal('read_config', 'error reading namelist box_env in '//trim(path))
      rewind (u)
      read (u, nml=box_output, iostat=ios)
      if (ios > 0) call fatal('read_config', 'error reading namelist box_output in '//trim(path))
      close (u)
      ! jsasaki 2026-12-08: portable run directories (TB-FVCOM box-ersem, two machines): a path may start with
      ! $WORK_DIR/ or ${WORK_DIR}/, expanded here from the environment; any other path is used as written
      call expand_work_dir(operator_file)
      call expand_work_dir(fabm_yaml)
      call expand_work_dir(exchange_file)
      call expand_work_dir(bc_file)
      call expand_work_dir(init_file)
      call expand_work_dir(benthic_config)
      call expand_work_dir(shear_file)
      call expand_work_dir(output_file)
      call expand_work_dir(budget_file)
      call expand_work_dir(gate_trace)

      if (dt_bio <= 0.0_rk) call fatal('read_config', 'dt_bio must be positive')
      if (max_courant <= 0.0_rk .or. max_courant > 1.0_rk) call fatal('read_config', 'max_courant must be in (0, 1]')
      if (closure /= 'net' .and. closure /= 'twoway') call fatal('read_config', 'closure must be net or twoway')
      if (vertical_closure /= 'net' .and. vertical_closure /= 'twoway') &
         call fatal('read_config', 'vertical_closure must be net or twoway')
      ! jsasaki 2026-11-22: review r1 #2: Patankar schemes (4-11) are refused: ERSEM supplies no production/destruction
      ! matrices, and FABM's default matrices omit interior and bed reactions (silently wrong results)
      if (ode_method < 1 .or. ode_method > 3) call fatal('read_config', 'ode_method must be 1 (Euler), 2 (RK2) or '// &
         '3 (RK4); the Patankar schemes 4-11 are refused because the FABM models used provide no P/D matrices')
      !---> jsasaki 2026-11-22: muse-ersem-box: 'muse' (MUSE bed, build option FABM_BOX_MUSE) needs benthic_config
#ifdef BOX_MUSE
      if (benthic_model /= 'none' .and. benthic_model /= 'muse') &
         call fatal('read_config', 'benthic_model must be "none" or "muse"')
      if (benthic_model == 'muse' .and. len_trim(benthic_config) == 0) &
         call fatal('read_config', 'benthic_model = "muse" needs benthic_config (the MUSE configuration file)')
#else
      if (benthic_model /= 'none') call fatal('read_config', 'benthic_model: only "none" is implemented in this '// &
         'build ("muse" needs the build option FABM_BOX_MUSE)')
#endif
      !<--- jsasaki 2026-11-22
      if (benthic_interval < 1) call fatal('read_config', 'benthic_interval must be >= 1')
      !---> jsasaki 2026-11-28: aggregation_sinking.md 5.2
      if (ledger_face_layer < 1) call fatal('read_config', 'ledger_face_layer must be >= 1')
      if ((any(len_trim(ledger_names) > 0) .or. any(len_trim(ledger_hz_names) > 0) .or. any(len_trim(ledger_names_opt) > 0) .or. &
           any(len_trim(ledger_hz_names_opt) > 0)) .and. .not. output_budgets) &
         call fatal('read_config', 'the ledger needs output_budgets = .true. (accepted-stage bookkeeping)')
      if ((any(len_trim(ledger_face_states) > 0) .or. any(len_trim(ledger_face_states_opt) > 0)) .and. .not. sinking) &
         call fatal('read_config', 'ledger_face_states needs sinking = .true.')
      !<--- jsasaki 2026-11-28
      ! jsasaki 2026-11-22: box-ersem M5: output_sync_every
      if (output_sync_every < 0) call fatal('read_config', 'output_sync_every must be >= 0')
      if (output_interval < dt_bio) call fatal('read_config', 'output_interval must be >= dt_bio')
      if (abs(output_interval/dt_bio - nint(output_interval/dt_bio)) > 1.0e-9_rk) &
         call fatal('read_config', 'output_interval must be a multiple of dt_bio')
   end subroutine

   ! jsasaki 2026-12-08: replace a leading $WORK_DIR/ or ${WORK_DIR}/ by the environment variable WORK_DIR; stop when it
   ! is not set or the expanded path does not fit
   subroutine expand_work_dir(path)
      character(len=pathlen), intent(inout) :: path
      character(len=pathlen) :: root
      integer :: n, status, skip
      if (index(path, '$WORK_DIR/') == 1) then
         skip = len('$WORK_DIR')
      else if (index(path, '${WORK_DIR}/') == 1) then
         skip = len('${WORK_DIR}')
      else
         return
      end if
      call get_environment_variable('WORK_DIR', root, length=n, status=status)
      if (status /= 0 .or. n == 0) call fatal('read_config', trim(path)//': WORK_DIR is not set (or too long)')
      if (n + len_trim(path) - skip > pathlen) call fatal('read_config', trim(path)//': expanded path too long')
      path = root(1:n)//path(skip + 1:)
   end subroutine

end module box_config
