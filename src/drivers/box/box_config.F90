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
                         benthic_config   ! jsasaki 2026-11-22: muse-ersem-box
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
      ! jsasaki 2026-11-22: box-ersem M5: output_sync_every
      if (output_sync_every < 0) call fatal('read_config', 'output_sync_every must be >= 0')
      if (output_interval < dt_bio) call fatal('read_config', 'output_interval must be >= dt_bio')
      if (abs(output_interval/dt_bio - nint(output_interval/dt_bio)) > 1.0e-9_rk) &
         call fatal('read_config', 'output_interval must be a multiple of dt_bio')
   end subroutine

end module box_config
