# FABM box driver (`src/drivers/box`)

A FABM host that runs biogeochemistry (ERSEM, or any FABM model) in a network of box-layers driven by a
*box operator*: box-to-box volume flows, vertical flows, vertical conductances, rivers, P−E, open-boundary
flows and the environment, recorded from an FVCOM run and aggregated by `boxtool`
(TB-FVCOM `box-ersem/`; design: `box-ersem/docs/design.md` §5; input contract:
`box-ersem/docs/box_operator_format.md`, version 1).

## Domain and FABM layout

* FABM domain `(nlayer, nbox)`; depth is dimension 1 and the vectorised dimension, so each FABM call
  works on one box column (`fabm_driver.h`).
* Vertical order bottom → surface (as GOTM and MUSE): slot `nlayer` is the surface of every box; the
  bottom slot of box *b* is `nlayer + 1 − kbot(b)` (`kbot` counted from the surface in the operator).
  The bottom index varies per box (`_FABM_BOTTOM_INDEX_ -1`, `set_bottom_index`); no mask.
* Output and all inputs use the operator's order (layer 1 = surface).

## Time step (per biological step `dt_bio`, seconds)

1. **Transport** (`box_transport.F90`), split at record boundaries, flows piecewise constant per record:
   explicit donor-cell horizontal fluxes on `q_ab`/`q_ba` (closure `net` per record or `twoway`), optional
   paired exchange `H_IJ (C_J − C_I)`, rivers × river concentration, P−E as fresh water, OBC inflow ×
   prescribed external concentration and outflow × box concentration; then per column an implicit
   solve of upwind vertical advection (`w_up`, `w_down`, closure selectable) and diffusion (`kcond`).
   Volumes are integrated from the same flows. The number of sub-steps starts from `max_courant` and is
   doubled until every sub-step has a non-negative explicit diagonal (`V − dt·outflow ≥ 0`) and positive
   volumes, so positivity is guaranteed and mass is conserved to round-off.
2. **Sinking**: FABM vertical velocities, implicit upwind, zero flux through the surface and the bed (ERSEM
   deposits in its own bottom routine).
3. **FABM**: `prepare_inputs` (light inside ERSEM), surface, bottom (into the bottom cell / thickness) and
   interior sources; ODE scheme from GOTM's template (`ode_method` 1 Euler, 2 RK2, 3 RK4, 4–11 Patankar
   family; Patankar uses production/destruction matrices, surface fluxes enter the diagonal). FABM's rates
   are per second and are integrated with `dt` in seconds; the host never applies a per-day scale.
   Validity policy of the 0-D driver: with `adaptive_dt` an invalid or non-finite state is rejected and
   the step retried at dt/2 (recursively, down to `min_dt_fraction`); clipping (`repair_state`) happens
   only after halving is exhausted, and the signed mass it creates is counted and reported.
4. **Benthic hook** (MUSE extension point): `benthic_model = 'none'` (default; FABM's own bottom states).
   `box_fabm` exposes the bottom-cell accessors (`bottom_slot`, `bottom_cell_thickness`,
   `bottom_cell_volume`, `bed_area`, `interior_index`, `bottom_cell_value`, `set_bottom_cell_value`) and a
   no-op `benthic_step(dt, t, ok)` called every `benthic_interval` steps when a benthic model is selected.
5. **Budgets** per box and for the domain for every FABM conserved quantity (interior × volume + bed and
   surface × area), with cumulative river, OBC in/out, P−E, transport change, sinking change, FABM-step
   change, surface and bottom net sources (first-stage rates, exact for Euler) and repairs.

Environment linked to FABM: `temperature`, `practical_salinity`, `density`, `cell_thickness`
(= volume/area), `depth`, `pressure`, `surface_downwelling_shortwave_flux`, `wind_speed`,
`bottom_stress`, `surface_air_pressure`, `surface_temperature`, `latitude`, `longitude`, `bottom_depth`,
day of year, days in year, calendar year (`prepare_inputs` gets the date). Any other dependency can be
given a constant by name in `&box_env`.

## Build

```bash
# GENKAI: module load intel/2025.1.3 impi/2021.15 netcdf/4.9.2 netcdf-fortran/4.6.1 hdf5/1.14.4
cmake -S $WORK_DIR/Github/fabm/src/drivers/box -B <build dir> -DCMAKE_Fortran_COMPILER=ifx \
      -DCMAKE_BUILD_TYPE=Release -DFABM_INSTITUTES="ersem;bb" -DFABM_ERSEM_BASE=$WORK_DIR/Github/ersem
cmake --build <build dir> -j 16
```

Needs `$WORK_DIR` (sources under `$WORK_DIR/Github`) and GOTM's ODE template
(`GOTM_BASE`, default `$WORK_DIR/Github/gotm/code`; no GOTM library is linked). NetCDF-Fortran is taken
from `NETCDF_FORTRAN_INC`/`NETCDF_FORTRAN_LIB` or `nf-config`. The run-time library path of the build
environment is recorded in the binary (rpath), because batch jobs need not inherit `LD_LIBRARY_PATH`.

## Run

```bash
fabm_box box.nml
```

`box.nml` (all keys with defaults are in `box_config.F90`):

```fortran
&box_run
 operator_file = 'operator.nc', fabm_yaml = 'fabm.yaml',
 start = '2020-01-01 00:00:00', stop = '2020-01-31 00:00:00',   ! empty = operator period
 dt_bio = 600., max_courant = 0.5, ode_method = 1, adaptive_dt = .true., repair_state = .false.,
 closure = 'net', vertical_closure = 'twoway', exchange_file = '', bc_file = '', init_file = '',
 transport = .true., sinking = .true., benthic_model = 'none', benthic_interval = 1
/
&box_bc
 obc_default = 'zero_gradient', river_default = 'zero',
 obc_names = 'N3_n', obc_values = 10.0, river_names = 'N3_n', river_values = 100.0
/
&box_env
 env_names = 'mole_fraction_of_carbon_dioxide_in_air', env_values = 410.
/
&box_output
 output_file = 'box_out.nc', output_interval = 3600., output_diagnostics = 'all', output_budgets = .true.
/
```

Optional inputs: `exchange_file` with `h_exch(link)` [m³ s⁻¹] or `h_exch(rec, link)` [m³ per record];
`bc_file` with `<name>_obc` () | (bc_time) | (bc_time, link) and `<name>_river` () | (bc_time) |
(bc_time, river), `bc_time` in `seconds since <date>`; `init_file` with interior states `(box, layer)`
and bed/surface states `(box)` by FABM name.

## Tests (`tests/`)

`run_tests.sh BINARY OUTDIR PYTHON` writes synthetic operators (`make_cases.py`), runs every case and checks
them (`check_cases.py`): closed 3-box × 4-layer system with variable bottom (mass to round-off, uniform tracer
stays uniform, both closures), open system with every inflow at 1 (stays 1; budget closes), two-box exchange
direction (net vs two-way), one-column implicit diffusion against the exact discrete decay of the cosine mode,
one-column through-flow advection and sinking against replicas of the schemes, positivity under flows of ~20
volumes per record (sub-stepping). `make_ersem_case.py` builds a closed 10-box × 30-slot operator for an
ERSEM run (conservation of N, P, Si, C including benthic pools; cost per cell-step).
