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

1. **Transport** (`box_transport.F90`), split at record boundaries (every biological step is split at record
   boundaries, so transport, sinking and FABM each use the forcing of their record; river/OBC concentrations are
   averaged over each sub-step), flows piecewise constant per record:
   explicit donor-cell horizontal fluxes on `q_ab`/`q_ba` (closure `net` per record or `twoway`), optional
   paired exchange `H_IJ (C_J − C_I)`, rivers × river concentration, P−E as fresh water, OBC inflow ×
   prescribed external concentration and outflow × box concentration; then per column an implicit
   solve of upwind vertical advection (`w_up`, `w_down`, closure selectable) and diffusion (`kcond`).
   Volumes are integrated from the same flows, including the optional operator corrections `q_wctol` (bed WCTOL,
   into the bottom layer) and `q_handover` (D−DTFA), which move water at the cell's own concentration. The number of sub-steps starts from `max_courant` and is
   doubled until every sub-step has a non-negative explicit diagonal (`V − dt·outflow ≥ 0`) and positive
   volumes, so positivity is guaranteed and mass is conserved to round-off.
2. **Sinking**: FABM vertical velocities, implicit upwind, zero flux through the surface and the bed (ERSEM
   deposits in its own bottom routine).
3. **FABM**: `prepare_inputs` (light inside ERSEM), surface, bottom (into the bottom cell / thickness) and
   interior sources; ODE scheme from GOTM's template (`ode_method` 1 Euler, 2 RK2, 3 RK4; FABM gets each
   stage's true time, and a stage state that is not admissible rejects the trial). The Patankar schemes (4–11)
   are refused at start-up: ERSEM provides no production/destruction matrices and FABM's defaults would omit
   interior and bed reactions. FABM's rates
   are per second and are integrated with `dt` in seconds; the host never applies a per-day scale.
   Validity policy of the 0-D driver: with `adaptive_dt` an invalid or non-finite state is rejected and
   the step retried at dt/2 (recursively, down to `min_dt_fraction`); clipping (`repair_state`) happens
   only after halving is exhausted, and the signed mass it creates is counted and reported.
4. **Benthic hook** (MUSE extension point): `benthic_model = 'none'` (default; FABM's own bottom states).
   `box_fabm` exposes the bottom-cell accessors (`bottom_slot`, `bottom_cell_thickness`,
   `bottom_cell_volume`, `bed_area`, `interior_index`, `bottom_cell_value`, `set_bottom_cell_value`) and a
   no-op `benthic_step(dt, t, ok)` called every `benthic_interval` steps when a benthic model is selected.
   `benthic_model = 'muse'` (build option `FABM_BOX_MUSE`, 2026-11-22; TB-FVCOM `box-ersem/docs/muse_ersem_box.md`):
   the MUSE multilayer bed under every box, one MPI rank per bed column (`mpiexec -n nbox+1`; rank 0 is this
   driver, `box_muse.F90`; ranks 1..nbox run MUSE's engine, `box_muse_server.F90`). `benthic_config` names the
   MUSE configuration file (`&box_muse`: mapped bottom-water variables, deposition receivers, budget elements; plus
   MUSE's own groups). Every bed step harvests the receivers, lets MUSE solve bed + bottom water implicitly over the
   hook interval and writes the water back; per step the mapped water change is reconciled with MUSE's exchange
   ledger and every mapped conserved quantity (host + bed) is checked to stay constant; the log ends with the domain
   budget including the bed. MUSE sources come from `MUSE_SOURCE_DIR` (default `$WORK_DIR/Github/muse/src`).
5. **Budgets** per box and for the domain for every FABM conserved quantity (interior × volume + bed and
   surface × area): cumulative river, OBC in/out, P−E, operator volume corrections, transport change, sinking
   change, FABM-step change, surface and bottom net sources (stage-weighted rates of accepted steps) and signed
   repairs (only finite states are repaired).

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

### MUSE particulate classes

Use an MPI Fortran compiler and `-DFABM_BOX_MUSE=ON -DMUSE_GCLASS=ON` for both
`fabm_box` and `box_muse_replay`. GCLASS defaults to OFF. Add `-DMUSE_DOM_CNP=ON`
for the extended dissolved maps. G2 is solid and can appear in `dep_species` and
`res_species` only. An OFF server reports `unknown MUSE species OMm` for a G2 target.

For one-to-one class receivers use the explicit mappings in `ersem/doc/pom_gclass.nml`.
For a legacy Q6 receiver the smoke test replaces its C, N and P targets with the
fresh phytodetritus fractions from `ersem/doc/pom_gclass.md`. For carbon in slot 1,

```fortran
 dep_species(1:4,1) = 'OMf', 'OMm', 'OMs', 'OMr'
 dep_fraction(1:4,1) = 0.65, 0.20, 0.10, 0.05
```

Apply the same fractions to ONf/ONm/ONs/ONr and OPf/OPm/OPs/OPr. Keep the
existing unit conversions. A recording contains the harvest before splitting,
so identity replay needs the same namelist and pool order. The engine migrates
older checkpoints. A GCLASS hold file can have 50 or 53 fields, and with DOM_CNP
also 56 or 59. Only G3 and G4 are held, allowing G2 to evolve.

On OCTOPUS, submit `qsub src/drivers/box/tests/muse_gclass.qsub` from the FABM
root. The job prints its fresh scratch directory. It compares the OFF build
against the `t64d` binaries and a fresh 2019 `t58m1g` run, builds both ON variants,
checks a 30-day C/N/P balance for all 20 columns and replays box 014.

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
 output_file = 'box_out.nc', output_interval = 3600., output_diagnostics = 'all', output_budgets = .true.,
 output_sync_every = 1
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

Results (GENKAI, ifx 2025.1, 2026-11-22):

* transport tests: all pass; mass residuals 1e-15 to 2e-14 relative, uniform tracers stay uniform to
  5e-15, driver volume equals the file volume to 1e-14 (job 7644461);
* ERSEM d85513a, closed 10-box × 30-slot operator (270 cells), 30 days, Euler, `dt_bio` 600 s,
  `fabm_P53_A4` with `h_supply` 0.01 on the benthic dissolved columns and Q10 temperature responses
  (TB-FVCOM `box-ersem/config/fabm_P53_A4_hsupply_q10.yaml`): P and Si (incl. benthic pools) conserved to
  4e-15 and 7e-18 relative; C closes to the air–sea flux to 2e-15; N falls by 2.1e9 mmol (0.24 %) through
  interior processes (pelagic denitrification; the bed's net N source is 6e-3 mmol); the FABM step costs
  **3.1 µs per cell and right-hand-side evaluation**. The sealed boxes drive O2 and benthic O2 to zero
  with sinks that do not vanish, so ~16 clips per step were needed (36 evaluations per step,
  112 µs per cell-step); the clipping created 4.6e7 mmol N (5e-5 of the total) and is reported.

Known model-side findings from these runs (ERSEM, not the driver): `K_H2S` (benthic H2S column) draws H2S
from water that holds none unless `h_supply` > 0; with `iswTemp: 2` the polynomial CTMI of P6 (Tmin 10, Topt
26, Tmax 32) has a third root at 16.4 °C and non-finite P6 rates appeared at 16.4 and 17.6 °C
(`primary_producer.F90:481` divides by the gross rate).

Practical setting: with `repair_state` the halving floor `min_dt_fraction` should be coarse (e.g. 1/16);
a floor of 1e-4 made every persistent zero-state sink descend 13 levels per occurrence.

I/O cost (box-ersem Milestone 5, 2026-11-22): boxtool writes the operator deflated in chunks of ~4400 records,
and with NetCDF's default 1 MB chunk cache every record read decompressed whole chunks again (~0.3 s per
record: 95 % of a year run, and most of the "transport" time of the 30-day ERSEM run). The operator and
exchange files are now opened with a 256 MB chunk cache per variable: a 10-day transport-only run on the
2020 25 h operator went from 66.5 s to 2.0 s with bit-identical output. `&box_output output_sync_every = N`
syncs the output file every N outputs (default 1, as before; 0 = only at the end): 2.0 s → 0.8 s more.
