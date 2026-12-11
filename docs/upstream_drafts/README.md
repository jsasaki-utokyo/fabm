# Drafts for fabm-model/fabm (not submitted)

Owner decision 2026-12-12: drafts only; nothing is sent upstream until the owner says so. Each draft is a patch
against upstream `fabm-model/fabm` master `2926fb6a` (2026-11-16) and the text for the pull request or issue. When a
draft is submitted (or dropped), remove it here. Test evidence: TB-FVCOM is not involved; the test jobs live in
`scratch/upstream_compat/` (job 7811835) and `scratch/drafts/` (job 7811858), git-ignored.

Background: the fork `jsasaki-utokyo/fabm` changes no FABM core file. Its only necessary content is the box-network
host `src/drivers/box` (box-ersem). Built against unmodified upstream master, that host gives bit-identical results
to the fork on all its transport tests and a 10-box ERSEM run (job 7811835), and the FVCOM host library and the 0-D
driver build with ERSEM. PR 4 would let the box host live outside the FABM tree, so the fork can become a plain
mirror of upstream.

## PR 1 -- 0-D driver: first ODE stage uses the previous step's forcing (`pr1.patch`)

Title: `0d: refresh the cached derivative after updating the forcing`

In `time_loop`, `get_rhs(first=.true.)` returns `current_rhs`, which was computed at the end of the previous step,
i.e. with the previous step's environment (`update_environment(itime-1)`, `update_light`). After
`update_environment(itime)`/`update_light()` the first stage of every solver therefore uses lagged forcing (for
Euler, the whole step does). The patch re-evaluates `current_rhs` after the inputs are updated. The existing
evaluation after the step is kept, because it also produces the diagnostics written by `do_output`. Cost: one extra
right-hand-side evaluation per step. With time-varying forcing (e.g. `env_nns_annual.dat`) the results change by the
size of the lag effect; with constant forcing they are unchanged.

(Our fork's 0-D driver also refreshes the cache after each accepted adaptive sub-step; that belongs to PR 5.)

Tested (job 7811858, gotm NPZD test case, `env_nns_annual.dat`, RK4, dt 1800 s, one year): the state variables
change by at most 0.04-0.08 % of their range (mean 0.001-0.01 %), the production rates by at most 0.14 %; total
nitrogen is conserved exactly as before; the environment is unchanged.

## PR 2 -- 0-D driver: integer division by zero for runs of fewer than 10 steps (`pr2.patch`)

Title: `0d: progress divisor at least 1`

`progress = (MaxN-MinN+1)/10` is zero when the run has fewer than 10 steps, and `mod(itime, progress)` then divides by
zero. The patch uses `max(1, ...)`. Tested (job 7811858): upstream stops with `forrtl: severe (71): integer divide
by zero` on a 4-step run of the NPZD test case; with the patch it runs.

## Issue 3 -- NaN state values pass `check_interior_state` (and bottom/surface)

Title: `check_*_state: NaN values are reported as valid`

`check_interior_state` (and the bottom/surface variants) test `value < minimum .or. value > maximum`. Both comparisons
are false for NaN, so a state that has become NaN is reported valid, and with `repair=.true.` the clipping
`max(minimum, min(maximum, value))` is processor dependent for NaN. Hosts therefore continue (and write NaN) without
any message. Proposal: test `.not. (value >= minimum .and. value <= maximum)` so that NaN counts as invalid, and never
repair a NaN (report it instead). This changes behaviour for hosts that currently run on with NaN, hence an issue
first. Our 0-D driver works around it with a separate non-finite check after every step.

## PR 4 -- hosts outside the FABM source tree (`pr4.patch`)

Title: `cmake: allow a host to provide its fabm_driver.h from outside src/drivers (FABM_HOST_DIR)`

The host header `fabm_driver.h` is taken from `src/drivers/${FABM_HOST}` (three places in `src/CMakeLists.txt`), so a
new host must be added to the FABM tree even when it lives in its own repository and already uses
`FABM_FORCED_HOST` + `add_subdirectory`. The patch introduces `FABM_HOST_DIR` (default
`src/drivers/${FABM_HOST}`, so nothing changes for existing hosts) and checks that it contains `fabm_driver.h`. A host
project sets, before `add_subdirectory(<fabm> fabm)`:

    set(FABM_FORCED_HOST box)
    set(FABM_HOST_DIR "${PROJECT_SOURCE_DIR}")

Tested (job 7811858): the box host, built out of tree against patched upstream, passes all 143 checks of its test
suite and its 16 outputs (incl. a 10-box ERSEM run) are bit-identical to the in-tree fork build.

## PR 5 (optional, later) -- 0-D driver: retry a step at dt/2 instead of clipping

Our fork's 0-D driver retries an invalid step at half the time step (down to `min_dt_fraction`) before clipping, and
reports how often it sub-stepped and clipped. Upstream it would have to be an option that is OFF by default
(`adaptive_dt = .false.`), because it changes results. Not drafted yet; ask the maintainers first whether they want it.

## Not for upstream

- `src/drivers/box` itself: tied to the MUSE sediment engine and to this project; keep it in its own repository once
  PR 4 is accepted.
- `akvaplan/tracer` `c_initial`: redundant with the `initialization:` section of fabm.yaml, but kept in the fork while
  TB-FVCOM `box-ersem/closure/m5d.py` writes it (58e5ea51).
- `cmake_minimum_required(VERSION 3.22)` in `src/drivers/0d/CMakeLists.txt`: not needed.
- tracked PDFs and the site build scripts: not FABM content. The 31 PDFs (printed FABM wiki pages and source
  listings, all regenerable) were untracked in c7526cfc; `*.pdf` is ignored. A pull of c7526cfc on another machine
  deletes them from that working tree; the GENKAI copies stay in `$WORK_DIR/Github/fabm/doc/` (untracked).
