#!/usr/bin/env python3
"""Check the outputs of the transport test cases written by make_cases.py and run by run_tests.sh.

Usage: check_cases.py OUTDIR      (prints one line per check and a final PASS/FAIL; exit status 1 on failure)
"""
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

FAILS = []


def report(name, value, tol, ok=None):
    if ok is None:
        ok = value <= tol
    print(f"{'PASS' if ok else 'FAIL'}  {name:58s} {value:12.4e}  (tolerance {tol:.1e})")
    if not ok:
        FAILS.append(name)


def load(path):
    with Dataset(path) as nc:
        d = {v: np.ma.filled(nc[v][:].astype(float), np.nan) for v in nc.variables}
    return d


def mass(d, name):
    v = d["volume"]
    c = d[name]
    return np.nansum(v * c, axis=(1, 2))


def file_volume(op, times):
    with Dataset(op) as nc:
        t = nc["time"][:]
        vol = nc["volume"][:].astype(float)
        kbot = nc["kbot"][:]
    idx = [int(np.argmin(abs(t - x))) for x in times]
    vf = vol[idx]
    for b, k in enumerate(kbot):
        vf[:, b, k:] = np.nan
    return vf, np.allclose(t[idx], times)


def main(out):
    out = Path(out)
    # ---------------------------------------------------------------- closed and positivity
    for case, op in (("closed3x4_twoway", "closed3x4.nc"), ("closed3x4_net", "closed3x4.nc"),
                     ("positivity", "positivity.nc")):
        d = load(out / f"{case}_out.nc")
        m = mass(d, "tr1_c")
        report(f"{case}: tracer mass, max relative change", np.max(abs(m / m[0] - 1)), 1e-13)
        report(f"{case}: uniform tracer, max |c - 1|", np.nanmax(abs(d["tr2_c"] - 1)), 1e-13)
        report(f"{case}: min concentration (must be >= 0)", -min(np.nanmin(d["tr1_c"]), 0.0), 0.0)
        vf, same = file_volume(out / op, d["time"])
        if same:
            report(f"{case}: volume vs file volume, max relative diff", np.nanmax(abs(d["volume"] / vf - 1)), 1e-12)
    # ---------------------------------------------------------------- open uniform + budget
    for clo in ("twoway", "net"):
        case = f"open_uniform_{clo}"
        d = load(out / f"{case}_out.nc")
        report(f"{case}: uniform tracer with inflows at 1, max |c - 1|", np.nanmax(abs(d["tr2_c"] - 1)), 1e-13)
        report(f"{case}: zero tracer with inflows at 0, max |c|", np.nanmax(abs(d["tr1_c"])), 0.0)
        tot = [k[:-6] for k in d if k.endswith("_total_total")]
        for q in tot:
            if not q.startswith("tr2"):
                continue
            bnd = d[q + "_river"] + d[q + "_obc_in"] - d[q + "_obc_out"] + d[q + "_pe"]
            res = (d[q + "_total"] - d[q + "_total"][0]) - bnd
            scale = max(abs(d[q + "_total"][0]), np.max(abs(bnd)))
            report(f"{case}: budget of {q}, max |dTotal - boundary| / total", np.max(abs(res)) / scale, 1e-13)
            print(f"      {q}: river {d[q + '_river'][-1]:.6e}  obc_in {d[q + '_obc_in'][-1]:.6e}  "
                  f"obc_out {d[q + '_obc_out'][-1]:.6e}  total0 {d[q + '_total'][0]:.6e}")
        vf, same = file_volume(out / "open_uniform.nc", d["time"])
        if same:
            report(f"{case}: volume vs file volume, max relative diff", np.nanmax(abs(d["volume"] / vf - 1)), 1e-12)
    # ---------------------------------------------------------------- two-box direction
    dn = load(out / "twobox_net_out.nc")
    dt2 = load(out / "twobox_twoway_out.nc")
    report("twobox_net: net flow A->B, tracer in B never reaches A (max c_A)", np.max(dn["tr1_c"][:, 0, 0]), 0.0)
    a_tw = np.max(dt2["tr1_c"][:, 0, 0])
    report("twobox_twoway: two-way exchange carries tracer into A (c_A > 0)", a_tw, 0.0, ok=a_tw > 0)
    for nm, d in (("twobox_net", dn), ("twobox_twoway", dt2)):
        m = mass(d, "tr1_c")
        report(f"{nm}: tracer mass, max relative change", np.max(abs(m / m[0] - 1)), 1e-14)
    # ---------------------------------------------------------------- column diffusion (implicit Euler, exact)
    d = load(out / "column_diff_out.nc")
    N, dz, Kz, dt = 20, 1.0, 1.0e-3, 600.0
    zc = (np.arange(N) + 0.5) * dz
    mode = np.cos(np.pi * zc / (N * dz))
    amp = (d["tr1_c"][:, 0, :] - 1.0) @ mode / (mode @ mode)
    lam = 4 * Kz / dz**2 * np.sin(np.pi / (2 * N)) ** 2
    n = np.round((d["time"] - d["time"][0]) / dt)
    ref = (1 + lam * dt) ** (-n)
    report("column_diff: cosine-mode amplitude vs (1+lambda dt)^-n, max rel err", np.max(abs(amp / ref - 1)), 1e-12)
    cont = np.exp(-Kz * (np.pi / (N * dz)) ** 2 * (d["time"] - d["time"][0]))
    print(f"      column_diff: continuum decay exp(-K k^2 t) at the end {cont[-1]:.6f}, discrete {ref[-1]:.6f}, "
          f"driver {amp[-1]:.6f}")
    # ---------------------------------------------------------------- column advection (replica of the scheme)
    d = load(out / "column_adv_out.nc")
    N, A, dz, Q, dt = 10, 1.0e6, 2.0, 50.0, 600.0
    V = A * dz
    c = np.zeros(N)                     # slot order: index 0 = bottom
    res = []
    for it in range(1, len(d["time"])):
        mp = V * c
        mp[0] += dt * Q * 1.0           # OBC inflow into the bottom layer
        mp[-1] -= dt * Q * c[-1]        # OBC outflow through the surface layer
        cn = np.zeros(N)
        for k in range(N):
            diag = V + (dt * Q if k < N - 1 else 0.0)
            cn[k] = (mp[k] + (dt * Q * cn[k - 1] if k > 0 else 0.0)) / diag
        c = cn
        res.append(np.max(abs(d["tr1_c"][it, 0, ::-1] - c)))
    report("column_adv: driver vs replica of the scheme, max |diff|", max(res), 1e-13)
    print(f"      column_adv: bottom/surface concentration at the end {d['tr1_c'][-1, 0, -1]:.6f} / "
          f"{d['tr1_c'][-1, 0, 0]:.6f}")
    # ---------------------------------------------------------------- sinking (implicit upwind, zero bed flux)
    d = load(out / "sinking_out.nc")
    m = mass(d, "tr1_c")
    report("sinking: tracer mass, max relative change", np.max(abs(m / m[0] - 1)), 1e-14)
    N, h, w, dt = 10, 1.0, 5.0 / 86400.0, 600.0
    c = np.ones(N)
    res = []
    nsteps = int(round((d["time"][1] - d["time"][0]) / dt))
    for it in range(1, len(d["time"])):
        for _ in range(nsteps):
            cn = np.zeros(N)
            cn[N - 1] = h * c[N - 1] / (h + dt * w)
            for k in range(N - 2, -1, -1):
                diag = h + (dt * w if k > 0 else 0.0)
                cn[k] = (h * c[k] + dt * w * cn[k + 1]) / diag
            c = cn
        res.append(np.max(abs(d["tr1_c"][it, 0, ::-1] - c)))
    report("sinking: driver vs replica of implicit upwind, max |diff|", max(res), 1e-13)
    print(f"      sinking: bottom/surface concentration at the end {d['tr1_c'][-1, 0, -1]:.6f} / {d['tr1_c'][-1, 0, 0]:.6f}")

    print("ALL PASS" if not FAILS else f"FAILED: {len(FAILS)} check(s): " + "; ".join(FAILS))
    return 0 if not FAILS else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "."))
