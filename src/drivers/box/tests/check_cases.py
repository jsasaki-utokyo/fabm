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


def wet_cell_defects(path):
    """number of wet cells that are not finite plus dry cells that are not the fill value (3-D variables)"""
    n = 0
    with Dataset(path) as nc:
        kbot = nc["kbot"][:]
        nl = nc.dimensions["layer"].size
        wet = np.arange(nl)[None, :] < kbot[:, None]          # (box, layer)
        for v in nc.variables.values():
            if v.dimensions != ("time", "box", "layer"):
                continue
            v.set_auto_mask(False)
            a = v[:].astype(float)
            n += int(np.sum(~np.isfinite(a[:, wet])))
            n += int(np.sum(a[:, wet] == -1.0e30))   # review r2 #3: a fill value in a wet cell is a defect
            n += int(np.sum(a[:, ~wet] != -1.0e30))
    return float(n)


def log_volume(path):
    """(max relative drift, number of boundaries) from the driver log"""
    for line in Path(path).read_text().splitlines():
        if line.startswith("volume: max"):
            w = line.split()
            return float(w[w.index("=") + 1]), int(w[w.index("over") + 1])
    return float("inf"), -1


def relax_ref(t, x0, lam, target, dt, ode, rec=3600.0):
    """dx/dt = lam (T - x) by the scheme from x0 over [0, t]; steps of dt split at record boundaries; T = target(r)
    constant within record r (review r2 #3)"""
    x, s = x0, 0.0
    while s < t - 1e-9:
        e = min(t, (np.floor(s / dt + 1e-9) + 1) * dt, (np.floor(s / rec + 1e-9) + 1) * rec)
        y = lam * (e - s)
        g = {1: 1 - y, 2: 1 - y + y**2 / 2, 3: 1 - y + y**2 / 2 - y**3 / 6 + y**4 / 24}[ode]
        tr = target(int(np.floor(s / rec + 1e-9)))
        x = tr + (x - tr) * g
        s = e
    return x


def zenith_deg(yday, lon, lat):
    """ERSEM zenith_angle.F90 (d85513a) for a day of year (review r3 #2)"""
    iday = int(yday) + 1
    h = (yday + 1 - iday) * 24.0
    th0 = np.pi * iday / 182.5
    th02, th03 = 2 * th0, 3 * th0
    sundec = (0.006918 - 0.399912 * np.cos(th0) + 0.070257 * np.sin(th0) - 0.006758 * np.cos(th02)
              + 0.000907 * np.sin(th02) - 0.002697 * np.cos(th03) + 0.001480 * np.sin(th03))
    d2r = np.pi / 180.0
    za = ((h - 12.0) * 15.0 + lon) * d2r
    za = np.sin(lat * d2r) * np.sin(sundec) + np.cos(lat * d2r) * np.cos(sundec) * np.cos(za)
    return np.arccos(max(0.0, za)) / d2r


def stage_quadrature(t, f, dt, ode, rec=3600.0):
    """integral of f over [0, t] as the scheme evaluates it: one step per piece (steps of dt split at record
    boundaries), Euler f(s), midpoint RK2 f(s + h/2), classical RK4 (f(s) + 4 f(s + h/2) + f(s + h))/6"""
    q, s = 0.0, 0.0
    while s < t - 1e-9:
        e = min(t, (np.floor(s / dt + 1e-9) + 1) * dt, (np.floor(s / rec + 1e-9) + 1) * rec)
        h = e - s
        q += h * {1: f(s), 2: f(s + h / 2), 3: (f(s) + 4 * f(s + h / 2) + f(e)) / 6}[ode]
        s = e
    return q


def log_count(path, key):
    for line in Path(path).read_text().splitlines():
        if key in line:
            return int(line.split("=")[-1])
    return -1


def decay_factor(t, lam, dt, ode, rec=3600.0):
    """amplification of dc/dt = -lam c over [0, t] by the scheme, steps of dt split at record boundaries"""
    f, s = 1.0, 0.0
    while s < t - 1e-9:
        e = min(t, (np.floor(s / dt + 1e-9) + 1) * dt, (np.floor(s / rec + 1e-9) + 1) * rec)
        x = lam * (e - s)
        f *= (1 - x) if ode == 1 else (1 - x + x**2 / 2 - x**3 / 6 + x**4 / 24)
        s = e
    return f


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
        report(f"{case}: output times are record boundaries", 0.0, 0.0, ok=same)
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
        report(f"{case}: output times are record boundaries", 0.0, 0.0, ok=same)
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

    # ================================================================ review r1 #13, r2 #3 #4 (2026-11-22): coupling
    for case in ("closed3x4_twoway", "positivity", "open_uniform_net", "epoch73", "fixture_ode1", "fixture_ode2",
                 "fixture_ode3", "repair_ode1", "repair_ode2", "repair_ode3", "bc_ramp"):
        report(f"{case}: wet cells finite and not fill, dry cells fill (all 3-D variables)",
               wet_cell_defects(out / f"{case}_out.nc"), 0.0)
    # per-box transport budgets reconciled independently: inventory change during transport = external terms +
    # the signed internal link transfers accumulated by the solver (review r2 #4)
    for case, qs in (("closed3x4_twoway", ("tr1_total", "tr2_total")), ("open_uniform_net", ("tr2_total",)),
                     ("open_uniform_twoway", ("tr2_total",)), ("epoch73", ("tr1_total", "tr2_total")),
                     ("fixture_ode3", ("a_total", "s_total", "bf_total", "prey_total"))):
        d = load(out / f"{case}_out.nc")
        for q in qs:
            ext = sum(d[f"{q}_box_{k}"] for k in ("river", "obc_in", "pe", "vcorr", "exchange")) - d[f"{q}_box_obc_out"]
            res = d[f"{q}_box_transport_change"] - ext
            scale = np.max(abs(d[f"{q}_box_total"]))
            report(f"{case}: per-box {q}: transport change = river + OBC + P-E + vcorr + internal exchange",
                   np.max(abs(res)) / scale, 1e-12)
            report(f"{case}: internal exchange of {q} sums to zero over the boxes",
                   np.max(abs(d[f"{q}_box_exchange"].sum(axis=1))) / scale, 1e-13)
            if q in ("tr1_total", "s_total"):   # non-uniform tracers (a uniform one under balanced flows moves nothing)
                report(f"{case}: internal exchange of {q} is exercised", 0.0, 0.0,
                       ok=np.max(abs(d[f"{q}_box_exchange"])) > 1e-6 * scale)
    # epoch 1858 with 73 s steps, a partial final step and operator volume corrections
    d = load(out / "epoch73_out.nc")
    report("epoch73: uniform tracer, max |c - 1| (volume corrections at the cell concentration)",
           np.nanmax(abs(d["tr2_c"] - 1)), 1e-13)
    m = mass(d, "tr1_c")
    vc = d["tr1_total_vcorr"]
    report("epoch73: tracer mass change - volume-correction term, relative", abs((m[-1] - m[0]) - vc[-1]) / m[0], 1e-13)
    report("epoch73: volume-correction term is exercised (|vcorr| / mass)", abs(vc[-1]) / m[0], 0.0,
           ok=abs(vc[-1]) / m[0] > 1e-8)
    drift, nchk = log_volume(out / "epoch73.log")
    report("epoch73: driver vs file volume at every record boundary (log)", drift, 1e-12)
    report("epoch73: number of record boundaries checked (49 expected, incl. the final one)", abs(nchk - 49), 0)
    report("epoch73: output times: 2367 x 73 s, then the exact stop after a 9 s partial step",
           abs(d["time"][-2] - d["time"][0] - 2367 * 73.0) + abs(d["time"][-1] - d["time"][0] - 48 * 3600.0), 0.0)
    vf, same = file_volume(out / "epoch73.nc", d["time"][-1:])
    report("epoch73: volume at the exact stop equals the file volume", np.nanmax(abs(d["volume"][-1:] / vf - 1)), 1e-12)
    # two-column fixture with analytic sources (Euler, RK2, RK4); time-dependent input; state-dependent bed flux
    t0 = 5084553600.0   # FIXT_T0 of make_cases.py (2020-01-01 00:00 UTC)
    for ode in (1, 2, 3):
        case = f"fixture_ode{ode}"
        d = load(out / f"{case}_out.nc")
        tt = d["time"] - t0
        report(f"{case}: output times: multiples of 730 s and the exact stop 21600 s",
               np.max(abs(tt[:-1] - 730.0 * np.arange(len(tt) - 1))) + abs(tt[-1] - 21600.0), 0.0)
        a = d["a_c"]
        report(f"{case}: relaxed tracer stays uniform through transport", np.nanmax(np.nanmax(a, axis=(1, 2)) -
               np.nanmin(a, axis=(1, 2))), 1e-13)
        ref = np.array([relax_ref(x, 2.0, 1.0e-4, lambda r: 0.0, 73.0, ode) for x in tt])
        report(f"{case}: relaxed tracer vs exact scheme amplification over the record pieces",
               np.max(abs(np.nanmax(a, axis=(1, 2)) / ref - 1)), 1e-12)
        x = d["x_c"]
        ref = np.array([relax_ref(s, 10.0, 2.0e-4, lambda r: 10.0 + 2.0 * r, 73.0, ode) for s in tt])
        report(f"{case}: tracer relaxed to the record temperature (time-dependent input) vs the exact scheme",
               np.max(abs(np.nanmax(x, axis=(1, 2)) / ref - 1)) + np.nanmax(np.nanmax(x, axis=(1, 2)) -
               np.nanmin(x, axis=(1, 2))), 1e-12)
        # review r3 #2: surface flux 1e-3 x ERSEM zenith angle (varies within a record), at the stage times
        A = 4.0e6
        fz = lambda s: 1.0e-3 * zenith_deg(s / 86400.0, 139.8, 35.5)
        qz = np.array([A * stage_quadrature(x, fz, 73.0, ode) for x in tt])
        mz = mass(d, "z_c")
        report(f"{case}: zenith-angle flux: mass vs the scheme's quadrature at the stage times",
               np.max(abs(mz - qz)) / qz[-1], 1e-10)
        report(f"{case}: zenith-angle flux: surface budget term vs the same quadrature",
               np.max(abs(d["z_total_surface_flux"] - qz)) / qz[-1], 1e-10)
        if ode > 1:
            qe = np.array([A * stage_quadrature(x, fz, 73.0, 1) for x in tt])
            report(f"{case}: a frozen stage clock (Euler quadrature) would differ detectably",
                   np.max(abs(qe - qz)) / qz[-1], 0.0, ok=np.max(abs(qe - qz)) / qz[-1] > 1e-7)
        A = 4.0e6
        ms = mass(d, "s_c")
        report(f"{case}: surface flux: mass - (M0 + F A t), relative", np.max(abs(ms - (ms[0] + 1e-3 * A * tt)) / ms), 1e-12)
        report(f"{case}: surface-flux budget term vs F A t", np.max(abs(d["s_total_surface_flux"] - 1e-3 * A * tt)) /
               (1e-3 * A * tt[-1]), 1e-12)
        mb = mass(d, "bf_c")
        report(f"{case}: bottom flux: mass - (M0 + Fb A t), relative", np.max(abs(mb - (mb[0] + 2e-3 * A * tt)) / mb), 1e-12)
        report(f"{case}: bottom-flux budget term vs Fb A t", np.max(abs(d["bf_total_bottom_flux"] - 2e-3 * A * tt)) /
               (2e-3 * A * tt[-1]), 1e-12)
        # state-dependent bed flux (predator grazing on prey): its stage-weighted budget term must equal the change
        pt = d["prey_total_total"]
        report(f"{case}: state-dependent bed flux: prey change = stage-weighted bottom term",
               np.max(abs((pt - pt[0]) - d["prey_total_bottom_flux"])) / abs(pt[-1] - pt[0]), 1e-10)
        pb = d["prey_total_box_total"] - d["prey_total_box_total"][0]
        pr = d["prey_total_box_bottom_flux"] + d["prey_total_box_transport_change"]
        report(f"{case}: per box: prey change = bottom term + transport change", np.max(abs(pb - pr)) / abs(pt[-1] - pt[0]),
               1e-10)
        tot = mass(d, "prey_c") + mass(d, "waste_c") + (d["pred_bm"] * d["area"][None, :]).sum(axis=1)
        report(f"{case}: predator: pelagic prey + waste + bed biomass conserved", np.max(abs(tot / tot[0] - 1)), 1e-12)
        report(f"{case}: predator moved prey into the bed (bed biomass grew)", 0.0, 0.0,
               ok=d["pred_bm"][-1].sum() > 1.1 * d["pred_bm"][0].sum() and mass(d, "prey_c")[-1] < mass(d, "prey_c")[0])
    for ode in (1, 2, 3):
        case = f"repair_ode{ode}"
        d = load(out / f"{case}_out.nc")
        rr = d["r_total_total"] - d["r_total_total"][0] - d["r_total_surface_flux"] - d["r_total_repair"]
        report(f"{case}: clipped tracer: dTotal - surface - repair, relative to |surface|",
               np.max(abs(rr)) / abs(d["r_total_surface_flux"][-1]), 1e-10)
        report(f"{case}: repairs happened and are counted positive", 0.0, 0.0, ok=d["r_total_repair"][-1] > 0)
        report(f"{case}: concentrations stay >= 0", -min(np.nanmin(d["r_c"]), 0.0), 0.0)
        nfb = log_count(out / f"{case}.log", "Euler fallbacks")
        report(f"{case}: Euler fallbacks at the floor (RK only) = {nfb}", 0.0, 0.0, ok=(nfb > 0) == (ode > 1))
    # time-averaged boundary concentration
    d = load(out / "bc_ramp_out.nc")
    Q = 100.0
    i1 = int(np.argmin(abs(d["time"] - 3600.0)))
    i2 = int(np.argmin(abs(d["time"] - 7200.0)))
    report("bc_ramp: OBC inflow mass over a 0->1 ramp = 0.5 Q T", abs(d["tr1_total_obc_in"][i1] / (0.5 * Q * 3600) - 1),
           1e-12)
    report("bc_ramp: then 1 Q T in the second record", abs(d["tr1_total_obc_in"][i2] / (1.5 * Q * 3600) - 1), 1e-12)

    # ERSEM (optional): closed 10-box operator, 1 day, Euler and RK4 (repair on; RK falls back to Euler at the floor)
    for ode in (1, 3):
        pe = out / "ersem" / f"ersem10_ode{ode}_out.nc"
        if not pe.exists():
            continue
        report(f"ersem ode{ode}: wet cells finite and not fill, dry cells fill", wet_cell_defects(pe), 0.0)
        d = load(pe)
        report(f"ersem ode{ode}: ran to the stop (1 day)", abs(d["time"][-1] - d["time"][0] - 86400.0), 0.0)
        # review r3 #3: oxygen stays non-negative (repairs clip to the bound; nothing below it is ever accepted)
        report(f"ersem ode{ode}: pelagic O2 >= 0 in wet cells", -min(np.nanmin(d["O2_o"]), 0.0), 0.0)
        report(f"ersem ode{ode}: benthic O2 (G2_o) >= 0", -min(np.nanmin(d["G2_o"]), 0.0), 0.0)
        for q in ("total_phosphorus", "total_silicate"):
            t = d[q + "_total"]
            report(f"ersem ode{ode}: {q} (incl. bed) conserved, relative", np.max(abs(t / t[0] - 1)), 1e-12)
        t = d["total_carbon_total"]
        r = (t - t[0]) - d["total_carbon_surface_flux"] - d["total_carbon_repair"]
        report(f"ersem ode{ode}: carbon change - air-sea flux - repair, relative to the total", np.max(abs(r)) / t[0],
               1e-12)
        for q in ("total_nitrogen", "total_phosphorus", "total_carbon", "total_silicate"):
            fin = all(np.all(np.isfinite(d[q + "_" + k])) for k in ("bio_change", "surface_flux", "bottom_flux", "repair"))
            report(f"ersem ode{ode}: {q} budget terms finite", 0.0, 0.0, ok=fin)
        print(f"      ersem ode{ode}: N change {d['total_nitrogen_total'][-1] - d['total_nitrogen_total'][0]:.6e}, "
              f"of which repair {d['total_nitrogen_repair'][-1]:.6e}; Euler fallbacks "
              f"{log_count(out / 'ersem' / f'ersem10_ode{ode}.log', 'Euler fallbacks')}")

    print("ALL PASS" if not FAILS else f"FAILED: {len(FAILS)} check(s): " + "; ".join(FAILS))
    return 0 if not FAILS else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "."))
