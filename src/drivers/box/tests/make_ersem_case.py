#!/usr/bin/env python3
"""Synthetic 10-box operator (5 along x 2 across, 30 layer slots, variable bottom layer) for the ERSEM run of the box
driver: closed (no OBC, no rivers, no P-E), so totals of N, P, Si (and C up to air-sea exchange) must be conserved.

Usage: make_ersem_case.py OUTDIR FABM_YAML [DAYS] [ODE_METHOD]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_cases import REC, write_operator  # noqa: E402


def main(out, yaml, days=30, ode=1, min_dt_fraction=1.0e-4):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(10)
    nx, ny, nlayer = 5, 2, 30
    nbox = nx * ny
    depth = np.array([[12.0, 6.0], [18.0, 8.0], [22.0, 10.0], [26.0, 12.0], [30.0, 15.0]])   # (x, y)
    kbot = []
    area = np.full(nbox, 4.0e7)
    vol0 = np.zeros((nbox, nlayer))
    for ix in range(nx):
        for iy in range(ny):
            b = ix * ny + iy
            # boxes keep all 30 sigma layers except the shallow ones, which merge to fewer (variable kbot)
            kb = 30 if depth[ix, iy] >= 12.0 else 20
            kbot.append(kb)
            vol0[b, :kb] = area[b] * depth[ix, iy] / kb
    links = []
    for ix in range(nx):
        for iy in range(ny):
            b = ix * ny + iy + 1
            nbrs = []
            if ix + 1 < nx:
                nbrs.append((ix + 1) * ny + iy + 1)
            if iy + 1 < ny:
                nbrs.append(ix * ny + iy + 2)
            for c in nbrs:
                for l in range(1, min(kbot[b - 1], kbot[c - 1]) + 1):
                    links.append((b, l, c, l))
    nrec = int(days * 24)
    nl = len(links)
    tt = np.arange(nrec) * REC
    tide = np.abs(np.sin(2 * np.pi * tt / (12.42 * 3600.0)))
    qab = np.zeros((nrec, nl)); qba = np.zeros((nrec, nl))
    for li, (a, la, b, lb) in enumerate(links):
        vref = min(vol0[a - 1, la - 1], vol0[b - 1, lb - 1])
        e = 0.05 * vref * (0.5 + tide) * rng.uniform(0.5, 1.5)
        n = 0.002 * vref * rng.uniform(-1, 1, nrec)
        qab[:, li] = e + np.maximum(n, 0)
        qba[:, li] = e + np.maximum(-n, 0)
    wup = np.zeros((nrec, nbox, nlayer + 1)); wdn = np.zeros_like(wup); kc = np.zeros_like(wup)
    for b in range(nbox):
        for i in range(1, kbot[b]):
            vref = vol0[b, i]
            wup[:, b, i] = 0.02 * vref * (0.5 + tide)
            wdn[:, b, i] = 0.02 * vref * (0.5 + tide)
            # conductance: Kz = 1e-4 m2 s-1 at mid-depth, weaker below the "pycnocline" (layer 8)
            dz = vol0[b, i] / area[b]
            kz = 1.0e-4 if i < 8 else 2.0e-5
            kc[:, b, i] = area[b] * kz / dz * REC
    hours = tt / 3600.0
    swr = np.maximum(0.0, np.sin(2 * np.pi * (hours % 24 - 6) / 24)) * 700.0
    temp = np.zeros((nrec, nbox, nlayer)); salt = np.zeros_like(temp)
    for b in range(nbox):
        for l in range(nlayer):
            temp[:, b, l] = 20.0 - 4.0 * l / nlayer
            salt[:, b, l] = 30.0 + 3.0 * l / nlayer
    write_operator(out / "ersem10.nc", area, kbot, links, qab, qba, wup, wdn, kc, np.zeros((nrec, 0, nlayer)), [],
                   np.zeros((nrec, nbox)), vol0, nrec, temp=temp, salt=salt)
    # swrad with a diurnal cycle
    from netCDF4 import Dataset
    with Dataset(out / "ersem10.nc", "a") as nc:
        nc["swrad"][:] = np.repeat(swr[:, None], nbox, axis=1)
        nc["rho"][:] = 1000.0 + 0.78 * salt - 0.15 * (temp - 10.0)
    stop = f"2020-01-{1 + days:02d} 00:00:00" if days < 31 else ""
    (out / f"ersem10_ode{ode}.nml").write_text(f"""&box_run
 operator_file = 'ersem10.nc'
 fabm_yaml = '{yaml}'
 start = '2020-01-01 00:00:00'
 stop = '{stop}'
 dt_bio = 600.0
 ode_method = {ode}
 adaptive_dt = .true.
 min_dt_fraction = {min_dt_fraction}
 repair_state = .true.     ! clip only after halving to dt*min_dt_fraction is exhausted; signed mass reported
 closure = 'twoway'
/
&box_bc
/
&box_env
/
&box_output
 output_file = 'ersem10_ode{ode}_out.nc'
 output_interval = 86400.0
 output_diagnostics = 'light_EIR', 'light_parEIR'
/
""")
    print("ERSEM case written to", out, "links", nl, "cells", sum(kbot))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 30,
         int(sys.argv[4]) if len(sys.argv) > 4 else 1,
         float(sys.argv[5]) if len(sys.argv) > 5 else 1.0e-4)
