#!/usr/bin/env python3
"""Synthetic box operators (format v1, TB-FVCOM box-ersem/docs/box_operator_format.md) and run configurations for
the transport tests of the FABM box driver.

Usage: make_cases.py OUTDIR

Every operator integrates its volumes from its own flows, so vol_resid = 0 and the driver's volume must reproduce
the file volume to round-off. Cases (see tests/README in ../README.md):
  closed3x4        3 boxes x 4 layer slots, kbot = 4,3,2, random two-way flows, no OBC/rivers: mass to round-off,
                   a uniform tracer stays uniform (closures twoway and net)
  open_uniform     as closed3x4 plus OBC links and rivers; every inflow carries 1 -> c = 1 stays 1; budget closes
  twobox_net       two boxes, one layer, q_ab > q_ba: tracer in B never reaches A with the net closure
  column_diff      one column of 20 layers, constant conductance: cosine mode decays by (1 + lambda dt)^-n
  column_adv       one column of 10 layers, upward through-flow from a bottom OBC inflow to a surface OBC outflow
  positivity       closed3x4 with flows of ~20 volumes per record: sub-stepping keeps c >= 0, mass to round-off
  sinking          one column, bb/passive settling at 5 m/d: mass unchanged, tracer accumulates in the bottom cell
"""
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

REF = "seconds since 2020-01-01 00:00:00"
REC = 3600.0


def write_operator(path, area, kbot, links, qab, qba, wup, wdn, kc, qriv, river_box, qpe, vol0, nrec,
                   temp=15.0, salt=30.0):
    """links: list of (box_a, layer_a, box_b, layer_b), 1-based, box_b = 0 for OBC.
    qab/qba (nrec, nlink), wup/wdn/kc (nrec, nbox, nlayer+1), qriv (nrec, nriver, nlayer), qpe (nrec, nbox),
    vol0 (nbox, nlayer); all flows are integrals over a record (m3)."""
    nbox, nlayer = vol0.shape
    nlink = len(links)
    nriver = len(river_box)
    vol = np.zeros((nrec + 1, nbox, nlayer))
    vol[0] = vol0
    for r in range(nrec):
        dv = np.zeros((nbox, nlayer))
        for li, (a, la, b, lb) in enumerate(links):
            net = qab[r, li] - qba[r, li]
            dv[a - 1, la - 1] -= net
            if b > 0:
                dv[b - 1, lb - 1] += net
        for bx in range(nbox):
            for i in range(1, nlayer):          # 0-based iface i lies between layers i-1 (above) and i (below)
                dv[bx, i] -= wup[r, bx, i] - wdn[r, bx, i]
                dv[bx, i - 1] += wup[r, bx, i] - wdn[r, bx, i]
        for ri in range(nriver):
            dv[river_box[ri] - 1, :] += qriv[r, ri, :]
        dv[:, 0] += qpe[r, :]
        vol[r + 1] = vol[r] + dv
    for bx in range(nbox):
        vol[:, bx, kbot[bx]:] = 0.0
        if np.any(vol[:, bx, :kbot[bx]] <= 0):
            raise RuntimeError(f"{path}: non-positive volume in box {bx + 1}")

    with Dataset(path, "w", format="NETCDF4") as nc:
        nc.createDimension("box", nbox)
        nc.createDimension("layer", nlayer)
        nc.createDimension("iface", nlayer + 1)
        nc.createDimension("link", nlink)
        nc.createDimension("river", nriver)
        nc.createDimension("time", nrec + 1)
        nc.createDimension("rec", nrec)
        nc.createDimension("two", 2)
        nc.createDimension("strlen", 16)
        v = nc.createVariable("area", "f8", ("box",)); v[:] = area
        v = nc.createVariable("kbot", "i4", ("box",)); v[:] = kbot
        ls = np.zeros((nbox, nlayer, 2), dtype=np.int32)
        for bx in range(nbox):
            for l in range(nlayer):
                ls[bx, l] = (l + 1, l + 1)
        v = nc.createVariable("layer_sigma", "i4", ("box", "layer", "two")); v[:] = ls
        v = nc.createVariable("lon", "f8", ("box",)); v[:] = 139.8
        v = nc.createVariable("lat", "f8", ("box",)); v[:] = 35.5
        v = nc.createVariable("depth_mean", "f8", ("box",)); v[:] = (vol0.sum(axis=1) / area)
        lk = np.array(links, dtype=np.int32).reshape(nlink, 4)
        for i, name in enumerate(["link_box_a", "link_layer_a", "link_box_b", "link_layer_b"]):
            v = nc.createVariable(name, "i4", ("link",)); v[:] = lk[:, i]
        v = nc.createVariable("river_box", "i4", ("river",)); v[:] = np.array(river_box, dtype=np.int32)
        v = nc.createVariable("river_name", "S1", ("river", "strlen"))
        for ri in range(nriver):
            s = f"river{ri + 1}".ljust(16)
            v[ri, :] = np.array(list(s), dtype="S1")
        t = nc.createVariable("time", "f8", ("time",)); t.units = REF; t[:] = np.arange(nrec + 1) * REC
        v = nc.createVariable("volume", "f8", ("time", "box", "layer")); v[:] = vol
        v = nc.createVariable("q_ab", "f8", ("rec", "link")); v[:] = qab
        v = nc.createVariable("q_ba", "f8", ("rec", "link")); v[:] = qba
        v = nc.createVariable("w_up", "f8", ("rec", "box", "iface")); v[:] = wup
        v = nc.createVariable("w_down", "f8", ("rec", "box", "iface")); v[:] = wdn
        v = nc.createVariable("kcond", "f8", ("rec", "box", "iface")); v[:] = kc
        v = nc.createVariable("q_river", "f8", ("rec", "river", "layer")); v[:] = qriv
        v = nc.createVariable("q_pe", "f8", ("rec", "box")); v[:] = qpe
        for name, val in (("temp", temp), ("salt", salt), ("rho", 1022.0)):
            v = nc.createVariable(name, "f8", ("rec", "box", "layer")); v[:] = val
        for name, val in (("swrad", 200.0), ("wind", 5.0), ("taub", 0.05), ("tair", 15.0), ("pair", 101325.0)):
            v = nc.createVariable(name, "f8", ("rec", "box")); v[:] = val
        v = nc.createVariable("vol_resid", "f8", ("rec", "box", "layer")); v[:] = 0.0
        nc.fvcom_commit = "synthetic"
        nc.ledger_file = "none"
        nc.partition_file = "none"
        nc.closure_note = "synthetic test operator (fabm/src/drivers/box/tests/make_cases.py)"
        nc.boxtool_version = "none"
        nc.created = "make_cases.py"
    return vol


def write_init(path, fields, nbox, nlayer):
    with Dataset(path, "w") as nc:
        nc.createDimension("box", nbox)
        nc.createDimension("layer", nlayer)
        for name, arr in fields.items():
            v = nc.createVariable(name, "f8", ("box", "layer"))
            v[:] = arr


def nml(case, operator, yaml, extra_run="", bc="", output_interval=3600.0, stop="", extra_out=""):
    s = f"""&box_run
 operator_file = '{operator}'
 fabm_yaml = '{yaml}'
 dt_bio = 600.0
 {extra_run}
/
&box_bc
 {bc}
/
&box_env
/
&box_output
 output_file = '{case}_out.nc'
 output_interval = {output_interval}
 {extra_out}
/
"""
    return s


YAML2 = """instances:
  tr1:
    model: bb/passive
    parameters:
      conserved: true
    initialization:
      c: 0.0
  tr2:
    model: bb/passive
    parameters:
      conserved: true
    initialization:
      c: 1.0
"""

YAML_SINK = """instances:
  tr1:
    model: bb/passive
    parameters:
      conserved: true
      vertical_velocity: -5.0
    initialization:
      c: 1.0
"""


def links3(nlayer, kbot):
    lk = []
    for a, b in ((1, 2), (2, 3), (1, 3)):
        for l in range(1, nlayer + 1):
            if l <= kbot[a - 1] and l <= kbot[b - 1]:
                lk.append((a, l, b, l))
    lk.append((1, 2, 2, 1))   # one cross-layer link
    return lk


def random_flows(rng, nrec, links, nbox, nlayer, kbot, vol0, scale, net_scale):
    nl = len(links)
    qab = np.zeros((nrec, nl)); qba = np.zeros((nrec, nl))
    for li, (a, la, b, lb) in enumerate(links):
        vref = vol0[a - 1, la - 1]
        e = rng.uniform(0.2, 1.0, nrec) * scale * vref
        n = rng.uniform(-1, 1, nrec) * net_scale * vref
        qab[:, li] = e + np.maximum(n, 0)
        qba[:, li] = e + np.maximum(-n, 0)
    wup = np.zeros((nrec, nbox, nlayer + 1)); wdn = np.zeros_like(wup); kc = np.zeros_like(wup)
    for bx in range(nbox):
        for i in range(1, kbot[bx]):
            vref = vol0[bx, i]
            e = rng.uniform(0.2, 1.0, nrec) * scale * vref
            n = rng.uniform(-1, 1, nrec) * net_scale * vref
            wup[:, bx, i] = e + np.maximum(n, 0)
            wdn[:, bx, i] = e + np.maximum(-n, 0)
            kc[:, bx, i] = rng.uniform(0.0, 1.0, nrec) * scale * vref
    return qab, qba, wup, wdn, kc


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "passive2.yaml").write_text(YAML2)
    (out / "sink.yaml").write_text(YAML_SINK)
    rng = np.random.default_rng(20261121)

    # ---------------------------------------------------------------- closed3x4
    nbox, nlayer, kbot = 3, 4, [4, 3, 2]
    area = np.array([2.0e7, 1.5e7, 1.0e7])
    vol0 = np.zeros((nbox, nlayer))
    for bx in range(nbox):
        vol0[bx, :kbot[bx]] = area[bx] * rng.uniform(1.0, 4.0, kbot[bx])
    nrec = 48
    links = links3(nlayer, kbot)
    qab, qba, wup, wdn, kc = random_flows(rng, nrec, links, nbox, nlayer, kbot, vol0, 0.3, 0.01)
    z = np.zeros((nrec, 0, nlayer))
    write_operator(out / "closed3x4.nc", area, kbot, links, qab, qba, wup, wdn, kc, z, [], np.zeros((nrec, nbox)),
                   vol0, nrec)
    c1 = rng.uniform(0.0, 10.0, (nbox, nlayer))
    write_init(out / "closed3x4_init.nc", {"tr1_c": c1}, nbox, nlayer)
    for clo in ("twoway", "net"):
        (out / f"closed3x4_{clo}.nml").write_text(nml(f"closed3x4_{clo}", "closed3x4.nc", "passive2.yaml",
            extra_run=f"closure = '{clo}'\n vertical_closure = '{clo}'\n init_file = 'closed3x4_init.nc'"))

    # ---------------------------------------------------------------- positivity (huge flows)
    qab, qba, wup, wdn, kc = random_flows(rng, nrec, links, nbox, nlayer, kbot, vol0, 20.0, 0.01)
    write_operator(out / "positivity.nc", area, kbot, links, qab, qba, wup, wdn, kc, z, [], np.zeros((nrec, nbox)),
                   vol0, nrec)
    (out / "positivity.nml").write_text(nml("positivity", "positivity.nc", "passive2.yaml",
        extra_run="closure = 'twoway'\n max_courant = 1.0\n init_file = 'closed3x4_init.nc'"))

    # ---------------------------------------------------------------- open_uniform
    links_o = links + [(3, l, 0, 0) for l in range(1, kbot[2] + 1)] + [(1, 1, 0, 0), (2, 1, 0, 0)]
    qab, qba, wup, wdn, kc = random_flows(rng, nrec, links_o, nbox, nlayer, kbot, vol0, 0.3, 0.01)
    nriv = 2
    river_box = [1, 2]
    qriv = np.zeros((nrec, nriv, nlayer))
    qriv[:, 0, 0] = 0.02 * vol0[0, 0]
    qriv[:, 0, 1] = 0.01 * vol0[0, 1]
    qriv[:, 1, 0] = 0.015 * vol0[1, 0]
    # extra OBC outflow at the river boxes removes the river water (volumes stay bounded)
    qab[:, -2] += qriv[:, 0, :].sum(axis=1)
    qab[:, -1] += qriv[:, 1, :].sum(axis=1)
    # the river water enters layers 1-2 of box 1 but leaves through layer 1: route it with an upward flow
    wup[:, 0, 1] += qriv[:, 0, 1]
    write_operator(out / "open_uniform.nc", area, kbot, links_o, qab, qba, wup, wdn, kc, qriv, river_box,
                   np.zeros((nrec, nbox)), vol0, nrec)
    for clo in ("twoway", "net"):
        (out / f"open_uniform_{clo}.nml").write_text(nml(f"open_uniform_{clo}", "open_uniform.nc", "passive2.yaml",
            extra_run=f"closure = '{clo}'\n init_file = 'open_uniform_init.nc'",
            bc="obc_names = 'tr1_c', 'tr2_c'\n obc_values = 0.0, 1.0\n river_names = 'tr1_c', 'tr2_c'\n"
               " river_values = 0.0, 1.0"))
    write_init(out / "open_uniform_init.nc", {"tr1_c": np.zeros((nbox, nlayer))}, nbox, nlayer)

    # ---------------------------------------------------------------- twobox_net
    area2 = np.array([1.0e6, 1.0e6]); vol2 = np.array([[5.0e6], [5.0e6]])
    nrec2 = 10
    lk2 = [(1, 1, 2, 1)]
    qab = np.full((nrec2, 1), 0.15 * 5.0e6); qba = np.full((nrec2, 1), 0.10 * 5.0e6)
    w0 = np.zeros((nrec2, 2, 2))
    write_operator(out / "twobox.nc", area2, [1, 1], lk2, qab, qba, w0, w0, w0, np.zeros((nrec2, 0, 1)), [],
                   np.zeros((nrec2, 2)), vol2, nrec2)
    write_init(out / "twobox_init.nc", {"tr1_c": np.array([[0.0], [1.0]])}, 2, 1)
    for clo in ("twoway", "net"):
        (out / f"twobox_{clo}.nml").write_text(nml(f"twobox_{clo}", "twobox.nc", "passive2.yaml",
            extra_run=f"closure = '{clo}'\n init_file = 'twobox_init.nc'"))

    # ---------------------------------------------------------------- column_diff
    N = 20; A = 1.0e6; dz = 1.0; Kz = 1.0e-3
    nrec3 = 24
    volc = np.full((1, N), A * dz)
    kc = np.zeros((nrec3, 1, N + 1)); kc[:, 0, 1:N] = A * Kz / dz * REC
    w0 = np.zeros((nrec3, 1, N + 1))
    write_operator(out / "column_diff.nc", np.array([A]), [N], [], np.zeros((nrec3, 0)), np.zeros((nrec3, 0)), w0, w0,
                   kc, np.zeros((nrec3, 0, N)), [], np.zeros((nrec3, 1)), volc, nrec3)
    zc = (np.arange(N) + 0.5) * dz
    write_init(out / "column_diff_init.nc", {"tr1_c": (1.0 + np.cos(np.pi * zc / (N * dz)))[None, :]}, 1, N)
    (out / "column_diff.nml").write_text(nml("column_diff", "column_diff.nc", "passive2.yaml",
        extra_run="init_file = 'column_diff_init.nc'", output_interval=600.0))

    # ---------------------------------------------------------------- column_adv
    N = 10; A = 1.0e6; dz = 2.0; Q = 50.0     # m3 s-1 -> Courant Q*600/(A*dz) = 0.015 per bio step
    nrec4 = 24
    volc = np.full((1, N), A * dz)
    lk4 = [(1, N, 0, 0), (1, 1, 0, 0)]
    qab = np.zeros((nrec4, 2)); qba = np.zeros((nrec4, 2))
    qba[:, 0] = Q * REC          # inflow from outside into the bottom layer
    qab[:, 1] = Q * REC          # outflow through the surface layer
    wup = np.zeros((nrec4, 1, N + 1)); wup[:, 0, 1:N] = Q * REC
    w0 = np.zeros((nrec4, 1, N + 1))
    write_operator(out / "column_adv.nc", np.array([A]), [N], lk4, qab, qba, wup, w0, w0, np.zeros((nrec4, 0, N)), [],
                   np.zeros((nrec4, 1)), volc, nrec4)
    write_init(out / "column_adv_init.nc", {"tr1_c": np.zeros((1, N))}, 1, N)
    (out / "column_adv.nml").write_text(nml("column_adv", "column_adv.nc", "passive2.yaml",
        extra_run="init_file = 'column_adv_init.nc'",
        bc="obc_names = 'tr1_c', 'tr2_c'\n obc_values = 1.0, 1.0", output_interval=600.0))

    # ---------------------------------------------------------------- sinking
    N = 10; A = 1.0e6; dz = 1.0
    volc = np.full((1, N), A * dz)
    w0 = np.zeros((nrec4, 1, N + 1))
    write_operator(out / "sinking.nc", np.array([A]), [N], [], np.zeros((nrec4, 0)), np.zeros((nrec4, 0)), w0, w0, w0,
                   np.zeros((nrec4, 0, N)), [], np.zeros((nrec4, 1)), volc, nrec4)
    (out / "sinking.nml").write_text(nml("sinking", "sinking.nc", "sink.yaml"))
    print("cases written to", out)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
