"""Read-only input checks before FABM folds names. Used by both rank-zero clients."""
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import runpy
import subprocess
import sys

import netCDF4
import numpy as np
import yaml


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path, algorithm="sha256"):
    digest = hashlib.new(algorithm)
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024**2), b""):
            digest.update(block)
    return digest.hexdigest()


def check_water(api, raw, rows, bypass):
    instances = yaml.load(raw, Loader=api["Unique"])["instances"]
    slots = {}
    for slot, source, els in rows:
        require(source not in slots and els in ("cnp", "cnps", "c"), source)
        slots[source] = (slot, els)
    expected = {f"Fluff{j}" for j, _ in slots.values()}
    if "P1A" in slots:
        expected.add("FluffCount")
        require(instances["FluffCount"] == dict(model="muse/aggregate_count", initialization={"number": 0.}),
                "count receiver")
        require(instances["P1_agg"]["coupling"]["number"] == "P1A/N", "aggregate coupling")
    require({k for k in instances if k.lower().startswith("fluff")} == expected, "collector coverage")
    receivers = set()
    live = 8
    for name, inst in instances.items():
        model = inst["model"]
        require(inst.get("use", True) is True, "require canonical active instances")
        require(model not in ("ersem/phyto_bed", "ersem/fluff", "ersem/erosion", "ersem/benthic_erosion"),
                "second bed owner")
        p = api["Settings"](inst.get("parameters", {}))
        c = api["Settings"](inst.get("coupling", {}))
        if model == "ersem/bacteria_docdyn":
            require(all(float(p.get(f"sRP{i}R1", -1)) == 0 for i in range(1, p.get("nRP", 0)+1)),
                    "direct RP uptake")
        if model == "ersem/pom_hydrolysis" and float(p.get("b", 0)):
            require(p.get("isw_dom_cnp") == 1 and c.get("R3") == "R3", "G requires full DOM")
        if model == "ersem/pom_decay":
            require("rpf" not in c and "n7f" not in c, "Fe decay")
        if model == "ersem/benthic_base" and name not in expected:
            require(not api["logical"](p, "resuspension", False) and float(p.get("remin", 0)) == 0,
                    "bypass must be passive (no resuspension or remineralization)")
            receivers.update(name+"_"+e for e in p["composition"])
        for key, value in c.items():
            dest = str(value).split("/")[0]
            if dest.lower().startswith("fluff"):
                require(name in slots and key == "deposition_target1" and value == f"Fluff{slots[name][0]}",
                        "additional collector link")
        targets = [key for key in c if key.startswith("deposition_target")]
        if name not in slots:
            require(not targets and not p.get("ndeposition", 0) and
                    not any(float(p.get(key, 0)) > 0 for key in ("rm", "resm", "sedL2")), "missing interception")
            continue
        j, els = slots[name]
        if model == "ersem/primary_producer":
            live += 1
            require(j == live and bool(p.get("isw_wsize", 0)) == (name == "P1A"), "producer order or size")
        else:
            require(j <= 8, "missing producer")
        require(not {"f", "N"} & inst["initialization"].keys(), "active Fe or folded count")
        require(p["ndeposition"] == 1 and targets == ["deposition_target1"] and
                c[targets[0]] == f"Fluff{j}" and not any(k.startswith("qx") for k in p), name)
        require(instances[f"Fluff{j}"] == dict(model="ersem/benthic_base", parameters={"composition": els},
                                              initialization=dict.fromkeys(els, 0.)), "collector currencies")
    require(slots.keys() <= instances.keys(), "missing mobile owner")
    require(receivers == set(bypass), "unowned or missing bypass receiver")


def setting(text, name, default=""):
    # The bay generator writes scalar file paths as quoted strings.
    values = re.findall(rf"""(?i)\b{name}\s*=\s*['"]([^'"]*)['"]""", text)
    require(len(values) <= 1, f"duplicate {name}")
    return os.path.expandvars(values[0] if values else default)


def normalized(text, omit):
    text = re.sub(r"!.*", "", text)
    for name in omit:
        text = re.sub(rf"""(?i)\b{name}\s*=\s*(?:'[^']*'|"[^"]*"|[^,\s/]+)[ \t]*,?""", "", text)
    return "\n".join(line.strip() for line in text.splitlines() if line.strip())


def require_unpacked(ds, names=None):
    # NetCDF-Fortran reads stored values. Even identity packing is outside
    # the contract. Check metadata before Python can decode any amounts.
    for name in ds.variables if names is None else names:
        attrs = ds[name].ncattrs()
        require(not {"scale_factor", "add_offset"}.intersection(attrs),
                f"packed variable in {ds.filepath()}, invalid layout {name}")


def box_names(dataset):
    require_unpacked(dataset, ["box_name"])
    names = [bytes(row).decode().strip("\0 ") for row in dataset["box_name"][:]]
    require(all(names) and len(set(names)) == len(names) and all(len(x.encode()) <= 128 for x in names),
            "missing or duplicate box")
    return names


def verify_seed(seed, names, width):
    manifest = seed/"MANIFEST.txt"
    lines = manifest.read_text().splitlines()
    meta = dict(line.split(" ", 1) for line in lines if not line.startswith("box "))
    require(meta["accepted"] == "yes" and int(meta["nbox"]) == len(names), "unaccepted bed")
    for k in ("operator", "exchange", "init", "bc"):
        require(sha(meta[k], "md5") == meta[k+"_md5"], "seed lineage "+k)
    with netCDF4.Dataset(meta["operator"]) as ds:
        require(box_names(ds) == names, "changed seed order")
    expected = {f"box_{i:03d}.{ext}" for i in range(1, len(names)+1) for ext in ("state", "shadow")}
    for line in lines:
        if not line.startswith("box "):
            continue
        _, n, ext, filename, digest = line.split()
        require(filename in expected and filename == f"box_{int(n):03d}.{ext}" and
                sha(seed/filename, "md5") == digest, "seed column "+filename)
        expected.remove(filename)
        if ext == "state":
            with (seed/filename).open() as f:
                require("FLUFF" not in f.readline() and int(f.readline().split()[1]) == width
                        and "FLUFF" not in f.read(), "legacy bed layout")
    require(not expected, "incomplete seed")
    return sha(manifest)


RECEIVERS = {f"{pool}_{e}" for pool, elements in
             (("Q1", "cnp"), ("Q6", "cnps"), ("Q7", "cnp"), ("bL2", "c")) for e in elements}
G_RECEIVERS = {f"Q_G{g}_{e}" for g in range(1, 5) for e in "cnps"}
CONSTRUCTOR_STOCKS = RECEIVERS | {"K5_s", "Y2_c", "Y4_c"}
AREAL_UNITS = dict(c="mg C/m^2", n="mmol N/m^2", p="mmol P/m^2", s="mmol Si/m^2")


def opening_amounts(ds, count):
    # Cover the whole opening file, including water, legacy live donors,
    # count, penetration depths and configurable source-ledger fields.
    require_unpacked(ds)
    amounts = {}
    for name in sorted((CONSTRUCTOR_STOCKS | G_RECEIVERS) & ds.variables.keys()):
        v = ds[name]
        units = AREAL_UNITS[name[-1]]
        require(getattr(v, "units", units) == units, "invalid opening units "+name)
        require(v.dimensions == ("box",) and v.shape == (count,), "invalid opening layout "+name)
        a = v[:]
        require(not np.ma.is_masked(a) and np.isfinite(a).all() and np.all((a >= 0) & (a < 1.e30)),
                "invalid opening "+name)
        if np.any(a):
            amounts[name] = a
    return amounts


def check_constructor(ic, bed_init, count, om_init=""):
    # The -1 defaults in the native init vector mean "use the namelist".
    # They provide no evidence of a transfer from the original host IC.
    def read(path):
        if not path:
            return {}
        with netCDF4.Dataset(path) as ds:
            return opening_amounts(ds, count)

    source, dest = read(ic), read(bed_init)
    for name in sorted(source.keys() | dest.keys()):
        require(name in CONSTRUCTOR_STOCKS, "no constructor credit for "+name+" without a verified seed")
        if name.startswith(("Q6_", "Q7_")) and name[-1] in "cnp":
            require(om_init != "toc", "TOC replaces constructor credit "+name)
    for name, a in source.items():
        require(bed_init, "nonzero "+name+" requires bed_init_file or a verified seed")
        require(name in dest and np.array_equal(a, dest[name]), "unmatched constructor credit "+name)


def historical_receipt(path, ic, ic_key, names):
    # A merged historical Q6 needs an explicit disposition before disappearing
    # from the water model. Never infer its live share from carbon.
    with netCDF4.Dataset(ic) as ds:
        pools = opening_amounts(ds, len(names)).keys() & (RECEIVERS | G_RECEIVERS)
        if not pools:
            return "-"
        manifest = json.loads(path.read_text())
        require(manifest["init_sha256"] == ic_key and manifest["migration"] == 0 and
                len(manifest["boxes"]) == len(names), "unclassified historical receivers")
        for i, box in enumerate(manifest["boxes"]):
            require(box["box"] == names[i] and box["state"] == f"box_{i+1:03d}.state", "ownership order")
            stocks = {v["variable"]: v for v in box["stocks"]}
            require(len(stocks) == len(box["stocks"]) and pools <= stocks.keys(), "ownership coverage")
            for name, stock in stocks.items():
                disposition = "retain host" if name == "SPM_bed" else "superseded by selected bed"
                require(stock["disposition"] == disposition and stock["credit"] == stock["debit"] == 0
                        and stock["amount"] == ds[name][i], "unexplained opening "+name)
    return sha(path)


def verify_host(directory):
    host = directory/"host.bin"
    require(sha(host) == (directory/"host.bin.sha256").read_text().strip(), "changed host checkpoint")
    with host.open("rb") as f:
        f.seek(-6, 2)
        require(f.read() == b"COMMIT", "incomplete host checkpoint")


def window_clock(host, bed, times, units):
    """Resolve this leg's bounds and the common end of all legs in operator seconds."""
    def stamp(value, fallback):
        return float(netCDF4.date2num(datetime.fromisoformat(value), units) if value else fallback)

    start = stamp(setting(host, "start"), times[0])
    stop = stamp(setting(host, "stop"), times[-1])
    end = stamp(setting(bed, "fluff_window_end"), stop)
    require(times[0] <= start < stop <= end <= times[-1], "window outside operator or stop past window end")
    require(stop == end or setting(bed, "state_out"), "checkpoint leg requires state_out")
    return start, stop, end


def check_excess(stress, op, names, threshold, receipt):
    require_unpacked(stress, {"time", "tau_exc_fluff", "coverage"} & stress.variables.keys())
    t, tau = stress["time"], stress["tau_exc_fluff"]
    require(t.dimensions == op["time"].dimensions and t.units == op["time"].units
            and not np.ma.is_masked(t[:]) and np.array_equal(t[:], op["time"][:])
            and stress["box_name"].dimensions == op["box_name"].dimensions and box_names(stress) == names,
            "stress clock or order")
    require(tau.dimensions == ("rec", "box") and tau.shape == (len(t)-1, len(names))
            and tau.units == "Pa" and np.ndim(stress.tau_ce_fluff) == 0
            and abs(float(stress.tau_ce_fluff)-float(threshold)) <= 1.e-12, "stress metadata")
    a = tau[:]
    require(not np.ma.is_masked(a) and np.isfinite(a).all() and np.all((a >= 0) & (a < 1.e30)),
            "invalid stress")
    digest = sha(stress.filepath())
    skipped = 0
    if "coverage" in stress.variables:
        mask = stress["coverage"]
        require(mask.dimensions == tau.dimensions and not np.ma.is_masked(mask[:])
                and np.all(mask[:] == 1), "stress gap")
    else:
        # Archived forcing predates the coverage variable. Only a verified
        # contiguous startup exclusion may precede the fully covered suffix.
        proof = json.loads(receipt.read_text())
        skipped = proof["startup_records"]
        require(proof["sidecar_sha256"] == digest and proof["operator_sha256"] == sha(op.filepath())
                and proof["reason"] == "first day of current ledger" and skipped == 11
                and proof["right_end_seconds"] == t[1:].tolist()
                and proof["covered"] == [0]*skipped + [1]*(len(a)-skipped)
                and len(a) > skipped and np.all(np.diff(t[:]) == 3600)
                and np.all(a[:skipped] == 0)
                and stress.coverage == (f"{len(a)-skipped} of {len(a)} operator records from the stress hours; "
                                        "the rest are 0 (including the first 1.0 d of the stress record, "
                                        "the start transient)"), "invalid stress coverage receipt")
    return digest, skipped


def preflight(request, muse, ersem, box, config):
    subprocess.run([sys.executable, "-B", str(muse/"drivers/fluff_laws.py"), str(ersem)], check=True)
    api = runpy.run_path(str(muse/"drivers/fluff_water.py"))
    lines = request.read_text().splitlines()
    threshold, excess, width = lines[0].split()
    rows, bypass = [], []
    for line in lines[1:]:
        j, src, els = line.split()
        if int(j):
            rows.append((int(j), src, els))
        else:
            bypass.append(src)
    host = normalized(box.read_text(), [])
    bed = normalized(config.read_text(), [])
    water = setting(host, "fabm_yaml", "fabm.yaml")
    check_water(api, Path(water).read_bytes(), rows, bypass)
    op = setting(host, "operator_file", "operator.nc")
    side = setting(host, "bed_excess_file")
    require(bool(side) == (excess == "1"), "excess owner")
    with netCDF4.Dataset(op) as ds:
        names = box_names(ds)
        require_unpacked(ds, {"time", "kbot", "area", "volume", "temp", "salt", "swrad"} & ds.variables.keys())
        if setting(bed, "erosion").rstrip() == "stress":
            require_unpacked(ds, ["taub"])
        times = ds["time"][:]
        require(not np.ma.is_masked(times) and np.all(np.diff(times) > 0), "operator clock")
        start, stop, end = window_clock(host, bed, times, ds["time"].units)
        dt = re.findall(r"(?i)\bdt_bio\s*=\s*([^,\s/]+)", host)
        dt = float(dt[0].lower().replace("d", "e")) if dt else 600.
        require(np.isfinite(dt) and dt > 0, "invalid dt_bio")
        if side:
            with netCDF4.Dataset(side) as stress:
                side_key, skipped = check_excess(stress, ds, names, threshold, config.parent/"coverage.json")
    record = config.parent/setting(bed, "water_file", "water_particles.nml")
    files = [water, record, op, side, *(setting(host, k) for k in ("exchange_file", "bc_file", "shear_file"))]
    stable = [normalized(host, ("start", "stop", "output_file", "budget_file", "init_file", "benthic_config")),
              normalized(bed, ("initial", "state_in", "state_out", "out_dir", "rec_forcing", "bed_init_file",
                               "fluff_window_end")),
              f"window_end={end:.17g}",
              *names, *(sha(f) if f else "-" for f in files)]
    common = hashlib.sha256("\0".join(stable).encode()).hexdigest()
    ic = setting(host, "init_file")
    seed = setting(bed, "state_in")
    ic_key = "-"
    receipt = []
    if setting(bed, "initial") == "restart":
        require(seed, "missing paired continuation")
        verify_host(Path(seed))
    else:
        if ic:
            ic_key = sha(ic)
        if seed:
            receipt.append(verify_seed(Path(seed), names, int(width)))
            if ic:
                receipt.append(historical_receipt(config.parent/"ownership.json", ic, ic_key, names))
        else:
            # A bed_box can override om_init. The column always checks
            # the resolved mode and its actual inventory before the Q7 move.
            mode = "" if setting(bed, "bed_box_dir") else setting(bed, "om_init").rstrip()
            check_constructor(ic, setting(bed, "bed_init_file"), len(names), mode)
    key = hashlib.sha256(" ".join([ic_key, *receipt]).encode()).hexdigest()
    if side:
        require(sha(side) == side_key, "stress changed during preflight")
    with request.open("w") as out:
        print(common, ic_key, key, len(names), start, stop, dt, len(times), end, file=out)
        print(water, *names, sep="\n", file=out)
        np.savetxt(out, times, fmt="%.17g")
        if side:
            print(side_key, skipped, file=out)


if __name__ == "__main__":
    preflight(*map(Path, sys.argv[1:]))
