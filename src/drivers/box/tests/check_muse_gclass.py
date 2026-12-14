"""Check a 30-day t58m1g G-class run against checkpoint stocks and cumulative fluxes."""
import csv
import re
import sys
from pathlib import Path

import numpy as np


def checkpoint(path, width):
    # jsasaki 2026-12-14: bulk bed concentrations, then separate areal stocks. Water is outside the bed.
    with path.open() as stream:
        next(stream)
        nz, nspec = map(int, next(stream).split())
        if nspec != width:
            raise ValueError(f"{path}: expected {width} species, got {nspec}")
        dz = np.fromstring(next(stream), sep=" ")
        cells = np.array([np.fromstring(next(stream), sep=" ") for _ in range(nz)])
        water, hb, yf, sg, _, mat = [np.fromstring(next(stream), sep=" ") for _ in range(6)]
    if cells.shape != (nz, width) or water.size != width or mat[0] != 0:
        raise ValueError(f"{path}: unexpected grid, water or surface mat")
    stocks = np.r_[0., dz @ cells]  # jsasaki 2026-12-14: use one-based MUSE state indices.
    cnp = np.array([stocks[[8, 11, 12, 13, 19, 30, 33, 37, 38, 40, 41]].sum(),
                    stocks[[2, 3, 10, 24, 25, 26, 31, 34]].sum(),
                    stocks[[4, 21, 27, 28, 29, 32, 35]].sum()])
    cnp += np.r_[hb, yf, sg[:6]].reshape(-1, 3).sum(axis=0)
    cnp[0] += sg[6]
    g2 = stocks[51:54] if width == 53 else np.zeros(3)
    return cnp + g2, g2


def bed_balance(folder, delta):
    with (folder / "coupling.csv").open() as stream:
        last = list(csv.DictReader(stream))[-1]
    # jsasaki 2026-12-14: budget_report excludes resuspension. The host debits it before advance.
    res = np.array([[float(last["resusp_" + stem + cl]) for stem in ("OM", "ON", "OP")]
                    for cl in ("f", "m")])
    rows = dict(re.findall(r"^budget ([CNP]) .*residual:(.*)$", (folder / "run.log").read_text(), re.M))
    change, dep, export, burial, _ = np.array([rows[e].split() for e in "CNP"], float).T
    np.testing.assert_allclose(delta, change, atol=1e-8, rtol=1e-10, equal_nan=False)
    error = delta - dep + export + burial + res.sum(axis=0)
    # jsasaki 2026-12-14: coupling.csv writes nine significant digits, amounts are mmol per square metre.
    np.testing.assert_allclose(error, 0, atol=1e-7, equal_nan=False)
    return res[1], error, dep


def check(run, seed, box):
    folder = run / "muse_out" / box
    initial, _ = checkpoint(seed / (box + ".state"), 50)
    final, g2 = checkpoint(run / "muse_state" / (box + ".state"), 53)
    res, error, dep = bed_balance(folder, final - initial)

    # jsasaki 2026-12-14: the first four pools are Q6 C/N/P/Si, followed by Q7 C/N/P.
    raw = np.fromfile(folder / "forcing.bin", dtype="=f8")
    li, ls, nmap, ndep = map(int, raw[:4])
    events = raw[7 + li:].reshape(-1, ls + 1)
    steps = events[events[:, 0] == 2, 1:]
    if ndep != 11 or events[-1, 0] != 4 or steps[:, 1].sum() != 30 * 86400:
        raise ValueError(f"{box}: incomplete 30-day recording or wrong pool count")
    harvest = steps[:, 6 + nmap:6 + nmap + ndep].sum(axis=0)
    expected = np.outer([.65, .20, .10, .05], harvest[:3])
    expected[2] += harvest[4:7]
    # jsasaki 2026-12-14: include Q1 dissolved inputs and the carbon in bL2 calcite.
    total = expected.sum(axis=0) + harvest[7:10]
    total[0] += harvest[10]
    np.testing.assert_allclose(dep, total, rtol=1e-9, atol=1e-9, equal_nan=False)

    # jsasaki 2026-12-14: accepted47 uses 62-64 even when checkpoint positions are 51-53.
    ledger = np.loadtxt(folder / "accepted47.csv", delimiter=",")
    rows = {int(row[1]): row for row in ledger[ledger[:, 0] == ledger[-1, 0]]}
    ids = ((11, 24, 27), (62, 63, 64), (12, 25, 28), (13, 26, 29))
    received = [[rows[i][5] - rows[i][6] for i in group] for group in ids]
    np.testing.assert_allclose(received, expected, rtol=1e-9, atol=1e-9, equal_nan=False)
    rxn = np.loadtxt(folder / "rxn_acc.csv", delimiter=",")[-1]
    if rxn.size != 196 or rxn[0] != 30 or not np.all(rxn[190:193] > 0) or not np.all(g2 > 0):
        raise ValueError(f"{box}: missing reactions or inactive G2")
    burial = np.array([rows[i][7] for i in ids[1]])
    np.testing.assert_allclose(g2 + rxn[190:193] + burial + res, expected[1],
                               rtol=1e-9, atol=1e-8, equal_nan=False)
    print(box, "C/N/P residual", error, "G2 stock", g2, "G2 resuspended", res)
    return res


if __name__ == "__main__":
    run, seed = map(Path, sys.argv[1:])
    results = [check(run, seed, f"box_{b:03d}") for b in range(1, 21)]
    if not np.all(results[13] > 0):
        sys.exit("Expected G2 resuspension in replay box 014")
