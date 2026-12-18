"""Audit local infrared equilibrium and direct propagation with one unchanged shell."""
from itertools import product
from math import isfinite
from pathlib import Path
import sys
import tomllib

from check_precision_defect import records, save


def audit_policy(folder, rad, name):
    rows = list(records(folder/"weights.csv"))
    grid = list(records(folder/"medium.csv"))
    assert len(rows) == len(grid) == 101
    lo, hi = rad["flux_tie_lo"], rad["flux_tie_hi"]
    # Each path sum includes at most two directions per annulus.
    bound = 2*len(rows)*sys.float_info.epsilon

    def weight(t):
        z = max(0., min(1., (t-lo)/(hi-lo)))
        return z**3*(10-15*z+6*z*z)

    depth = [float(row["depth"]) for row in rows]
    assert lo < depth[32] < 2*lo and 0 < depth[33] < lo
    for i, row in enumerate(rows):
        assert int(row["k"]) == int(grid[i]["k"]) == i+1
        assert abs(float(row["local_weight"])-weight(depth[i])) < bound
        expected = 0.
        if i+1 < len(rows):
            a, b = depth[i:i+2]
            expected = weight((a+b)/2)
            if name == "harmonic":
                x, y = weight(a), weight(b)
                expected = 2*x*y/(x+y) if x+y else 0.
        assert abs(float(row["moment"])-expected) < bound
        assert float(row["moment"]) == 1-float(grid[i]["tie"])

    def checked(file, cases):
        for r, key in zip(records(folder/file), cases, strict=True):
            assert 0 < float(r["low"]) and 0 <= float(r["defect"]) < bound
            yield r, key

    for row, (k, d, factor) in checked("signals.csv", product(
            (34, 30), (8, 32, 128, 512, 2048, 8192), (0.5, 2.))):
        assert (int(row["k"]), int(row["depth"]), float(row["factor"])) == (k, d, factor)
        assert row["name"] == "local" and float(row["offset"]) == 0
        delta = float(row["alt"])-float(row["base"])
        assert isfinite(delta) and delta == float(row["delta"])
        if d >= 512:
            assert delta == 0

    factors, durations = (1., 0.5, 0.25, 0.), (1/16, 1., 16.)
    for row, (k, factor, tau) in checked("transparent.csv", product((0, 33, 34), factors, durations)):
        assert (int(row["k"]), float(row["factor"]), float(row["tau"])) == (k, factor, tau)
        cap = float(row["cap"])
        assert 0 < cap <= lo and (k == 0 or (cap+depth[k-1])/2 <= lo)
        changed = row["same"] == "false"
        assert changed == (k == 33) == (float(row["max_offset"]) != 0)
        assert changed == (float(row["direct"]) != float(row["kept"]))

    lengths = {}
    for row, (factor, tau) in checked("isolate.csv", product(factors, durations)):
        assert (float(row["factor"]), float(row["tau"])) == (factor, tau)
        h = float(row["h"])
        assert lengths.setdefault(tau, h) == h
        offset = float(row["offset"])
        assert offset and abs(offset/float(rows[32]["correction"])-1) < bound
        direct = float(row["direct"])
        delta = float(row["trapped"])-direct
        assert delta
        yield dict(policy=name, test="isolate", scale=tau, factor=factor, reference=direct,
                   difference=delta, relative=delta/direct, defect=float(row["defect"]))

    schedule = [(p, None) for p in (1, 4, 16, 64, 256)]+[(0, tau) for tau in durations]
    for row, (parts, tau) in checked("equilibrium.csv", schedule):
        assert int(row["parts"]) == parts
        if not parts:
            assert float(row["h"]) == lengths[tau]
        steady = float(row["steady"])
        assert abs(float(row["control"])/steady-1) < bound
        for key in ("raw", "kept", "release33"):
            delta = float(row[key])-steady
            assert isfinite(delta)
            if key == "release33":
                assert abs(delta/steady) > bound
            if name == "harmonic" and key == "kept":
                assert abs(delta/steady) < bound
            yield dict(policy=name, test=key if parts else "same_h_"+key,
                       scale=parts or tau, factor=None, reference=steady,
                       difference=delta, relative=delta/steady, defect=float(row["defect"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    source, data, out = map(Path, sys.argv[1:])
    rad = tomllib.loads((source/"config.toml").read_text())["radiation"]
    save(out, (row for name in ("original", "harmonic") for row in audit_policy(data/name, rad, name)))
