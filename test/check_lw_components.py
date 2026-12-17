"""Check signed heating differences against the fixed-gas probe and checkpoints."""
from math import fsum, isclose, isfinite
from pathlib import Path
import sys

from check_line_seed_window import snapshot
from compare_projection_window import records, save


def check(root, trace):
    groups = {}
    for row in records(trace/"components.csv"):
        key = int(row["step"]), row["mode"]
        groups.setdefault(key, []).append(row)
    for probe in records(trace/"hold.csv"):
        step, mode = int(probe["step"]), probe["mode"]
        rows = groups.pop((step, mode))
        def load(n):
            return snapshot(root/"ck"/f"ck_{n:09d}.h5")
        current, old = load(step), load(step-1)
        assert current.config == old.config and mode in ("held", "relative")
        k = int(probe["shell"])-1
        assert 0 <= k < len(current.state["T"])
        energy = current.state["E_3"][k]
        trial = (old.state["E_3"][k] if mode == "held" else
                 energy*(1+current.config["solver"]["newton_tol"]))
        assert [int(r["g"]) for r in rows] == list(range(1, 2+len(current.config["radiation"]["edges_ev"])))
        for r in rows:
            assert int(r["k"]) == k+1 and float(r["T"]) == current.state["T"][k]
            assert float(r["energy"]) == energy and float(r["trial"]) == trial
            assert float(r["thermal"]) == float(probe["thermal"])
            assert 0 < float(r["cs2"]) < float("inf") and 0 < float(r["shield"]) <= 1
            parts = [float(r[name]) for name in ("absorption", "emission", "lines")]
            # Scaling the sum once vs scaling each contribution separately.
            assert all(map(isfinite, parts))
            assert abs(fsum(parts)-float(r["net"])) <= 8*sys.float_info.epsilon*fsum(map(abs,parts))
        net = [float(r["net"]) for r in rows]
        thermal = fsum(map(abs,net))
        assert isclose(thermal, float(probe["thermal"]), rel_tol=16*sys.float_info.epsilon)
        yield dict(step=step, mode=mode, shell=k+1, dt_s=float(probe["dt"]),
                   lw_absorption=float(rows[2]["absorption"]), lw_net=net[2],
                   signed=fsum(net), absolute=thermal, forward=float(probe["exposure"]))
    assert not groups


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    root, trace, out = map(Path, sys.argv[1:])
    save(out, check(root, trace))
