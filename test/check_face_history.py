"""Verify the endpoint evaluations and separate the contributions to the face power."""
import csv
from itertools import groupby, permutations
import math
from pathlib import Path
import sys

from check_parcel_background import f32
from check_radiation_trace import rows
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_config, read
from force_window import saved_frames


def contributions(power):
    # Average the marginal changes over all six orders of replacement.
    # Also retain their extremes to expose interactions.
    if len(power) != 8 or not all(map(math.isfinite, power)):
        raise ValueError("Expected all eight finite powers")
    changes = {bit: [] for bit in (1, 2, 4)}
    for order in permutations(changes):
        mask = 0
        for bit in order:
            changes[bit].append(power[mask | bit] - power[mask])
            mask |= bit
    out = {}
    for name, values in zip(("inner", "outer", "rest"), changes.values(), strict=True):
        out[name] = math.fsum(values) / len(values)
        out[name + "_min"] = min(values)
        out[name + "_max"] = max(values)
    return out


def measure(root, prefix, table):
    blocks = [(step, list(block)) for step, block in groupby(
        rows(table), key=lambda r: int(r["step"]))]
    steps = [s for s, _ in blocks]
    assert steps == list(range(steps[0], steps[-1]+1))
    pinned_provenance(root, prefix/"prefix.sha256", steps)
    frames = saved_frames(root, steps[0], steps[-1], precise=True)
    k = int(blocks[0][1][0]["zone"]) - 1
    for (step, block), (index, t, frame) in zip(blocks, frames, strict=True):
        assert [int(r["mask"]) for r in block] == list(range(8))
        cfg, clock, s = read(root/"ck"/f"ck_{step:09d}.h5", precise=True)
        assert index == step and clock == t and 0 < k < len(s["T"])-1
        if step == steps[0]:
            start, config = s, cfg
            alpha = checkpoint_config(cfg)["convection"]["alpha_mlt"]
        assert s["r"] == start["r"] and cfg == config
        samples = [{key: float(v) for key, v in row.items()} for row in block]
        for mask, row in enumerate(samples):
            base = s if mask & 4 else start
            assert row["zone"] == k+1 and row["rho"] == base["rho"][k]
            assert row["speed"] == base["w"][k+1]
            for name, bit, offset in (("T_in", 1, 0), ("T_out", 2, 1)):
                assert row[name] == (s if mask & bit else start)["T"][k+offset]
            assert row["conv"] == (row["left"]-row["right"])/row["m"]
            # Contract the three face averages separately. The Julia law
            # evaluates ell/(2H) before multiplying the signed contrast.
            scale = ((base["rho"][k]+base["rho"][k+1])/2
                     * (row["T_in"]+row["T_out"])/2
                     * (row["cp_in"]+row["cp_out"])/2 * row["speed"] * alpha/2)
            # Each product has at most eight rounded factors. Compare the
            # two evaluation orders against the gross terms at cancellation.
            budget = 16*sys.float_info.epsilon*abs(scale)*(abs(row["sup"])+abs(row["loss"]))
            assert abs(row["flux"]-scale*(row["sup"]-row["loss"])) <= budget
            assert math.isclose(row["right"], 4*math.pi*s["r"][k+1]**2*row["flux"],
                                rel_tol=4*sys.float_info.epsilon)
        a = samples[-1]
        assert f32(a["flux"]) == frame["parcel_flux"][k]
        assert f32(a["conv"]) == frame["cv_heat"][k]
        line = -frame["h2_line_net"][k] / a["rho"]
        yield dict(step=step, zone=k+1, cold_K=a["T_in"], neighbour_K=a["T_out"],
                   power=a["right"], change=a["right"]-samples[0]["right"],
                   **contributions([row["right"] for row in samples]),
                   conv=a["conv"], gas=a["gas_without_lines"]+line, line=line,
                   cp_share=a["cp_out"]/(a["cp_in"]+a["cp_out"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = list(measure(*map(Path, sys.argv[1:])))
    out = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator="\n")
    out.writeheader()
    out.writerows(data)
