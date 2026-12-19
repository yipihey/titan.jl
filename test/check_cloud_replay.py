"""Check an offline cloud replay against saved frames and Float64 checkpoints.

Usage: python3 test/check_cloud_replay.py RUN REPLAY [STEP ...]
Requires a regular spherical centre, convection, one frame and checkpoint per
accepted step, and the initial frame. Uses h5dump independently of Julia.
"""
import json
import math
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_cloud_states import read
from radiation_faces import C_LIGHT


def half_ulp32(x):
    # Binary32 has 24 significant bits and a minimum spacing of 2^-149.
    return 2.**(max(-149, math.frexp(x)[1]-24)-1) if x else 2.**-150


def check(run, replay, steps=None):
    src = run / "export"
    original, new = [json.loads((p / "frames.json").read_bytes()) for p in (src, replay)]
    count = len(original["fields"])
    assert new["fields"][:count] == original["fields"]
    assert new["scalars"] == original["scalars"]
    assert 0 < len(new["frames"]) <= len(original["frames"])
    keys = [key for key, _ in new["fields"]]
    assert len(keys) == len(set(keys))
    if steps is None:
        steps = range(len(new["frames"]))
    else:
        assert len(steps)==len(new["frames"]) and list(steps)==sorted(set(steps))
        assert 0<=steps[0] and steps[-1]<len(original["frames"])
    checked = 0
    with (src / "frames.f32").open("rb") as old, (replay / "frames.f32").open("rb") as frames:
        for step, frame in zip(steps,new["frames"],strict=True):
            prev = original["frames"][step]
            scal = dict(zip(new["scalars"], frame["s"]))
            n = frame["n"]
            assert frame["s"] == prev["s"] and n == prev["n"] and scal["step"] == step
            old.seek(prev["off"])
            frames.seek(frame["off"])
            data = frames.read(4*n*len(keys))
            assert len(data) == 4*n*len(keys)
            assert data[:4*n*count] == old.read(4*n*count), step
            _, time, s = read(run / "ck" / f"ck_{step:09d}.h5")
            assert scal["time_s"] == time and len(s["rho"]) == n

            def column(key):
                return struct.unpack_from(f"<{n}f", data, 4*n*keys.index(key))

            for g in range(1, 1+len(s["E"])//n):
                e = s[f"E_{g}"]
                log_fc, ratio = column(f"logFc_{g}"), column(f"logFratio_{g}")
                for i, flux in enumerate(s[f"F_{g}"][1:]):
                    fc = abs(flux)/C_LIGHT
                    scale = max(e[i:i+2]) if i+1 < n else 0.
                    for got, x in ((log_fc[i], fc), (ratio[i], fc/scale if scale else 0.)):
                        if x:
                            assert struct.pack("<f", got) == struct.pack("<f", math.log10(x)), (step, g, i)
                        else:
                            assert math.isnan(got), (step, g, i)
                        checked += 1
            # Central luminosity is zero by symmetry. The original frame
            # contains the mean of the inner and outer luminosities.
            dm = s["rho"][0] * (4*math.pi/3) * s["r"][1]**3
            lum, heat = column("L_conv")[0], column("cv_heat")[0]
            scale = 2 * 3.828e33 / dm
            # Each stored column rounds separately. Early luminosities
            # can round to zero even when specific heating is resolved.
            assert math.isfinite(lum) and math.isfinite(heat)
            assert abs(heat + scale*lum) <= half_ulp32(heat) + scale*half_ulp32(lum), step
    print(len(new["frames"]), "frames preserved,", checked, "radiation samples checked")


if __name__ == "__main__":
    check(Path(sys.argv[1]),Path(sys.argv[2]),list(map(int,sys.argv[3:])) or None)
