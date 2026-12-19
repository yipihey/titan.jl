"""Compare nuclear endpoint replay, managed histories and binary explorer profiles."""
import json
import math
from pathlib import Path
import struct
import sys

from check_radiation_trace import rows
from cloud_prefix import history, pinned_provenance, recorded_span
from force_window import saved_frames

POWER = ("L_nuc", "L_pp", "L_D", "L_He3", "L_CNO", "L_3a", "L_heavy")


def check(root, record):
    first, last = recorded_span(record, 1)
    # A branch starts with the parent's checkpoint at an absolute step.
    # Only the binary frame array uses local ordinals.
    steps = range(first, last + 1)
    pinned_provenance(root, record/"prefix.sha256", steps)
    expected = [(step, None) for step in steps]
    _, diagnostics = history(record/"diagnostics.csv", expected)
    _, track = history(root/"export/track.csv", expected)
    meta = json.loads((root/"export/frames.json").read_bytes())
    frames = saved_frames(root, first, last, precise=True)
    for step, replay, diag, output, (i, clock, fields) in zip(
            steps, rows(record/"nuclear.csv"), diagnostics, track, frames, strict=True):
        assert step == i == int(replay["step"])
        scalars = dict(zip(meta["scalars"], meta["frames"][i-first]["s"], strict=True))
        assert scalars["step"] == i
        for source in (diag, output, scalars):
            assert clock == (float(source["time_s"]), float(source["time_lo_s"]))
        for key in ("T_c", *POWER):
            value = float(replay[key])
            assert math.isfinite(value) and value == float(diag[key]) == float(output[key]) == scalars[key], (i, key)
        # Several temperatures may coincide after storage as log10 Float32.
        # The hottest checkpoint shell must be among those tied for maximum.
        k = int(replay["hottest"]) - 1
        assert 0 <= k < len(fields["logT"])
        peak = struct.pack("<f", math.log10(float(replay["T_max"])))
        assert struct.pack("<f", fields["logT"][k]) == peak
        assert max(fields["logT"]) == fields["logT"][k]
    print(f"Checked {len(steps)} frames, {len(POWER)*len(steps)} nuclear values and all peak temperatures")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path, sys.argv[1:]))
